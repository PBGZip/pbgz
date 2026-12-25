/*
 * compress_engine.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */


#include "compress_engine.h"
#include "profile_stats.h"
#include "utils/checksum.h"
#include "utils/path_util.h"
#include "coder_ppmd.h"
#include "coder_json.h"
#include "codec_actuator_adapter.h"
#include "codec_selector.h"
#include "bam_actuator.h"
#include "field_coder_config.h"
#include "pbgz_index.h"   /* SamIndex / BlockPosition, used by the index paths below */
#include "sam_info.h"
#include "pbgz_context.h"

/* Diagnostic switch: when true the BAM path always uses the structured columns
   (the binary fallback is skipped) so structured-only sizes can be measured. */
static constexpr bool kBamStructuredOnly = false;

/* Raw-BAM whole-block FC fallback is only worthwhile on missing-SEQ blocks whose
   missing ratio is high enough.  Level >= 8 uses much larger blocks (100k reads /
   50M bases), where a binary trial is expensive; lower levels use smaller blocks and
   can afford to trial moderately missing blocks too. */
static constexpr uint32_t kBamFallbackLowLevelMissingPct = 30;
static constexpr uint32_t kBamFallbackHighLevelMissingPct = 50;

static inline uint32_t bamFallbackMissingPct(uint8_t level)
{
    return (level >= 8) ? kBamFallbackHighLevelMissingPct : kBamFallbackLowLevelMissingPct;
}
/* Speculative raw-binary overlap after the warm-up window is only worthwhile when
   almost all records carry SEQ; blocks dominated by missing SEQ normally keep the
   structured reference columns and the helper would just steal CPU. */
static constexpr uint32_t kBamOverlapMaxMissingPct = 5;

/* Count records and records with l_seq == 0 (SEQ '*') in a structured BAM block. */
static void bamStructuredBlockMissingCounts(const RoughIOBlock* blockPtr,
                                            uint32_t& records, uint32_t& missing)
{
    records = 0;
    missing = 0;
    if (blockPtr == nullptr) {
        return;
    }
    const std::shared_ptr<BamColumns> cols = blockPtr->getBamColumns();
    if (cols == nullptr) {
        return;
    }
    if (cols->columnsBuilt) {
        records = cols->nRecords;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            if (r < cols->lSeq.size() && cols->lSeq[r] == 0) {
                ++missing;
            }
        }
        return;
    }
    const size_t off = (size_t)cols->recordStreamOffset;
    const size_t len = (size_t)blockPtr->getDataLen();
    if (off > len) {
        return;
    }
    const uint8_t* p = blockPtr->getBuffer() + off;
    size_t rem = len - off;
    while (rem >= 4) {
        int32_t recSize = 0;
        memcpy(&recSize, p, 4);
        p += 4;
        rem -= 4;
        if (recSize < 32 || (size_t)recSize > rem) {
            return;
        }
        int32_t lSeq = 0;
        memcpy(&lSeq, p + 16, 4);
        ++records;
        if (lSeq == 0) {
            ++missing;
        }
        p += (size_t)recSize;
        rem -= (size_t)recSize;
    }
}

#include <bzlib.h>

int32_t CompressEngine::init() {
    if (0 != CodecEngine::init()) {
        return -1;
    }

    indexBlockQueue->setCapility(2);
    freeIndexBlockQueue->setCapility(2);
    for (uint32_t i = 0; i < freeIndexBlockQueue->getCapility(); ++i) {
        RoughIOBlock* ptr = MemoryUtil::safeNewClass<RoughIOBlock>();
        if (ptr == nullptr) {
            LOG_ERROR("Failed to create RoughIOBlock for freeIndexBlockQueue");
            return -1;
        }
        freeIndexBlockQueue->push(ptr);
    }

    return 0;
}

void CompressEngine::initStatsBasedOnFileType(BlockType fileType) {
    if (statsInitialized) {
        return;
    }
    /* Statistics are only requested with -s: don't even allocate the counters otherwise. */
    if (!parameter.showStat) {
        statsInitialized = true;
        return;
    }

    if (BlockUtil::isSAMBlock(fileType) || BlockUtil::isBAMBlock(fileType)) {
        stats = std::make_unique<SamStat>();
        if (stats->init() != 0) {
            LOG_ERROR("Failed to initialize SamStat");
        } else {
            LOG_INFO("Initialized SamStat for SAM file compression");
        }
    } else if (BlockUtil::isFastqBlock(fileType)) {
        stats = std::make_unique<FastqStat>();
        if (stats->init() != 0) {
            LOG_ERROR("Failed to initialize FastqStat");
        } else {
            LOG_INFO("Initialized FastqStat for FASTQ file compression");
        }
    } else {
        LOG_DEBUG("File type %d does not require stats initialization", fileType);
    }

    statsInitialized = true;
}

void CompressEngine::startSamOptionPlan(RoughIOBlock* blockPtr)
{
    optionPlanStarted = true;
    if (blockPtr == nullptr || blockPtr->getDataLen() == 0) {
        return;
    }
    /* The block is queued for a worker right after this, so the plan reads a private copy. */
    std::vector<uint8_t> buffer(blockPtr->getBuffer(),
                                blockPtr->getBuffer() + blockPtr->getDataLen());
    std::vector<size_t> npos = blockPtr->getNpos();

    Reference* ref = getReference();
    const uint8_t mode = parameter.mode;
    SamOptionPlan& plan = getSamOptionPlan();
    {
        std::lock_guard<std::mutex> lock(plan.mutex);
        plan.started = true;
    }
    try {
        optionPlanThread = std::thread([&plan, buffer = std::move(buffer),
                                        npos = std::move(npos), ref, mode,
                                        ctx = runtimeContext.get()]() mutable {
            pbgz_ctx::Scope scope(ctx);
            std::unordered_map<std::string, std::string> layout;
            buildSamOptionPlan(buffer.data(), (uint32_t)buffer.size(), npos, ref, mode, layout);
            {
                std::lock_guard<std::mutex> lock(plan.mutex);
                plan.layout = std::move(layout);
                plan.ready = true;
            }
            plan.cv.notify_all();
        });
    } catch (...) {
        /* No thread: leave the plan empty and release anyone waiting on it. */
        std::lock_guard<std::mutex> lock(plan.mutex);
        plan.ready = true;
        plan.cv.notify_all();
    }
}

CompressEngine::~CompressEngine() {
    if (injectedBlockReader != nullptr) {
        releaseBlockReader(injectedBlockReader);
    }
    if (prefetchedReader != nullptr) {
        releaseBlockReader(prefetchedReader);
        prefetchedReader = nullptr;
    }
    while (!prefetchedBlocks.empty()) {
        RoughIOBlock* ptr = prefetchedBlocks.front();
        prefetchedBlocks.pop_front();
        MemoryUtil::safeDeleteClass(ptr);
    }
    if (optionPlanThread.joinable()) {
        optionPlanThread.join();
    }
    while(!freeIndexBlockQueue->empty()) {
        RoughIOBlock* ptr = freeIndexBlockQueue->get();
        MemoryUtil::safeDeleteClass(ptr);
    }

    while(!indexBlockQueue->empty()) {
        RoughIOBlock* ptr = indexBlockQueue->get();
        MemoryUtil::safeDeleteClass(ptr);
    }
}

BlockReader* CompressEngine::createBlockReader() {
    if (injectedBlockReader != nullptr) {
        BlockReader* reader = injectedBlockReader;
        injectedBlockReader = nullptr;
        return reader;
    }
    /* BAM always uses the structured column reader, for both -m archive and
       -m fast.  The mode now selects the encoder profile inside BamActuator;
       SAM files continue to use the text reader and SamActuator. */
    /* pbgzAsOpaque: read a pbgz file as opaque binary instead of decoding it. bgzfThreads
       sizes the parallel BAM inflate stage separately for fast/archive mode (see
       bamInflateThreadNum). */
    BlockReader* blockReader = BlockFactory::createBlockReader(
        ioReader, parameter.compressLevel, true, /*bamStruct=*/true, true,
        bamInflateThreadNum(parameter.threadNum, parameter.mode == PBGZ_MODE_FAST));
    if (blockReader == nullptr) {
        LOG_ERROR("Create block reader failed.");
        return nullptr;
    }
    return blockReader;
}

BlockWriter* CompressEngine::createBlockWriter() {
    PbgzBlockWriter* blockWriter = BlockFactory::createPbgzBlockWriter(ioWriter);
    if (blockWriter == nullptr) {
        LOG_ERROR("pbgzWriter is NULL.");
        return nullptr;
    }
    blockWriter->setBaseFileMeta(baseFileMeta);
    blockWriter->writeBaseFileMeta();
    return blockWriter;
}

void CompressEngine::releaseBlockReader(BlockReader* &blockReader) {
    MemoryUtil::safeDeleteClass(blockReader);
}

void CompressEngine::releaseBlockWriter(BlockWriter* &blockWriter) {
    MemoryUtil::safeDeleteClass(blockWriter);
}

Actuator* CompressEngine::actuatorPreProc(Actuator* actuator, RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) {
    /* Pre-analysis runs on the coder side; state stays in the actuator for compression. */
    FastqCompressActuator* fastqActuator = dynamic_cast<FastqCompressActuator*>(actuator);
    if (fastqActuator != nullptr) {
        FastqCodecActuator* fastqCodecActuator = fastqActuator->getCodecActuator();
        if (0 != fastqCodecActuator->preAnalysis()) {
            LOG_INFO("Fastq preAnalysis failed");
            MemoryUtil::safeDeleteClass(fastqActuator);
            inBlockPtr->setBlockType(BINARY);
            BinaryCompressActuator* binaryActuator = MemoryUtil::safeNewClass<BinaryCompressActuator>(inBlockPtr, outBlockPtr, this);
            if (binaryActuator == nullptr) {
                return nullptr;
            }
            binaryActuator->initial();
            return binaryActuator;
        }
    }

    BamCompressActuator* bamActuator = dynamic_cast<BamCompressActuator*>(actuator);
    if (bamActuator != nullptr && inBlockPtr != nullptr && outBlockPtr != nullptr) {
        /* BAM pre-analysis: parse the block's raw record stream once here (the same
           pass compress() would run). Malformed records fall back to whole-block
           raw-binary compression instead of failing the file or entering the
           structured column coders. */
        BamCodecActuator* bamCodec = bamActuator->getCodecActuator();
        if (bamCodec == nullptr || bamCodec->prepareColumns() != 0) {
            LOG_INFO("BAM preAnalysis failed on block %ld; fallback whole block to raw-binary compression.",
                     (long)inBlockPtr->getBlockId());
            MemoryUtil::safeDeleteClass(bamActuator);
            inBlockPtr->setBlockType(BINARY);
            BamRawBinaryCompressActuator* binaryActuator =
                MemoryUtil::safeNewClass<BamRawBinaryCompressActuator>(inBlockPtr, outBlockPtr, this);
            if (binaryActuator == nullptr) {
                return nullptr;
            }
            if (binaryActuator->initial() != 0) {
                MemoryUtil::safeDeleteClass(binaryActuator);
                return nullptr;
            }
            return binaryActuator;
        }
    }

    /* File-level BAM fallback decision: once binary won the warm-up, skip the
       structured column encode entirely (and vice versa). */
    if (bamActuator != nullptr && !kBamStructuredOnly &&
        preprocessInfo.bamTrialMode.load(std::memory_order_acquire) == 1) {
        uint32_t scanRecords = 0, scanMissing = 0;
        bamStructuredBlockMissingCounts(inBlockPtr, scanRecords, scanMissing);
        const bool scanHighMissing =
            scanRecords > 0 &&
            (uint64_t)scanMissing * 100 >=
                (uint64_t)scanRecords * bamFallbackMissingPct(parameter.compressLevel);
        if (!(scanMissing > 0 && scanHighMissing)) {
            if (parameter.isMakeIndex && inBlockPtr->ensureBamRawStream()) {
                const auto cols = inBlockPtr->getBamColumns();
                const size_t offset = (cols != nullptr) ? (size_t)cols->recordStreamOffset : 0;
                const size_t dataLen = (size_t)inBlockPtr->getDataLen();
                if (offset <= dataLen &&
                    buildBamIndexFromRawRecords(inBlockPtr->getBuffer() + offset,
                                                dataLen - offset,
                                                (uint32_t)inBlockPtr->getBlockId(),
                                                this) != 0) {
                    LOG_ERROR("Build BAM index failed for raw fallback block %ld",
                              (long)inBlockPtr->getBlockId());
                }
            }
            MemoryUtil::safeDeleteClass(bamActuator);
            inBlockPtr->setBlockType(BINARY);
            BamRawBinaryCompressActuator* binaryActuator =
                MemoryUtil::safeNewClass<BamRawBinaryCompressActuator>(inBlockPtr, outBlockPtr, this);
            if (binaryActuator == nullptr) {
                return nullptr;
            }
            binaryActuator->initial();
            return binaryActuator;
        }
    }

    SamCompressActuator* samActuator = dynamic_cast<SamCompressActuator*>(actuator);
    if (samActuator != nullptr) {
        SamCodecActuator* samCodecActuator = samActuator->getCodecActuator();
        if (0 != samCodecActuator->preAnalysis()) {
            LOG_INFO("sam preAnalysis failed");
            MemoryUtil::safeDeleteClass(samActuator);
            inBlockPtr->setBlockType(BINARY);
            BinaryCompressActuator* binaryActuator = MemoryUtil::safeNewClass<BinaryCompressActuator>(inBlockPtr, outBlockPtr, this);
            if (binaryActuator == nullptr) {
                return nullptr;
            }
            binaryActuator->initial();
            return binaryActuator;
        }
    }

    return actuator;
}

void CompressEngine::coderBlockDone(int64_t blockId)
{
    if (blockId < 0) {
        return;
    }
    const uint32_t bid = (uint32_t)blockId;
    preprocessInfo.markSeqNoRefBlockDone(bid);
    preprocessInfo.markSeqProbeBlockDone(bid);
    if (bid >= 1 && bid <= 4) {
        preprocessInfo.markBamWarmupDone(bid);
    }
}

int32_t CompressEngine::actuatorProc(Actuator* actuator, RoughIOBlock* inBlockPtr,
                                     RoughIOBlock* outBlockPtr) {
    /* Warm-up BAM blocks (1..4) need both the structured-column and the raw-binary
       candidate sizes to settle the deterministic file-level mode.  Run the binary
       candidate on a helper thread while the structured encoder runs so the two full
       block compressions overlap instead of serializing the warm-up decision. */
    std::unique_ptr<RoughIOBlock> warmupScratch;
    std::thread warmupBinaryThread;
    struct WarmupThreadJoiner {
        std::thread* thread;
        ~WarmupThreadJoiner()
        {
            if (thread != nullptr && thread->joinable()) {
                thread->join();
            }
        }
    } warmupJoiner{&warmupBinaryThread};
    bool warmupBinaryStarted = false;
    bool warmupBinaryOk = false;
    /* Blocks after the warm-up window may start while blocks 1..4 are still
       trialling columns vs binary.  Prepare the raw-binary candidate in parallel
       with the structured encode so that, if the warm-up verdict selects binary,
       the replacement output is already ready instead of being encoded serially
       after waitBamWarmupResolved().  Mode 0 keeps the structured output and
       discards the scratch block. */
    std::unique_ptr<RoughIOBlock> overlapScratch;
    bool overlapBinaryStarted = false;
    bool overlapBinaryOk = false;
    std::thread overlapBinaryThread;
    struct OverlapThreadJoiner {
        std::thread* thread;
        ~OverlapThreadJoiner()
        {
            if (thread != nullptr && thread->joinable()) {
                thread->join();
            }
        }
    } overlapJoiner{&overlapBinaryThread};
    const BlockType inputBlockTypeBeforeWarmup =
        (inBlockPtr != nullptr) ? inBlockPtr->getBlockType() : TYPE_UNKNOW;
    BamCompressActuator* preBamActuator = dynamic_cast<BamCompressActuator*>(actuator);
    if (preBamActuator != nullptr && !kBamStructuredOnly && inBlockPtr != nullptr &&
        outBlockPtr != nullptr) {
        const int64_t preRawId = inBlockPtr->getBlockId();
        const uint32_t preBlockId = (preRawId >= 0) ? (uint32_t)preRawId : 0;
        if (preBlockId >= 1 && preBlockId <= 4 &&
            inBlockPtr->getBamColumns() != nullptr) {
            uint32_t scanRecords = 0, scanMissing = 0;
            bamStructuredBlockMissingCounts(inBlockPtr, scanRecords, scanMissing);
            BamCodecActuator* codec = preBamActuator->getCodecActuator();
            if (scanMissing > 0 && codec != nullptr && codec->prepareColumns() == 0 &&
                codec->missingSeqCount() > 0) {
                const size_t inLen = (size_t)inBlockPtr->getDataLen();
                const size_t scratchCap =
                    std::max<size_t>(getBlockSize(), inLen + (inLen >> 3) + (1u << 20));
                warmupScratch = std::make_unique<RoughIOBlock>(scratchCap);
                if (warmupScratch != nullptr) {
                    warmupBinaryThread = std::thread(
                        [this, inBlockPtr, scratch = warmupScratch.get(), &warmupBinaryOk]() {
                            pbgz_ctx::Scope scope(runtimeContext.get());
                            BamRawBinaryCodecActuator binary(inBlockPtr, scratch, this);
                            binary.setUpdateInputBlockType(false);
                            warmupBinaryOk = (binary.compress() == 0);
                        });
                    warmupBinaryStarted = true;
                }
            }
        } else if (preBlockId > 4 &&
                   inBlockPtr->getBamColumns() != nullptr &&
                   preprocessInfo.bamWarmupModePossible.load(std::memory_order_acquire) != 0 &&
                   preprocessInfo.bamTrialMode.load(std::memory_order_acquire) < 0) {
            uint32_t scanRecords = 0, scanMissing = 0;
            bamStructuredBlockMissingCounts(inBlockPtr, scanRecords, scanMissing);
            const bool scanHighMissing =
                scanRecords > 0 &&
                (uint64_t)scanMissing * 100 >=
                    (uint64_t)scanRecords * bamFallbackMissingPct(parameter.compressLevel);
            const bool overlapCandidate =
                scanRecords > 0 &&
                scanMissing * 100 < scanRecords * kBamOverlapMaxMissingPct;
            if (!(scanMissing > 0 && scanHighMissing) && overlapCandidate) {
                const size_t inLen = (size_t)inBlockPtr->getDataLen();
                const size_t scratchCap =
                    std::max<size_t>(getBlockSize(), inLen + (inLen >> 3) + (1u << 20));
                overlapScratch = std::make_unique<RoughIOBlock>(scratchCap);
                if (overlapScratch != nullptr) {
                    overlapBinaryThread = std::thread(
                        [this, inBlockPtr, scratch = overlapScratch.get(), &overlapBinaryOk]() {
                            pbgz_ctx::Scope scope(runtimeContext.get());
                            BamRawBinaryCodecActuator binary(inBlockPtr, scratch, this);
                            binary.setUpdateInputBlockType(false);
                            overlapBinaryOk = (binary.compress() == 0);
                        });
                    overlapBinaryStarted = true;
                }
            }
        }
    }
    int32_t ret = 0;
    try {
        ret = PbgzEngine::actuatorProc(actuator, inBlockPtr, outBlockPtr);
    } catch (const std::exception& e) {
        LOG_ERROR("Coder exception on block(%ld): %s",
                  (inBlockPtr != nullptr) ? (long)inBlockPtr->getBlockId() : -1L, e.what());
        ret = -1;
    } catch (...) {
        LOG_ERROR("Unknown coder exception on block(%ld)",
                  (inBlockPtr != nullptr) ? (long)inBlockPtr->getBlockId() : -1L);
        ret = -1;
    }
    if (warmupBinaryStarted) {
        warmupBinaryThread.join();
        warmupBinaryStarted = false;
    }
    if (overlapBinaryStarted) {
        overlapBinaryThread.join();
        overlapBinaryStarted = false;
    }
    /* A SAM/FASTQ block that failed only after pre-analysis (or hit an I/O error
       during encoding) is emitted whole as a generic binary block instead of
       failing the file. Pre-analysis rejects the malformed cases it can detect,
       so valid blocks never take this path. */
    const bool textFailed =
        (ret != 0) || (actuator != nullptr && !actuator->ioError().ok());
    if (textFailed && actuator != nullptr && inBlockPtr != nullptr && outBlockPtr != nullptr &&
        inBlockPtr->getBamColumns() == nullptr &&
        (BlockUtil::isSAMBlock(inputBlockTypeBeforeWarmup) ||
         BlockUtil::isFastqBlock(inputBlockTypeBeforeWarmup))) {
        const int64_t blockId = inBlockPtr->getBlockId();
        const size_t inLen = (size_t)inBlockPtr->getDataLen();
        const size_t scratchCap =
            std::max<size_t>(getBlockSize(), inLen + (inLen >> 3) + (1u << 20));
        outBlockPtr->reset();
        outBlockPtr->setBlockId(blockId);
        if (outBlockPtr->ensureCapacity(scratchCap) == 0) {
            inBlockPtr->setBlockType(inputBlockTypeBeforeWarmup);
            BinaryCompressActuator binary(inBlockPtr, outBlockPtr, this);
            if (binary.initial() == 0 && binary.process() == 0 && binary.ioError().ok()) {
                if (auto* samTextActuator = dynamic_cast<SamCompressActuator*>(actuator)) {
                    if (samTextActuator->getCodecActuator() != nullptr) {
                        samTextActuator->getCodecActuator()->clearIoError();
                    }
                } else if (auto* fastqActuator = dynamic_cast<FastqCompressActuator*>(actuator)) {
                    if (fastqActuator->getCodecActuator() != nullptr) {
                        fastqActuator->getCodecActuator()->clearIoError();
                    }
                }
                LOG_INFO("Block %ld compression failed; fallback whole block to binary compression.",
                         (long)blockId);
                return 0;
            }
        }
        LOG_ERROR("Block %ld binary fallback failed after text compression failure.",
                  (long)blockId);
    }
    /* Structured BAM failure after pre-analysis (e.g. a later coder error) also
       falls back to the BAM raw-record binary codec for this whole block. */
    if (textFailed && actuator != nullptr && inBlockPtr != nullptr && outBlockPtr != nullptr &&
        inBlockPtr->getBamColumns() != nullptr) {
        const int64_t blockId = inBlockPtr->getBlockId();
        const size_t inLen = (size_t)inBlockPtr->getDataLen();
        const size_t scratchCap =
            std::max<size_t>(getBlockSize(), inLen + (inLen >> 3) + (1u << 20));
        outBlockPtr->reset();
        outBlockPtr->setBlockId(blockId);
        if (outBlockPtr->ensureCapacity(scratchCap) == 0) {
            inBlockPtr->setBlockType(inputBlockTypeBeforeWarmup);
            BamRawBinaryCompressActuator binary(inBlockPtr, outBlockPtr, this);
            if (binary.initial() == 0 && binary.process() == 0 && binary.ioError().ok()) {
                if (auto* bamTextActuator = dynamic_cast<BamCompressActuator*>(actuator)) {
                    if (bamTextActuator->getCodecActuator() != nullptr) {
                        bamTextActuator->getCodecActuator()->clearIoError();
                    }
                }
                LOG_INFO("Block %ld BAM compression failed; fallback whole block to raw binary compression.",
                         (long)blockId);
                return 0;
            }
        }
        LOG_ERROR("Block %ld BAM raw binary fallback failed after structured compression failure.",
                  (long)blockId);
    }
    if (ret != 0 || actuator == nullptr || inBlockPtr == nullptr || outBlockPtr == nullptr) {
        return ret;
    }
    const uint32_t bamBlockId = (uint32_t)inBlockPtr->getBlockId();
    SamCompressActuator* samActuator = dynamic_cast<SamCompressActuator*>(actuator);
    BamCompressActuator* bamActuator = dynamic_cast<BamCompressActuator*>(actuator);
    uint32_t bamMissing = 0;
    uint32_t bamRecords = 0;
    if (bamActuator != nullptr && bamActuator->getCodecActuator() != nullptr) {
        bamMissing = bamActuator->getCodecActuator()->missingSeqCount();
        bamRecords = bamActuator->getCodecActuator()->recordCount();
    }
    auto tryBinaryFallback = [&](const char* label, bool bam, bool updateTrialMode) {
        /* The binary coder can emit close to (or slightly above) the input size; a
           scratch block sized only by the configured block size overflows for the
           larger BAM blocks and corrupts the heap. */
        const size_t inLen = (size_t)inBlockPtr->getDataLen();
        const size_t scratchCap =
            std::max<size_t>(getBlockSize(), inLen + (inLen >> 3) + (1u << 20));
        std::unique_ptr<RoughIOBlock> scratch = std::make_unique<RoughIOBlock>(scratchCap);
        if (scratch == nullptr) {
            return;
        }
        const BlockType originalType = inBlockPtr->getBlockType();
        bool binaryOk = false;
        if (bam) {
            BamRawBinaryCompressActuator binary(inBlockPtr, scratch.get(), this);
            binaryOk = (binary.initial() == 0 && binary.process() == 0);
        } else {
            BinaryCompressActuator binary(inBlockPtr, scratch.get(), this);
            binaryOk = (binary.initial() == 0 && binary.process() == 0);
        }
        if (!binaryOk) {
            inBlockPtr->setBlockType(originalType);
            return;
        }
        const size_t colLen = (size_t)outBlockPtr->getDataLen() + outBlockPtr->getMetaLen();
        const size_t binLen = (size_t)scratch->getDataLen() + scratch->getMetaLen();
        if (binLen < colLen) {
            outBlockPtr->reset();
            if (outBlockPtr->ensureCapacity(binLen + 1) != 0) {
                inBlockPtr->setBlockType(originalType);
                return;
            }
            memcpy(outBlockPtr->getBuffer(), scratch->getBuffer(), binLen);
            outBlockPtr->setDataLen(scratch->getDataLen());
            outBlockPtr->setMetaLen(scratch->getMetaLen());
            outBlockPtr->setBlockId(inBlockPtr->getBlockId());
            inBlockPtr->setBlockType(BINARY);
            if (parameter.verbose) {
                fprintf(stderr, "[block %ld] %s: missing=%u/%u columns %zu bytes, binary %zu bytes -> binary\n",
                        (long)inBlockPtr->getBlockId(), label, bamMissing, bamRecords,
                        colLen, binLen);
            }
        } else {
            inBlockPtr->setBlockType(originalType);
            if (parameter.verbose) {
                fprintf(stderr, "[block %ld] %s: missing=%u/%u columns %zu bytes, binary %zu bytes -> columns\n",
                        (long)inBlockPtr->getBlockId(), label, bamMissing, bamRecords,
                        colLen, binLen);
            }
        }
        if (bam && updateTrialMode) {
            if (bamBlockId >= 1 && bamBlockId <= 4) {
                preprocessInfo.recordBamWarmupSample((uint64_t)colLen, (uint64_t)binLen);
            }
        }
    };

    bool warmupTrialDone = false;
    if (warmupScratch != nullptr) {
        if (warmupBinaryOk) {
            const size_t colLen =
                (size_t)outBlockPtr->getDataLen() + (size_t)outBlockPtr->getMetaLen();
            const size_t binLen =
                (size_t)warmupScratch->getDataLen() + (size_t)warmupScratch->getMetaLen();
            if (binLen < colLen) {
                outBlockPtr->reset();
                if (outBlockPtr->ensureCapacity(binLen + 1) == 0) {
                    memcpy(outBlockPtr->getBuffer(), warmupScratch->getBuffer(), binLen);
                    outBlockPtr->setDataLen(warmupScratch->getDataLen());
                    outBlockPtr->setMetaLen(warmupScratch->getMetaLen());
                    outBlockPtr->setBlockId(inBlockPtr->getBlockId());
                    inBlockPtr->setBlockType(BINARY);
                    if (parameter.verbose) {
                        fprintf(stderr, "[block %ld] BAM warmup: missing=%u/%u columns %zu bytes, binary %zu bytes -> binary\n",
                                (long)inBlockPtr->getBlockId(), bamMissing, bamRecords,
                                colLen, binLen);
                    }
                } else {
                    inBlockPtr->setBlockType(inputBlockTypeBeforeWarmup);
                }
            } else {
                inBlockPtr->setBlockType(inputBlockTypeBeforeWarmup);
                if (parameter.verbose) {
                    fprintf(stderr, "[block %ld] BAM warmup: missing=%u/%u columns %zu bytes, binary %zu bytes -> columns\n",
                            (long)inBlockPtr->getBlockId(), bamMissing, bamRecords,
                            colLen, binLen);
                }
            }
            preprocessInfo.recordBamWarmupSample((uint64_t)colLen, (uint64_t)binLen);
        } else {
            inBlockPtr->setBlockType(inputBlockTypeBeforeWarmup);
        }
        warmupTrialDone = true;
    }

    if (samActuator == nullptr && bamActuator != nullptr && !kBamStructuredOnly &&
        bamBlockId > 4 &&
        preprocessInfo.bamWarmupModePossible.load(std::memory_order_acquire) != 0) {
        /* Warm-up blocks 1..4 run concurrently with later blocks.  Instead of
           blocking later blocks before their structured encode, wait here after
           the speculative structured encode and replace its output with the raw
           binary stream only when the deterministic warm-up verdict says binary
           won.  Mode 0 keeps the structured output unchanged. */
        preprocessInfo.waitBamWarmupResolved();
        const int32_t mode = preprocessInfo.bamTrialMode.load(std::memory_order_acquire);
        if (mode == 1) {
            uint32_t scanRecords = 0, scanMissing = 0;
            bamStructuredBlockMissingCounts(inBlockPtr, scanRecords, scanMissing);
            const bool scanHighMissing =
                scanRecords > 0 &&
                (uint64_t)scanMissing * 100 >=
                    (uint64_t)scanRecords * bamFallbackMissingPct(parameter.compressLevel);
            if (!(scanMissing > 0 && scanHighMissing)) {
                if (parameter.isMakeIndex && inBlockPtr->ensureBamRawStream()) {
                    const auto cols = inBlockPtr->getBamColumns();
                    const size_t offset =
                        (cols != nullptr) ? (size_t)cols->recordStreamOffset : 0;
                    const size_t dataLen = (size_t)inBlockPtr->getDataLen();
                    if (offset <= dataLen &&
                        buildBamIndexFromRawRecords(inBlockPtr->getBuffer() + offset,
                                                    dataLen - offset,
                                                    (uint32_t)inBlockPtr->getBlockId(),
                                                    this) != 0) {
                        LOG_ERROR("Build BAM index failed for raw fallback block %ld",
                                  (long)inBlockPtr->getBlockId());
                    }
                }
                const BlockType originalType = inBlockPtr->getBlockType();
                const RoughIOBlock* binaryBlock = nullptr;
                std::unique_ptr<RoughIOBlock> fallbackScratch;
                if (overlapBinaryOk && overlapScratch != nullptr) {
                    binaryBlock = overlapScratch.get();
                } else {
                    const size_t inLen = (size_t)inBlockPtr->getDataLen();
                    const size_t scratchCap =
                        std::max<size_t>(getBlockSize(), inLen + (inLen >> 3) + (1u << 20));
                    fallbackScratch = std::make_unique<RoughIOBlock>(scratchCap);
                    if (fallbackScratch != nullptr) {
                        BamRawBinaryCompressActuator binary(inBlockPtr, fallbackScratch.get(), this);
                        if (binary.initial() == 0 && binary.process() == 0) {
                            binaryBlock = fallbackScratch.get();
                        } else {
                            inBlockPtr->setBlockType(originalType);
                        }
                    }
                }
                if (binaryBlock != nullptr) {
                    const size_t binLen =
                        (size_t)binaryBlock->getDataLen() + (size_t)binaryBlock->getMetaLen();
                    outBlockPtr->reset();
                    if (outBlockPtr->ensureCapacity(binLen + 1) == 0) {
                        memcpy(outBlockPtr->getBuffer(), binaryBlock->getBuffer(), binLen);
                        outBlockPtr->setDataLen(binaryBlock->getDataLen());
                        outBlockPtr->setMetaLen(binaryBlock->getMetaLen());
                        outBlockPtr->setBlockId(inBlockPtr->getBlockId());
                        inBlockPtr->setBlockType(BINARY);
                        return ret;
                    }
                    inBlockPtr->setBlockType(originalType);
                }
            }
        }
    }

    if (samActuator == nullptr) {
        if (bamActuator == nullptr || bamActuator->getCodecActuator() == nullptr ||
            kBamStructuredOnly || bamMissing == 0) {
            return ret;
        }
        const int32_t mode = preprocessInfo.bamTrialMode.load(std::memory_order_relaxed);
        const bool warmupBlock = (bamBlockId >= 1 && bamBlockId <= 4);
        const bool highMissing =
            bamRecords > 0 &&
            (uint64_t)bamMissing * 100 >=
                (uint64_t)bamRecords * bamFallbackMissingPct(parameter.compressLevel);
        const bool trial = highMissing || (mode == -1 && warmupBlock);
        if (trial && !warmupTrialDone) {
            /* The global binary/columns verdict is driven only by the first four
               blocks; localized fallback trials still choose binary per block when
               cheaper, but must not flip the whole file to binary. */
            const bool updateMode = (mode == -1 && warmupBlock);
            tryBinaryFallback("BAM", true, updateMode);
        }
        return ret;
    }
    if (samActuator->getCodecActuator() == nullptr ||
        !samActuator->getCodecActuator()->usedMissingSeq()) {
        return ret;
    }
    tryBinaryFallback("SAM", false, false);
    return ret;
}

/*
 * Codec trial / QUAL prior decision, run once per file by the reader thread before
 * block 0 is dispatched. Prior training is deferred to finalizePretrain.
 */
/*
 * Per-block input-only work done before the block is queued: block MD5 and SAM header
 * chromosome pre-parse.
 */
void CompressEngine::preDispatchBlock(RoughIOBlock* blockPtr) {
    if (blockPtr == nullptr) {
        return;
    }
    const BlockType type = blockPtr->getBlockType();
    if (!BlockUtil::isSAMBlock(type) && !BlockUtil::isFastqBlock(type) && type != BINARY) {
        return;
    }
    if (BlockUtil::isSAMBlock(type) && blockPtr->getBamColumns() == nullptr) {
        /* Build the chromosome table on the reader thread before the block is queued,
           so coder threads find it ready (see SamUtil::prefetchHeaderChromosomes). */
        PBGZ_PROF_SCOPE(pbgzprof::READ_HEADER);
        SamUtil::prefetchHeaderChromosomes(blockPtr->getBuffer(), blockPtr->getDataLen(),
                                           blockPtr->getNpos());
        /* First block with records: plan the per-tag OPTION layouts off the reader thread.
           It starts before this block is queued, so every worker sees the plan coming. */
        if (!optionPlanStarted) {
            const uint8_t* buf = blockPtr->getBuffer();
            const std::vector<size_t>& npos = blockPtr->getNpos();
            for (size_t i = 0; i < npos.size(); ++i) {
                const size_t begin = (i == 0) ? 0 : npos[i - 1] + 1;
                if (begin < npos[i] && buf[begin] != '@') {
                    startSamOptionPlan(blockPtr);
                    break;
                }
            }
        }
    }
    if (BlockUtil::isSAMBlock(type) && !blockPtr->isRawBam() &&
        blockPtr->getBamColumns() == nullptr) {
        /* Reader-thread QNAME layout confirmation on later SAM-text blocks. The
           initial verdict came from the first data block; this second stage can
           flip it before the block is queued, deterministically in read order.
           Raw/structured BAM blocks have no SAM QNAME text and are skipped. */
        CodecSelector::confirmQnameLayout(blockPtr, preprocessInfo);
        /* QUAL coder confirmation on the same reader thread; no worker sees a half
           decision, and the first blocks already carry their own coder in the meta. */
        if (preprocessInfo.isDone()) {
            CodecSelector::confirmQualCoder(blockPtr, preprocessInfo, parameter.compressLevel);
        }
    }
    if (blockPtr->getBamColumns() != nullptr) {
        /* Reader-side deterministic warm-up scan: the legacy binary/columns mode can
           only be chosen when all four warm-up blocks carry a missing-SEQ record. */
        const int64_t scanBid = blockPtr->getBlockId();
        if (scanBid >= 1 && scanBid <= 4) {
            uint32_t scanRecords = 0, scanMissing = 0;
            bamStructuredBlockMissingCounts(blockPtr, scanRecords, scanMissing);
            if (scanRecords > 0 && scanMissing > 0) {
                ++preprocessInfo.bamWarmupMissingBlocks;
            }
            if (scanBid == 4) {
                preprocessInfo.bamWarmupModePossible.store(
                    (preprocessInfo.bamWarmupMissingBlocks >= 4) ? 1 : 0,
                    std::memory_order_release);
            }
        }
        /* Structured BAM: the first block's column trial seeded the QNAME layout.
           Confirm/switch it on later blocks exactly like the SAM text path, extracting
           QNAME-only lines straight from the raw record stream. */
        if (preprocessInfo.isDone() && !preprocessInfo.qnameConfirmed) {
            CodecSelector::confirmBamQnameLayout(blockPtr, preprocessInfo);
        }
        /* QUAL coder confirmation on the same reader thread; the sample walker
           understands structured BAM columns (see collectQualSamplesInto). */
        if (preprocessInfo.isDone() && !preprocessInfo.qualConfirmDone) {
            CodecSelector::confirmQualCoder(blockPtr, preprocessInfo, parameter.compressLevel);
        }
        /* Structured BAM: hashing is deferred to the compressing worker. */
        return;
    }
    if (blockPtr->isRawBam()) {
        /* Archive-mode raw-record block: render and MD5 are done by the render pool. */
        return;
    }
    PBGZ_PROF_SCOPE(pbgzprof::READ_MD5);
    blockPtr->setMd5(checksumHex(ChecksumType::FarmHash128, blockPtr->getBuffer(),
                                 (size_t)blockPtr->getDataLen()));
}

/* Archive-mode BAM render stage: BAM->SAM conversion and per-block MD5 run on a
   dedicated thread pool, off the reader and the compressing workers. */
void CompressEngine::engineReaderReady(BlockReader* blockReader) {
    if (renderStageEnabled) {
        return;
    }
    if (parameter.mode == PBGZ_MODE_FAST) {
        return;
    }
    const bool isBam =
        dynamic_cast<BamGzBlockReader*>(blockReader) != nullptr ||
        dynamic_cast<BamBlockReader*>(blockReader) != nullptr;
    if (!isBam) {
        return;
    }
    renderThreadNum = bamConvertThreadNum(parameter.threadNum);
    renderStageEnabled = true;
    renderInputPool = std::make_unique<BlockingQueueType>();
    renderInputPool->setCapility(parameter.threadNum + 1);
    for (uint32_t i = 0; i < renderThreadNum; ++i) {
        renderThreads.emplace_back(std::thread(&CompressEngine::renderWorker, this));
    }
    if (parameter.verbose) {
        fprintf(stderr, "[pipeline] SAM render stage up (%u conversion thread(s))\n",
                renderThreadNum);
    }
}

void CompressEngine::dispatchInputBlock(RoughIOBlock* blockPtr) {
    if (blockPtr != nullptr) {
        blockPtr->setQnameVerdictSnapshot(
            preprocessInfo.qnameUseAffix.load(std::memory_order_relaxed));
        blockPtr->setQualCoderSnapshot(
            preprocessInfo.qualCoderOverride.load(std::memory_order_relaxed));
    }
    if (renderStageEnabled && blockPtr->isRawBam() && renderInputPool != nullptr) {
        renderInputPool->push(blockPtr);
        return;
    }
    inputDataPool->push(blockPtr);
}

void CompressEngine::renderStageDrain() {
    if (!renderStageEnabled) {
        return;
    }
    renderStageEnabled = false;
    for (uint32_t i = 0; i < renderThreadNum; ++i) {
        renderInputPool->push(nullptr);
    }
    for (auto& t : renderThreads) {
        if (t.joinable()) {
            t.join();
        }
    }
    renderThreads.clear();
    renderInputPool.reset();
}

void CompressEngine::renderWorker() {
    pbgz_ctx::Scope scope(runtimeContext.get());
    pthread_setname_np(pthread_self(), "samrender");
    while (true) {
        RoughIOBlock* inBlockPtr = renderInputPool->get();
        if (inBlockPtr == nullptr) {
            break;
        }
        PBGZ_PROF_SCOPE(pbgzprof::READ_RENDER);
        if (0 != bamRenderRawBlockToText(inBlockPtr)) {
            LOG_ERROR("Render raw BAM block(%ld) to SAM text failed.",
                      (long)inBlockPtr->getBlockId());
            /* Block is left raw on failure, so the worker's isRawBam() fallback
               retries the render or downgrades it to BINARY. */
        }
        inputDataPool->push(inBlockPtr);
    }
}

void CompressEngine::fileDecisionProc(RoughIOBlock* inBlockPtr) {
    CodecEngine::fileDecisionProc(inBlockPtr);

    if (!statsInitialized) {
        initStatsBasedOnFileType(inBlockPtr->getBlockType());
    }
    if (!preprocessInfo.tryClaim()) {
        return;
    }

    /* Total input length in the units the samples were taken in (uncompressed); 0 means
       unknown (piped input). Only the reader thread knows it.
       A seekable BAM/BGZF input reports its *compressed* size, while the samples come
       from the uncompressed blocks; extrapolating with the compressed size would
       under-estimate the QUAL volume by the BGZF ratio (~4-6x for BAM). Estimate the
       uncompressed size from the BGZF member headers instead. */
    uint64_t inputTotalBytes = 0;
    SeekableReader* fileReader = dynamic_cast<SeekableReader*>(ioReader);
    if (fileReader != nullptr && fileReader->getFileSize() > 0) {
        const uint64_t rawSize = (uint64_t)fileReader->getFileSize();
        int64_t uncompressed = 0;
        if (!parameter.libraryMode && parameter.inputFile != STDIN) {
            uncompressed = PathUtil::estimateGzUncompressedSize(parameter.inputFile);
            if (uncompressed <= 0) {
                uncompressed = PathUtil::getGzUncompressedSize(parameter.inputFile);
            }
        }
        inputTotalBytes = (uncompressed > 0) ? (uint64_t)uncompressed : rawSize;
        if (uncompressed > 0 && parameter.verbose) {
            LOG_INFO("Input length estimated at %lld bytes uncompressed.", (long long)uncompressed);
        }
    } else if (!parameter.libraryMode && ioReader != nullptr &&
               parameter.inputFile != STDIN) {
        const int64_t uncompressed = PathUtil::getGzUncompressedSize(parameter.inputFile);
        if (uncompressed > 0) {
            inputTotalBytes = (uint64_t)uncompressed;
            LOG_INFO("Input length from gzip trailer: %lld bytes uncompressed.", (long long)uncompressed);
        }
    }

    preprocessInfo.inputTotalBytes = inputTotalBytes;

    /* BAM structured blocks are analyzed directly from BamColumns through the BAM
       field-config table; no temporary SAM-text sample is built.  Parse the first
       block's columns here if the worker has not done it yet, since the same columns
       are shared with the later block encoder. */
    int32_t analyzeRet = -1;
    if (inBlockPtr->getBamColumns() != nullptr) {
        BamColumns* cols = inBlockPtr->getBamColumns().get();
        if (cols != nullptr && cols->nRecords > 0 && !cols->columnsBuilt) {
            const size_t off = (size_t)cols->recordStreamOffset;
            const size_t len = (size_t)inBlockPtr->getDataLen();
            if (off > len ||
                bamcol::parseRecordStream(inBlockPtr->getBuffer() + off, len - off, *cols) != 0) {
                cols->clear();
            }
        }
        analyzeRet = CodecSelector::analyzeBam(inBlockPtr, inputTotalBytes, preprocessInfo,
                                               parameter.compressLevel, parameter.mode,
                                               getReference());
    } else {
        /* -m selects the per-field candidate lists; CoderFactory additionally gates them
           by profile/level (see CodecSelector::analyze). */
        analyzeRet = CodecSelector::analyze(inBlockPtr, inputTotalBytes, preprocessInfo,
                                            parameter.compressLevel, parameter.mode,
                                            getReference());
    }

    /* Reference is passed down so SEQ is trialled on the payload it will be written as
       (see CodecSelector::selectSeqReferenceCoder). */

    /* Embedded file-like writers (the htslib bridge) have no seekable input size,
       so analysis marks the QUAL prior as deferred. Compressing early blocks without
       it and training on the reader thread mid-stream costs both ratio and wall time.
       Prefer the normal pre-worker pretraining barrier instead: sample the first
       block, train and publish the prior, then release compression workers. */
    if (0 == analyzeRet && parameter.eagerQualPrior && inputTotalBytes == 0 &&
        preprocessInfo.isQualPriorDeferred()) {
        preprocessInfo.setQualPriorDeferred(false);
    }

    if (0 != analyzeRet) {
        LOG_INFO("File preprocessing (codec selection) failed, using default coders");
    } else if (parameter.verbose) {
        static const char* samFieldNames[] = {
            "QNAME", "FLAG", "RNAME", "POS", "MAPQ", "CIGAR",
            "RNEXT", "PNEXT", "TLEN", "SEQ", "QUAL", "OPTION"
        };
        static const char* fqFieldNames[] = {
            "ID", "SEQ", "QUAL", "COMMENT"
        };

        bool isSam = BlockUtil::isSAMBlock(preprocessInfo.fileType) || BlockUtil::isBAMBlock(preprocessInfo.fileType);
        uint32_t fieldCount = isSam ? SAM_FIELD_COUNT_SELECT : FQ_FIELD_COUNT;
        const char* const* names = isSam ? samFieldNames : fqFieldNames;

        fprintf(stderr, "\n[preprocess] codec selection"
                " (scanned %u raw bytes, field samples total %u):\n",
                preprocessInfo.scannedBytes, preprocessInfo.sampleBytes);
        for (uint32_t i = 0; i < fieldCount && i < preprocessInfo.fields.size(); ++i) {
            const auto& sel = preprocessInfo.fields[i];
            const char* status = (sel.status == FieldStatus::SELECTED) ? "selected" :
                                 (sel.status == FieldStatus::SKIPPED) ? "skipped" : "failed";
            if (sel.status == FieldStatus::SELECTED) {
                /* Echo the candidates recorded by FieldCodecSelection; throughput is
                   sample bytes / trial time, in MB/s. */
                std::string trials;
                for (uint32_t t = 0; t < sel.trialCount; ++t) {
                    char one[128];
                    const double mbps = sel.trialUs[t]
                        ? (double)sel.decidedLen / sel.trialUs[t] : 0.0;
                    snprintf(one, sizeof(one), "%s%s %.2f%% @%.0fMB/s",
                             (t == 0) ? "" : " | ",
                             coderTypeToMagic(sel.trialCoder[t]),
                             sel.decidedLen ? 100.0 * sel.trialLen[t] / sel.decidedLen : 0.0,
                             mbps);
                    trials += one;
                }
                fprintf(stderr, "  %-6s -> %-14s  %u -> %u (%.2f%%)  [%s] %u rounds\n",
                        names[i], coderTypeToMagic(sel.selectedCoder),
                        sel.decidedLen, sel.bestCompLen,
                        sel.decidedLen ? 100.0 * sel.bestCompLen / sel.decidedLen : 0.0,
                        trials.c_str(),
                        sel.rounds);
            } else {
                fprintf(stderr, "  %-6s -> %-14s  (sample %u bytes)\n",
                        names[i], status, sel.sampleLen);
            }
        }
        fprintf(stderr, "\n");
    }

    /* Piped input has no source type in baseFileMeta; record the first block's type
       before the writer emits base meta (fileDecisionProc runs in prefetch). */
    if (parameter.inputFile == STDIN || !baseFileMeta.getMetaData().isMember("srcFileType")) {
        const BlockType t = preprocessInfo.fileType;
        if (t == SAM || t == BAM || t == FASTQ_GEN2 || t == FASTQ_GEN3 || t == BINARY) {
            baseFileMeta.setMetaData("srcFileType", (Json::Value::UInt)t);
        }
    }

    /* POS delta prior: produced by analyze, written hex-encoded into base meta. */
    {
        const std::vector<uint8_t>& posPrior = preprocessInfo.posPrior();
        if (!posPrior.empty()) {
            static const char hexd[] = "0123456789abcdef";
            std::string hex;
            hex.reserve(posPrior.size() * 2);
            for (uint8_t b : posPrior) {
                hex.push_back(hexd[b >> 4]);
                hex.push_back(hexd[b & 0xf]);
            }
            baseFileMeta.setMetaData("pos_prior", hex);
            if (parameter.verbose) {
                fprintf(stderr, "  POS prior: %zu bytes written to file meta\n",
                        posPrior.size());
            }
        }
    }

    /* Prior is worth training: enter cross-block pretraining; finalizePretrain later
       trains and publishes it. For unknown input size (pipe), do not block workers
       until the prior is trained: blocks before publication simply omit the prior,
       and the prior block is emitted inline before any block that uses it. */
    if (preprocessInfo.wantQualPrior()) {
        pretraining = true;
        pretrainBlockCount = 0;
        if (preprocessInfo.isQualPriorDeferred()) {
            /* Input length unknown: compress immediately and publish the prior later,
               once the observed QUAL volume has amortised its fixed cost. Blocks that
               start before publication are coded without it and say so in their meta. */
            priorDeferred = true;
            deferredInputBytes = 0;
            preprocessInfo.markDone();
            signalPriorSettled();
            if (parameter.verbose) {
                fprintf(stderr, "[pipeline] QUAL prior deferred until %.1f MB of QUAL\n",
                        (double)CodecSelector::qualPriorMinTotalBytes() / 1e6);
            }
            return;
        }
        /* Eager embedded writers (the htslib bridge) train on the first block only:
           enough for a stable prior, and it keeps the pre-worker barrier short. */
        if (parameter.eagerQualPrior && inputTotalBytes == 0) {
            pretrainTarget = 1;
        } else {
            pretrainTarget = (parameter.threadNum > 0) ? parameter.threadNum : 1;
        }
        return;
    }

    /* No prior: emit (no-op when empty), mark done, release the coder threads. */
    emitQualPrior();
    preprocessInfo.markDone();
    signalPriorSettled();

    if (parameter.verbose) {
        fprintf(stderr, "[pipeline] coder decision complete, starting parallel compression (%u threads)\n", parameter.threadNum);
    }
}

/* Append a pretraining block's QUAL to the prior accumulator; train and publish once
   the target block count or the 45 MB cap is reached. */
void CompressEngine::pretrainBlockProc(RoughIOBlock* blockPtr) {
    if (!pretraining) {
        return;
    }
    if (priorDeferred) {
        deferredInputBytes += (uint64_t)blockPtr->getTotalDataLen();
        /* Raw BAM blocks are rendered later and cannot be sampled here; structured
           BAM columns and SAM/FASTQ text blocks are sampled in place. */
        if (!blockPtr->isRawBam()) {
            CodecSelector::accumulateQualPrior(blockPtr, qualPriorAccum);
        }
        if (CodecSelector::qualPriorPaysOffAt(preprocessInfo.qualSampleShare(),
                                              deferredInputBytes)) {
            finalizePretrain(false);
        }
        return;
    }
    ++pretrainBlockCount;
    CodecSelector::accumulateQualPrior(blockPtr, qualPriorAccum);
    if (pretrainBlockCount >= pretrainTarget || qualPriorAccum.full()) {
        finalizePretrain(false);
    }
}

/* Train on the accumulated QUAL, publish the prior, and notify waiting coder threads.
   Runs from the read loop or readLoopPostProc; publication completes synchronously. */
void CompressEngine::finalizePretrain(bool atEof) {
    PBGZ_PROF_SCOPE(pbgzprof::READ_PRETRAIN_TRAIN);
    if (!pretraining) {
        return;
    }
    pretraining = false;
    if (priorDeferred &&
        (atEof || !CodecSelector::qualPriorPaysOffAt(preprocessInfo.qualSampleShare(),
                                                     deferredInputBytes))) {
        qualPriorAccum = {};
        priorDeferred = false;
        preprocessInfo.markDone();
        signalPriorSettled();
        if (parameter.verbose) {
            fprintf(stderr, "[pipeline] QUAL prior dropped (%s)\n",
                    atEof ? "end of input" : "volume below break-even");
        }
        return;
    }
    priorDeferred = false;

    uint64_t trainedBytes = 0;
    QualFcv2Params qualParams;
    /* The fcv2 tier comes from SAM_QUAL or FQ_QUAL depending on the format. */
    const uint32_t qualFieldIdx = BlockUtil::isFastqBlock(preprocessInfo.fileType)
                                      ? (uint32_t)FQ_QUAL : (uint32_t)SAM_QUAL;
    const FieldCodecSelection* qualSel =
        (preprocessInfo.fields.size() > (size_t)qualFieldIdx)
            ? &preprocessInfo.fields[qualFieldIdx] : nullptr;
    /* Only coder_fcv2 consumes the snapshot. The multi-block confirmation may have
       replaced the first-block verdict while pretraining was running; emitting an
       unreferenced prior block would only cost bytes. */
    const int32_t qualOverride = preprocessInfo.qualCoder();
    const bool qualUsesFcv2 =
        (qualOverride >= 0)
            ? (qualOverride == (int32_t)CoderType::FCV2)
            : (qualSel != nullptr && qualSel->selectedCoder == CoderType::FCV2);
    if (!qualUsesFcv2) {
        qualPriorAccum = {};
        preprocessInfo.markDone();
        signalPriorSettled();
        if (parameter.verbose) {
            fprintf(stderr, "[pipeline] QUAL prior dropped (fcv2 not selected)\n");
        }
        return;
    }
    if (qualSel != nullptr && qualSel->selectedCoder == CoderType::FCV2) {
        qualParams = qualSel->fcv2Params;   /* same tier as the compression side, or the prior is unusable */
    }
    std::vector<uint8_t> snapshot =
        CodecSelector::trainQualPriorModel(qualPriorAccum, qualParams, &trainedBytes);
    qualPriorAccum = {};   /* release training-sample memory */

    if (!snapshot.empty()) {
        preprocessInfo.setQualPrior(std::move(snapshot), trainedBytes);
        if (parameter.verbose) {
            fprintf(stderr, "  QUAL prior: %llu bytes trained across blocks, snapshot %zu bytes\n",
                    (unsigned long long)trainedBytes,
                    preprocessInfo.qualPrior().size());
        }
    }

    emitQualPrior();
    preprocessInfo.markDone();
    signalPriorSettled();

    if (parameter.verbose) {
        fprintf(stderr, "[pipeline] prior published, starting parallel compression (%u threads)\n", parameter.threadNum);
    }
}

/* End-of-read fallback: finalize incomplete pretraining, then release coder threads. */
void CompressEngine::readLoopPostProc() {
    if (pretraining) {
        finalizePretrain(true);
    }
    if (optionPlanThread.joinable()) {
        optionPlanThread.join();
    }
    if (!optionPlanStarted) {
        /* No SAM data block ever started the plan: release the workers with an empty one. */
        SamOptionPlan& plan = getSamOptionPlan();
        std::lock_guard<std::mutex> lock(plan.mutex);
        plan.started = true;
        plan.ready = true;
        plan.cv.notify_all();
    }
    signalPriorSettled();
}

/* Coder thread startup latch: waits until the prior is published or decided absent. */
void CompressEngine::workStartBarrier() {
    std::unique_lock<std::mutex> lk(priorMutex);
    priorCv.wait(lk, [this] { return priorSettled; });
}

void CompressEngine::abortWorkStart() {
    {
        std::lock_guard<std::mutex> lk(priorMutex);
        priorSettled = true;
    }
    priorCv.notify_all();
}

void CompressEngine::emitQualPrior() {
    const std::vector<uint8_t>& prior = preprocessInfo.qualPrior();
    if (prior.empty()) {
        return;
    }

    /* bzip2 worst-case expansion is 1% + 600 bytes. */
    unsigned int dstLen = (unsigned int)(prior.size() + prior.size() / 100 + 600);
    std::vector<uint8_t> comp(dstLen);
    int rc = BZ2_bzBuffToBuffCompress((char*)comp.data(), &dstLen,
                                      (char*)(void*)prior.data(),
                                      (unsigned int)prior.size(),
                                      9, 0, 30);
    if (rc != BZ_OK) {
        LOG_ERROR("Compress qual prior failed, bzip2 rc = %d", rc);
        return;
    }

    RoughIOBlock* outBlock = freeOutputPool->get();
    if (outBlock == nullptr) {
        LOG_ERROR("Get free block for qual prior failed");
        return;
    }
    outBlock->reset();

    Json::Value meta;
    meta["srclen"] = (Json::Value::UInt64)prior.size();
    meta["dstlen"] = (Json::Value::UInt)dstLen;
    meta["coder"]["magic"] = "bzip2";
    coder_json cmeta;
    std::string metaString;
    cmeta.encoder(meta, metaString);

    if ((uint32_t)(dstLen + metaString.length()) >= outBlock->getRemain()) {
        LOG_ERROR("Qual prior block too large: %u + %zu", dstLen, metaString.length());
        freeOutputPool->push(outBlock);
        return;
    }

    memcpy(outBlock->getCurrent(), comp.data(), dstLen);
    outBlock->setDataLen(dstLen);
    memcpy(outBlock->getCurrent(), metaString.c_str(), metaString.length());
    outBlock->setMetaLen(metaString.length());
    outBlock->setBlockType(QUAL_PRIOR);
    /* Auxiliary block gets no data-block id; it is addressed by position. */
    outBlock->setBlockId(-1);

    /* After this returns, outBlock is back in the pool and must not be touched. */
    const int64_t offset = emitSyncAuxBlock(outBlock);
    if (offset < 0) {
        LOG_ERROR("Emit qual prior block failed");
        return;
    }
    /* Publish content before address; consumers acquire-load the address as the barrier.
       The prior block is already in the sequential output stream before publication. */
    {
        std::lock_guard<std::mutex> lock(qualPriorBlobMutex);
        qualPriorBlob = std::make_shared<const std::vector<uint8_t> >(prior);
        qualPriorOffset.store(offset, std::memory_order_release);
    }

    LOG_INFO("Qual prior packed: %zu -> %u bytes (%.2f%%) at offset %ld",
             prior.size(), dstLen,
             (double)dstLen * 100.0 / (double)prior.size(), (long)offset);
}

void CompressEngine::writeOneBlock(BlockWriter* blockWriter, RoughIOBlock* outblockPtr) {
    const uint32_t blockId = (outblockPtr != nullptr) ? (uint32_t)outblockPtr->getBlockId() : 0;
    if (outblockPtr != nullptr && outblockPtr->getBlockType() == REFERENCE &&
        isPackRefeInTail() && tailRefeOffset < 0) {
        PbgzBlockWriter* pbgzWriter = dynamic_cast<PbgzBlockWriter*>(blockWriter);
        if (pbgzWriter != nullptr) {
            tailRefeOffset = (int64_t)pbgzWriter->getCurrentPos();
        }
    }
    CodecEngine::writeOneBlock(blockWriter, outblockPtr);
    if (parameter.isMakeIndex) {
        flushIndexBlock(blockId);
    }
}

void CompressEngine::flushIndexBlock(uint32_t blockId) {
    if (!parameter.isMakeIndex) {
        return;
    }
    if (!indexFileOpened) {
        indexFileOpened = true;
        indexFileName = parameter.indexFile.empty()
                            ? parameter.outputFile + ".pbgzi"
                            : parameter.indexFile;
        if (PathUtil::fileExists(indexFileName)) {
            PathUtil::removeFile(indexFileName);
        }
        indexFile = fopen(indexFileName.c_str(), "wb");
        if (indexFile == nullptr) {
            LOG_ERROR("Failed to create index file %s: %s",
                      indexFileName.c_str(), strerror(errno));
        }
    }
    if (indexFile == nullptr) {
        return;
    }
    const std::vector<BlockIndexRow> rows = SamIndex::getInstance().takeBlockIndex(blockId);
    char line[256];
    for (const auto& row : rows) {
        const int len = formatSamIndexRow(line, sizeof(line), row.chrIndex, row.item);
        if (len <= 0 || len >= (int)sizeof(line) || fwrite(line, 1, (size_t)len, indexFile) != (size_t)len) {
            LOG_ERROR("Failed to write index block %u: %s",
                      blockId, strerror(errno));
            break;
        }
    }
}

void CompressEngine::writeFilePostProc(BlockWriter* blockWriter) {
    PbgzBlockWriter* pbgzWriter = dynamic_cast<PbgzBlockWriter*>(blockWriter);
    if (pbgzWriter != nullptr) {
        const bool hasTailReference = isPackRefeInTail() && tailRefeOffset >= 0;
        if (pbgzWriter->finish(hasTailReference,
                               hasTailReference ? (uint64_t)tailRefeOffset : 0) != 0) {
            LOG_ERROR("Failed to write pbgz stream end frame.");
        }
    }
    if (indexFile != nullptr) {
        if (fflush(indexFile) != 0) {
            LOG_ERROR("Failed to flush index file %s: %s",
                      indexFileName.c_str(), strerror(errno));
        }
        fclose(indexFile);
        indexFile = nullptr;
    }
    if (parameter.isMakeIndex) {
        std::string path = indexFileName.empty()
                               ? (parameter.indexFile.empty()
                                      ? parameter.outputFile + ".pbgzi"
                                      : parameter.indexFile)
                               : indexFileName;
        if (!indexFileOpened) {
            if (PathUtil::fileExists(path)) {
                PathUtil::removeFile(path);
            }
            FILE* empty = fopen(path.c_str(), "wb");
            if (empty != nullptr) {
                fclose(empty);
            }
        }
    } else if (!indexFileName.empty() && PathUtil::fileExists(indexFileName)) {
        /* A worker detected unsorted input after earlier blocks were streamed:
           discard the partial index, matching the previous all-or-nothing result. */
        PathUtil::removeFile(indexFileName);
    }
    if (parameter.isMakeIndex && indexFileOpened) {
        const std::string statsIndex = indexFileName.empty()
                                           ? (parameter.indexFile.empty()
                                                  ? parameter.outputFile + ".pbgzi"
                                                  : parameter.indexFile)
                                           : indexFileName;
        SamIndex::getInstance().updateFileOffsetsFromBlockPosition();
        SamIndex::getInstance().dumpStatsToFile(statsIndex + ".stats");
    }
    if (indexFileOpened) {
        SamIndex::getInstance().clear();
        SamIndex::getInstance().clearStats();
        indexFileOpened = false;
    }
}


int32_t CompressEngine::startEnginePreProc() {
    if (parameter.isMakeIndex && parameter.inputFile != STDIN &&
        BlockUtil::isFastqBlock(BlockUtil::detectInputFileType(parameter.inputFile))) {
        fprintf(stderr, "The -i (index) parameter is only valid for SAM/BAM files.\n");
        return -1;
    }
    SamIndex::getInstance().clearStats();
    if (parameter.isMakeIndex) {
        SamIndex::getInstance().beginBuild();
    }
    if (!initReference()) {
        LOG_ERROR("Engine init reference failed.");
        return -1;
    }
    return 0;
}

bool CompressEngine::initReference() {
    if (!parameter.referenceGenic.empty()){
        pRefGene = MemoryUtil::safeNewClass<Reference>(parameter.referenceGenic, parameter.threadNum);
    }
    if (pRefGene) {
        pRefGene->setNiFile(parameter.niIndexFile);
        pRefGene->setFaiFile(parameter.faiIndexFile);
        pRefGene->setGziFile(parameter.gziIndexFile);
        /* SAM/BAM need only the reference base sequence, so skip the read-mapping
           index; piped input falls back to the conservative makeIndex path.
           In library mode inputFile is the output path, so use the declared source
           type (the bridge sets BAM) instead of probing that path. */
        BlockType sourceType = TYPE_UNKNOW;
        if (parameter.srcFileType != 0) {
            sourceType = (BlockType)parameter.srcFileType;
        } else {
            sourceType = BlockUtil::detectInputFileType(parameter.inputFile);
        }
        const bool needIndex =
            (parameter.inputFile == STDIN) || !(sourceType == SAM || sourceType == BAM);
        /* BAM/SAM references are loaded on demand from NI/FAI for both modes:
           with -n the lazy blocks are used until EOF; without -n the remaining
           blocks are materialized only when the reference is packed into the
           archive, so startup no longer pays the full reference load. */
        pRefGene->setDemandMode(!needIndex);
        /* A packed reference is sanitized against the matched-position bitmap;
           keep that bitmap in demand mode too (unpacked -n skips it). */
        pRefGene->setDemandTrackMatched(!needIndex && !parameter.isUnpackRef);
        const bool ok = needIndex ? pRefGene->makeIndex() : pRefGene->makeSquashIndex();
        if (!ok) {
            LOG_ERROR("Build reference index from %s failed.", parameter.referenceGenic.c_str());
            MemoryUtil::safeDeleteClass(pRefGene);
            pRefGene = nullptr;
            return false;
        }
    }
    return true;
}

uint32_t CompressEngine::calcPackRefeBlockSize() {
    int64_t each = (16 << 20);
    int64_t total = pRefGene->getSquashLength();

    uint32_t result = total / each;
    int64_t remain = total % each;
    if (remain > 0) {
        result++;
    }
    return result;
}


/*  Save reference genome */
int64_t CompressEngine::packReference(int64_t &maxBlockLen, int64_t &totalEncLen, bool isSanitizeRef,
                                      bool syncAux) {
    if (pRefGene == nullptr) {
        return 0;
    }
    /* Tail packing writes a file and sanitizes unmatched bases to zero, so lazy
       blocks that were never touched during encoding can stay unloaded and are
       zeroed without reading/decoding them.  Streaming/header packing has no
       matched-range sanitize pass and must materialize the complete reference. */
    if (!isSanitizeRef && !pRefGene->materializeDemandSquash()) {
        LOG_ERROR("Failed to materialize reference squash for streaming packing.");
        taskFailed.store(true);
        return 0;
    }
    if (pRefGene->getPackingSquash() == nullptr) {
        LOG_ERROR("Failed to access reference squash for packing.");
        taskFailed.store(true);
        return 0;
    }
    int64_t block = 0, offset = 0;
    std::vector<std::thread> tpools;

    uint32_t pcnt = parameter.threadNum;
    int64_t each = (16 << 20);
    int64_t total = pRefGene->getSquashLength();
    int64_t remain = total;
    maxBlockLen =0;
    totalEncLen = 0;

    BlockingQueue<RefeInfo> inputPool(pcnt);
    Reference* refe = pRefGene;
    int64_t current;
    std::mutex m;
    BlockingQueueType* freeOutput = freeOutputPool.get();
    BlockingQueueType* outputPool = outputDataPool.get();
    uint32_t count = blockCount;

    // Start threads
    for (uint32_t idx = 0; idx < pcnt; ++idx) {
        tpools.push_back(std::thread([this, &inputPool, &m, &freeOutput, &outputPool, &refe, &each, &maxBlockLen, &totalEncLen, &isSanitizeRef, &count, syncAux]() {
            /* PPMd is an arithmetic coder and can expand incompressible chunks.
               Start with a little headroom and grow the buffer by re-encoding if
               the worst case is hit; never silently pack a truncated stream. */
            std::vector<uint8_t> output((size_t)each + (64 << 10));
            const size_t maxOutput = (size_t)each * 8;
            while(true) {
                RefeInfo refe2do = inputPool.get();
                int64_t plen = refe2do.second.second;
                if (plen == 0) {
                    break;
                }

                RoughIOBlock* outBlock = freeOutput->get();
                if (isSanitizeRef) {
                    refe->sanitizeRefSquash(refe2do.second.first, plen);
                }
                const uint8_t *p = refe->getPackingSquash() + refe2do.second.first;

                int32_t encodedLen = 0;
                Json::Value coderMeta;
                bool packed = false;
                for (;;) {
                    coder_io refeIo(output.data(), (int32_t)output.size());
                    {
                        coder_ppmd cppmd(&refeIo);
                        cppmd.encode(p, plen);
                        cppmd.encode_flush();
                    }
                    if (refeIo.err == coder_io::IO_OK) {
                        encodedLen = refeIo.data_len;
                        coderMeta = refeIo.meta;
                        packed = true;
                        break;
                    }
                    if (output.size() >= maxOutput) {
                        LOG_ERROR("reference block pack failed: encoded stream exceeds %zu bytes",
                                  output.size());
                        break;
                    }
                    output.resize(output.size() * 2);
                }
                if (!packed) {
                    taskFailed.store(true);
                    freeOutput->push(outBlock);
                    continue;
                }

                Json::Value meta;
                meta["block"] = (Json::Value::Int)refe2do.first.first;
                meta["offset"] = (Json::Value::Int64)refe2do.second.first;
                meta["srclen"] = (Json::Value::Int)plen;
                meta["dstlen"] = (Json::Value::Int)encodedLen;
                meta["coder"] = coderMeta;
                coder_json cmeta;
                std::string metaString;
                cmeta.encoder(meta, metaString); /*  Compress block meta */

                /* Write compressed stream of current block's meta */
                outBlock->reset();
                int64_t currBlockLen = metaString.length() + encodedLen;
                /* A 16 MB reference chunk can compress past the pool block's initial size
                   (which follows -l), so grow it instead of failing the pack. */
                if (outBlock->ensureCapacity((size_t)currBlockLen + 1) != 0 ||
                    (size_t)currBlockLen >= outBlock->getRemain()) {
                    LOG_ERROR("reference block pack failed");
                    taskFailed.store(true);
                    freeOutput->push(outBlock);
                    continue;
                }
                memcpy(outBlock->getCurrent(), output.data(), encodedLen);
                outBlock->setDataLen(encodedLen);
                memcpy(outBlock->getCurrent(), metaString.c_str(), metaString.length());
                outBlock->setMetaLen(metaString.length());
                outBlock->setBlockType(REFERENCE);
                outBlock->setBlockId(count + refe2do.first.first);
                /* Header packing (stdout) must reach the writer before any data block; sync-aux
                   blocks bypass block-id ordering, whose ids would otherwise collide with data. */
                outBlock->setSyncAux(syncAux);
                outputPool->push(outBlock);

                m.lock();
                maxBlockLen = (currBlockLen > maxBlockLen) ? currBlockLen : maxBlockLen;
                totalEncLen += currBlockLen;
                m.unlock();
            }
        }));
    }

    while (remain > 0) {
        current = std::min(each, remain);
        inputPool.push(std::make_pair(std::make_pair(block, nullptr), std::make_pair(offset, current)));
        block++;
        offset += current;
        remain -= current;
    }
    // Write end marker
    for (uint32_t i = 0; i < pcnt; ++i) {
        std::pair<std::pair<int64_t, uint8_t *>, std::pair<int64_t, int64_t>> refe2do;
        refe2do.second.second = 0;
        inputPool.push(refe2do);
    }
    for (auto &t : tpools) {
        if (t.joinable()) {
            t.join();
        }
    }

    return block;
}

int32_t CompressEngine::startEnginePostProc() {
    if (isPackRefeInTail()) {
        int64_t maxRefLen = 0;
        int64_t totalEncLen = 0;
        /* File output keeps the historical tail packing: all data is already encoded,
           so unmatched reference bases can be zeroed before compression. */
        (void)packReference(maxRefLen, totalEncLen, /* isSanitizeRef */ true,
                            /* syncAux */ false);
    }
    return CodecEngine::engineStartAfterProc();
}

void CompressEngine::setDataBlockPosition(uint32_t blockId) {
    SeekableWriter* fileWriter = dynamic_cast<SeekableWriter*>(ioWriter);
    if (fileWriter == nullptr) {
        return;
    }
    BlockPosition::getInstance().setBlockPosition(blockId, fileWriter->getCurrentPos());
    return;
 }

 /* Fill the reference genome description into base file metadata (no I/O); must run
    before the writer thread starts to avoid a metadata race. */
 int32_t CompressEngine::prepareFileMeta() {
    /* Block size: definite upper bound on a compressed block, written to the header so
       the decompressor can pre-allocate its output buffer. */
    baseFileMeta.setMetaData("block_size", getBlockSize());

    /* Source file type: lets the decompressor decide between loading the reference
       squash (SAM/BAM) and building the read-mapping index (FASTQ). Embedded callers
       (htslib, record streams) have no usable input file name and set it explicitly. */
    BlockType srcType = TYPE_UNKNOW;
    if (parameter.srcFileType != 0) {
        srcType = (BlockType)parameter.srcFileType;
    } else if (parameter.inputFile != STDIN) {
        srcType = BlockUtil::detectInputFileType(parameter.inputFile);
    }
    if (srcType == BINARY || srcType == FASTQ_GEN2 || srcType == FASTQ_GEN3 ||
        srcType == SAM || srcType == BAM) {
        baseFileMeta.setMetaData("srcFileType", (Json::Value::UInt)srcType);
    }

    if (pRefGene != nullptr) {
        Json::Value refeMeta;
        refeMeta["squash_len"] = (Json::Value::Int64)(pRefGene->getSquashLength());
        refeMeta["fasta_name"] = PathUtil::getFileName(pRefGene->getFastaFileName());
        refeMeta["fasta_len"] = (Json::Value::Int64)(PathUtil::getFileSize(pRefGene->getFastaFileName()));
        /* A demand-loaded NI/FAI reference has no FASTA checksum pass in the FAI case
           (and performing one would defeat demand loading).  Unpacked archives keep
           the hash empty for both index types; packed archives carry it when the
           index metadata provides it (NI), otherwise leave it empty. */
        const bool indexDemand = pRefGene->isDemandMode() &&
                                 (pRefGene->loadedFromNiFile() ||
                                  pRefGene->loadedFromFaiFile());
        const ChecksumType refeHashType = pRefGene->getFastaChecksumType();
        refeMeta[kChecksumMethodKey] = checksumTypeTag(refeHashType);
        const bool unpackedDemand = indexDemand && parameter.isUnpackRef;
        const std::string refeHash = unpackedDemand ? std::string()
                                                    : pRefGene->getFastaChecksum();
        if (refeHashType == ChecksumType::FarmHash128) {
            refeMeta["fasta_hash"] = refeHash;
        } else {
            refeMeta["fasta_md5"] = refeHash;
        }
        refeMeta["ni_name"] = "";
        refeMeta["max_block_len"] = 16 << 20;
        refeMeta["required"] = true;
        const bool packReference = isPackRefeInHeader() || isPackRefeInTail();
        refeMeta["blocks"] = packReference ? calcPackRefeBlockSize() : 0;
        if (isPackRefeInTail()) {
            refeMeta["in_tail"] = true;
        }
        baseFileMeta.setMetaData("refe", refeMeta);
    }
    tailRefeOffset = -1;

    /* Prefetch through the first data block before the writer emits base meta, so
       file-global fields (srcFileType/pos_prior) are available up front. */
    if (prefetchFirstBlockForMeta() != 0) {
        return -1;
    }

    if (pRefGene != nullptr) {
        const BlockType blockType = preprocessInfo.fileType;
        if (blockType == FASTQ_GEN2 || blockType == FASTQ_GEN3) {
            markReferenceUsed();
        }
    }
    return 0;
 }

int32_t CompressEngine::prefetchFirstBlockForMeta() {
    prefetchedReader = createBlockReader();
    if (prefetchedReader == nullptr) {
        return -1;
    }
    BlockType fileType = TYPE_UNKNOW;
    while (!fileDecisionInvoked) {
        RoughIOBlock* blockPtr = freeInputPool->get();
        if (blockPtr == nullptr) {
            LOG_ERROR("Get free block failed during prefetch.");
            return -1;
        }
        blockPtr->reset();
        int64_t ret = prefetchedReader->readBlock(blockPtr, fileType);
        if (ret <= 0) {
            freeInputPool->push(blockPtr);
            if (ret < 0) {
                LOG_ERROR("Read prefetch block failed.");
                return -1;
            }
            prefetchedEof = true;
            break;
        }
        if (BlockUtil::isAuxiliaryBlock(blockPtr->getBlockType())) {
            PbgzBlockReader* pbgzReader = dynamic_cast<PbgzBlockReader*>(prefetchedReader);
            (void)offerAuxBlock(blockPtr, pbgzReader ? pbgzReader->getCurrentFileIndex() : 0);
            freeInputPool->push(blockPtr);
            continue;
        }
        const BlockIntake intake = intakeBlock(prefetchedReader, blockPtr);
        if (intake != BlockIntake::DISPATCH) {
            freeInputPool->push(blockPtr);
            if (intake == BlockIntake::SKIP) {
                continue;
            }
            return -1;
        }
        if (blockPtr->getBlockId() == 0 && blockPtr->getTotalDataLen() > 0) {
            fileType = blockPtr->getBlockType();
            prefetchFileType = fileType;
        }
        if (!fileDecisionInvoked && prefetchedReader->blockHasData(blockPtr)) {
            fileDecisionInvoked = true;
            prefetchedDecisionIndex = prefetchedBlocks.size();
            PBGZ_PROF_SCOPE(pbgzprof::READ_DECISION);
            fileDecisionProc(blockPtr);
        }
        if (prefetchFileType == TYPE_UNKNOW) {
            prefetchFileType = blockPtr->getBlockType();
        }
        prefetchedBlocks.push_back(blockPtr);
    }
    return 0;
 }

int32_t CompressEngine::startReadTask() {
    PBGZ_PROF_SCOPE(pbgzprof::READ_TOTAL);
    BlockReader* blockReader = prefetchedReader;
    prefetchedReader = nullptr;
    if (blockReader == nullptr) {
        blockReader = createBlockReader();
    }
    if (blockReader == nullptr) {
        return -1;
    }
    engineReaderReady(blockReader);

    BlockType fileType = prefetchFileType;
    size_t prefetchedIndex = 0;
    while (!prefetchedBlocks.empty()) {
        RoughIOBlock* blockPtr = prefetchedBlocks.front();
        prefetchedBlocks.pop_front();
        if (blockPtr == nullptr) {
            ++prefetchedIndex;
            continue;
        }
        if (prefetchedIndex >= prefetchedDecisionIndex) {
            pretrainBlockProc(blockPtr);
        }
        preDispatchBlock(blockPtr);
        updateInputStatics(blockPtr);
        dispatchInputBlock(blockPtr);
        blockCount++;
        ++prefetchedIndex;
    }

    int64_t readRet = 0;
    if (!prefetchedEof) {
        readRet = 1;
        while (readRet > 0 || readRet == -2) {
            readRet = readOneBlock(blockReader, fileType);
        }
    }
    readLoopPostProc();
    renderStageDrain();
    for (uint32_t i = 0; i < parameter.threadNum; ++i) {
        inputDataPool->push(nullptr);
    }
    releaseBlockReader(blockReader);
    if (readRet < 0 && readRet != -2) {
        LOG_ERROR("Read task ended with an IO error: %ld", readRet);
        return -1;
    }
    return 0;
 }

 /* When the reference is packed in the header, push its blocks downstream. Must stay
    after the writer thread starts (packReference fills the output queue). */
 int32_t CompressEngine::startWorkPreProc() {
    if (pRefGene == nullptr || !isPackRefeInHeader()) {
        return 0;
    }

    int64_t maxRefLen = 0;
    int64_t totolEncLen = 0;
    (void)packReference(maxRefLen, totolEncLen, false, /* syncAux */ true);

    return 0;
 }

Actuator* CompressEngine::createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) {
    Actuator* pActuator = nullptr;
    if (BlockUtil::isFastqBlock(inBlockPtr->getBlockType())) {
        if (parameter.isMakeIndex) {
            /* FASTQ has no alignment columns (RNAME/POS) to index; fail instead of
               silently producing an archive without the requested index. */
            fprintf(stderr, "The -i (index) parameter is only valid for SAM/BAM files.\n");
            return nullptr;
        }
        pActuator = MemoryUtil::safeNewClass<FastqCompressActuator>(inBlockPtr, outBlockPtr, this, pRefGene);
    } else if (inBlockPtr->getBamColumns() != nullptr) {
        /* Structured BAM block (PBGZ_BAM_STRUCT=1): columns instead of SAM text. */
        pActuator = MemoryUtil::safeNewClass<BamCompressActuator>(inBlockPtr, outBlockPtr, this, pRefGene);
    } else if (BlockUtil::isSAMBlock(inBlockPtr->getBlockType()) || BlockUtil::isBAMBlock(inBlockPtr->getBlockType())) {
        pActuator = MemoryUtil::safeNewClass<SamCompressActuator>(inBlockPtr, outBlockPtr, this, pRefGene);
    } else if (inBlockPtr->getBlockType() == BINARY) {
        pActuator = MemoryUtil::safeNewClass<BinaryCompressActuator>(inBlockPtr, outBlockPtr, this);
    }

    if (pActuator == nullptr) {
        /* Don't release blocks here; cleanup is handled uniformly by startWorkTask. */
        LOG_ERROR("Not support block type: %d, blockId=%ld", inBlockPtr->getBlockType(), inBlockPtr->getBlockId());
        return nullptr;
    }

    if (pActuator->initial() != 0) {
        LOG_ERROR("actuator initial failed");
        MemoryUtil::safeDeleteClass(pActuator);
        return nullptr;
    }

    if (BlockUtil::isFastqBlock(inBlockPtr->getBlockType()) || BlockUtil::isSAMBlock(inBlockPtr->getBlockType())
       || BlockUtil::isBAMBlock(inBlockPtr->getBlockType())) {
        pActuator = actuatorPreProc(pActuator, inBlockPtr, outBlockPtr);
    }

    return pActuator;
}
