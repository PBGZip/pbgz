/*
 * decompress_engine.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <set>
#include <cstring>

#include "decompress_engine.h"
#include "pbgz_index.h"   /* SamIndex, used by the index paths below */
#include "genomic_region.h"
#include "utils/path_util.h"
#include "coder_json.h"
#include "coder_ppmd.h"
#include "pbgz_types.h"
#include "codec_actuator_adapter.h"
#include "sam_info.h"
#include "pbgz_context.h"
#include "sam_actuator.h"
#include "utils/checksum.h"

#include <bzlib.h>

namespace {

bool isBamSeqStream(const std::string& name)
{
    return name == "SEQR" || name == "SEQR_M" || name == "SEQR_RUN" ||
           name == "SEQR_VAL";
}

bool bamBlockNeedsReference(const Json::Value& blockMeta, uint32_t requiredFields)
{
    if (!blockMeta.isMember("bam") || !blockMeta["bam"].isObject()) {
        return false;
    }
    const Json::Value& bamMeta = blockMeta["bam"];
    if (!bamMeta.isMember("streams") || !bamMeta["streams"].isArray()) {
        return false;
    }
    const bool partial = (requiredFields & PBGZ_FIELD_ALL) != PBGZ_FIELD_ALL;
    const bool needSeq = !partial ||
                         (requiredFields & (PBGZ_FIELD_SEQ | PBGZ_FIELD_QUAL)) != 0;
    const bool needAux = !partial || (requiredFields & PBGZ_FIELD_AUX) != 0;
    for (const auto& sm : bamMeta["streams"]) {
        if (!sm.isObject() || !sm.isMember("name")) {
            continue;
        }
        const std::string name = sm["name"].asString();
        if (needSeq && isBamSeqStream(name)) {
            return true;
        }
        if (needAux && name.rfind("TAGD_", 0) == 0) {
            return true;
        }
    }
    return false;
}

}  // namespace

BlockReader* DecompressEngine::createBlockReader() {
    PbgzBlockReader* pbgzReader = MemoryUtil::safeNewClass<PbgzBlockReader>(ioReader);
    if (pbgzReader->init() != 0) {
        LOG_ERROR("Open pbgz archive failed.");
        MemoryUtil::safeDeleteClass(pbgzReader);
        return nullptr;
    }
    baseFileMeta = pbgzReader->getBaseFileMeta();
    // Block-size upper bound written during compression, for the actuator's output buffer
    if (baseFileMeta.getMetaData().isMember("block_size")) {
        fileBlockSize = baseFileMeta.getMetaData("block_size").asUInt();
    }
    if (!parameter.refeGenePos.empty()) {
        auto srcTypeOf = [](const Json::Value& m) -> BlockType {
            if (m.isMember("srcFileType")) {
                return (BlockType)m["srcFileType"].asUInt();
            }
            return TYPE_UNKNOW;
        };
        BlockType srcType = srcTypeOf(baseFileMeta.getMetaData());
        if (srcType != SAM && srcType != BAM) {
            fprintf(stderr, "The -p (position) parameter is only valid for SAM/BAM files.\n");
            MemoryUtil::safeDeleteClass(pbgzReader);
            return nullptr;
        }
    }
    /* POS delta prior: hex-encoded in base file meta, parsed once here. */
    if (baseFileMeta.getMetaData().isMember("pos_prior")) {
        const std::string& hex = baseFileMeta.getMetaData("pos_prior").asString();
        auto nib = [](char c) -> int {
            if (c >= '0' && c <= '9') return c - '0';
            if (c >= 'a' && c <= 'f') return c - 'a' + 10;
            if (c >= 'A' && c <= 'F') return c - 'A' + 10;
            return -1;
        };
        bool ok = (hex.size() % 2 == 0);
        std::vector<uint8_t> prior;
        prior.reserve(hex.size() / 2);
        for (size_t i = 0; ok && i + 1 < hex.size(); i += 2) {
            int h = nib(hex[i]), l = nib(hex[i + 1]);
            if (h < 0 || l < 0) {
                ok = false;
                break;
            }
            prior.push_back((uint8_t)((h << 4) | l));
        }
        if (ok && !prior.empty()) {
            posPriorBlob = std::make_shared<const std::vector<uint8_t>>(std::move(prior));
            LOG_INFO("Loaded POS prior: %zu bytes", posPriorBlob->size());
        }
    }

    if (!initRefGene(pbgzReader)) {
        LOG_INFO("Init reference for decompress failed");
        MemoryUtil::safeDeleteClass(pbgzReader);
        return nullptr;
    }

    if (parameter.inputFile != STDIN && !parameter.refeGenePos.empty()) {
        if (!initRefeIndex()) {
            LOG_ERROR("Init reference index for decompress failed");
            MemoryUtil::safeDeleteClass(pbgzReader);
            return nullptr;
        }
        GenomicRegion region;
        if (!parseGenomicRegion(parameter.refeGenePos, region)) {
            LOG_WARNING("Invalid region \"%s\"; no records will be selected", parameter.refeGenePos.c_str());
            refPosChrName.clear();
            refPosBegin = 0;
            refPosEnd = 0;
            refPosRegionValid = false;
        } else {
            refPosChrName = region.chrom;
            refPosBegin = region.begin;
            refPosEnd = region.end;
            refPosRegionValid = true;
            LOG_DEBUG("refPosChrName = %s, refPosBegin = %u, refPosEnd = %u",
                      refPosChrName.c_str(), refPosBegin, refPosEnd);
        }
    }

    /* Region iterator: consume block 0 (header) to build SamInfo, then jump to the
       indexed data block. The header block itself is not re-emitted to the caller. */
    if (seekOffset != 0) {
        if (!readHeaderForSeek(pbgzReader) || pbgzReader->seekToOffset(seekOffset) != 0) {
            LOG_ERROR("Seek to block offset %llu failed", (unsigned long long)seekOffset);
            MemoryUtil::safeDeleteClass(pbgzReader);
            return nullptr;
        }
        /* The writer's reorder cache starts at this block id; block 0 (header) was
           consumed for SamInfo and is not emitted to the caller. */
        if (seekBlockId != 0) {
            setBlockIdToWrite((int64_t)seekBlockId);
        }
    }

    return pbgzReader;
}

bool DecompressEngine::readHeaderForSeek(PbgzBlockReader* blockReader)
{
    if (blockReader == nullptr) {
        return false;
    }

    RoughIOBlock headerIn(1u << 20);
    RoughIOBlock headerOut(1u << 20);
    const int64_t n = blockReader->readBlock(&headerIn);
    if (n <= 0) {
        LOG_ERROR("Seek: failed to read header block");
        return false;
    }
    if (headerIn.getMetaLen() == 0) {
        LOG_ERROR("Seek: first block has no metadata");
        return false;
    }

    SamCodecActuator headerActuator(&headerIn, &headerOut, this, pRefGene);
    headerActuator.initMetaInfo();
    if (headerActuator.decompressHeader(&headerOut) != 0) {
        LOG_ERROR("Seek: failed to decompress header block");
        return false;
    }
    if (headerOut.getDataLen() > 0) {
        seekHeaderText.assign(headerOut.getBuffer(),
                              headerOut.getBuffer() + headerOut.getDataLen());
    }
    return true;
}

BlockWriter* DecompressEngine::createBlockWriter() {
    if (parameter.isDecToBam) {
        if (parameter.rawBamOutput) {
            /* Library raw-BAM stream: the output blocks already hold the BAM header
               and records; write payload bytes without BGZF framing. */
            BlockWriter* blockWriter = MemoryUtil::safeNewClass<BlockWriter>(ioWriter);
            if (blockWriter == nullptr) {
                LOG_ERROR("Failed to create raw bam writer.");
                return nullptr;
            }
            return blockWriter;
        }
        /* -b: write BAM. BGZF deflate workers are sized at one per three coding
           threads, rounded up (see bamDeflateThreadNum). */
        BlockWriter* blockWriter = MemoryUtil::safeNewClass<BamWriter>(
            ioWriter, bamDeflateThreadNum(parameter.threadNum));
        if (blockWriter == nullptr) {
            LOG_ERROR("Failed to create bam writer.");
            return nullptr;
        }
        return blockWriter;
    }
    BlockWriter* blockWriter = BlockFactory::createBlockWriter(ioWriter);
    if (blockWriter == nullptr) {
        LOG_ERROR("Failed to create block writer.");
        return nullptr;
    }
    return blockWriter;
}

void DecompressEngine::releaseBlockReader(BlockReader* &blockReader) {
    MemoryUtil::safeDeleteClass(blockReader);
}

void DecompressEngine::releaseBlockWriter(BlockWriter* &blockWriter) {
    /* Under -b, finish the BamWriter: flush the residual BGZF block and append the EOF marker. */
    BamWriter* bamWriter = dynamic_cast<BamWriter*>(blockWriter);
    if (bamWriter != nullptr && 0 != bamWriter->finish()) {
        LOG_ERROR("Bam writer finish failed.");
    }
    MemoryUtil::safeDeleteClass(blockWriter);
}

bool DecompressEngine::initRefGene(PbgzBlockReader* blockReader) {
    if (blockReader == nullptr) {
        return false;
    }

    if (!baseFileMeta.getMetaData("refe").isObject()) {
        LOG_DEBUG("No reference");
        return true;
    }
    refeMeta = baseFileMeta.getMetaData("refe");
    hasRefeMeta = true;

    const int64_t refeBlocks = refeMeta["blocks"].asInt64();
    LOG_DEBUG("Reference blocks = %lld", (long long)refeBlocks);

    /* New archives record whether the encoder actually used the reference. An external
       reference (-n / --refunpack) is then optional when it was never needed. Older
       archives have no flag and keep the historical mandatory-reference behaviour. */
    refeRequired = !refeMeta.isMember("required") ||
                   refeMeta["required"].asBool();
    if (refeBlocks == 0 && !refeRequired) {
        LOG_INFO("Reference was not used by the encoder; no external reference needed");
        return true;
    }

    if (refeBlocks > 0) {
        /* Packed reference is required by the archive and lives entirely in it;
           a decode failure here cannot be recovered by an external FASTA. */
        if (unpackReference(blockReader, refeMeta)) {
            return true;
        }
        LOG_ERROR("Packed reference unpack failed");
        return false;
    }

    /* External reference archive. If a reference was supplied, validate it now;
       otherwise defer loading until a block actually needs reference data. */
    if (!parameter.referenceGenic.empty()) {
        return loadExternalReference();
    }
    LOG_INFO("External reference deferred until a block needs reference data");
    return true;
}

bool DecompressEngine::loadExternalReference() {
    if (pRefGene != nullptr) {
        return true;
    }
    if (!hasRefeMeta) {
        return true;
    }
    if (refeLoadFailed) {
        return false;
    }
    const Json::Value& metaRefe = refeMeta;
    const std::string fastaName = metaRefe["fasta_name"].asString();
    const int64_t fastaLength = metaRefe["fasta_len"].asInt64();

    const std::string refeHashName =
        metaRefe.isMember(kChecksumMethodKey)
            ? metaRefe[kChecksumMethodKey].asString()
            : (baseFileMeta.getMetaData().isMember(kChecksumMethodKey)
                   ? baseFileMeta.getMetaData(kChecksumMethodKey).asString()
                   : std::string());
    const ChecksumType refeChecksumType = checksumTypeFromName(refeHashName);
    const char* refeHashKey = (refeChecksumType == ChecksumType::FarmHash128)
                                  ? "fasta_hash" : "fasta_md5";
    const std::string expectedRefeHash = metaRefe.isMember(refeHashKey)
                                             ? metaRefe[refeHashKey].asString()
                                             : std::string();

    std::string fastaNameInput = parameter.referenceGenic;
    if (fastaNameInput.empty()) {
        printFastqFileNotMatchInfo(metaRefe);
        LOG_ERROR("reference file needs to be specified to complete decompression");
        refeLoadFailed = true;
        return false;
    }

    fastaNameInput = PathUtil::getAbsPath(fastaNameInput);
    int64_t fastqFileLenInput = PathUtil::getFileSize(fastaNameInput);
    /* check whether fasta is matched */
    if (PathUtil::getFileName(fastaNameInput) != fastaName) {
        fastaNameInput = PathUtil::getAbsPath(fastaNameInput);
        printFastqFileNotMatchInfo(metaRefe);
        LOG_ERROR("initialize reference failed: used fasta %s, should be %s", fastaNameInput.c_str(), fastaName.c_str());
        refeLoadFailed = true;
        return false;
    }
    if (fastaLength != fastqFileLenInput) {
        printFastqFileNotMatchInfo(metaRefe);
        LOG_ERROR("initialize reference failed: used fasta file len %ld, should be %ld", fastqFileLenInput, fastaLength);
        refeLoadFailed = true;
        return false;
    }

    pRefGene = MemoryUtil::safeNewClass<Reference>(parameter.referenceGenic, parameter.threadNum,
                                                   refeChecksumType);
    if (pRefGene == nullptr) {
        refeLoadFailed = true;
        return false;
    }
    pRefGene->setNiFile(parameter.niIndexFile);
    pRefGene->setFaiFile(parameter.faiIndexFile);
    pRefGene->setGziFile(parameter.gziIndexFile);
    /* SAM/BAM need only the reference base sequence, so skip the read-mapping index;
       the type comes from srcFileType, defaulting conservatively to unknown. */
    BlockType srcType = TYPE_UNKNOW;
    {
        const Json::Value& meta = baseFileMeta.getMetaData();
        if (meta.isMember("srcFileType")) {
            const uint32_t v = meta["srcFileType"].asUInt();
            if (v == (uint32_t)SAM || v == (uint32_t)BAM || v == (uint32_t)FASTQ_GEN2 ||
                v == (uint32_t)FASTQ_GEN3 || v == (uint32_t)BINARY) {
                srcType = (BlockType)v;
            }
        }
    }
    const bool needIndex = !(srcType == SAM || srcType == BAM);
    /* Decoding never packs the reference: BAM/SAM can read the squash on demand. */
    pRefGene->setDemandMode(!needIndex);
    const bool ok = needIndex ? pRefGene->makeIndex() : pRefGene->makeSquashIndex();
    if (!ok) {
        LOG_ERROR("initialize reference failed");
        MemoryUtil::safeDeleteClass(pRefGene);
        pRefGene = nullptr;
        refeLoadFailed = true;
        return false;
    }

    /* Verify the supplied FASTA when the file carries a checksum.  An NI reference is
       already covered by the NI payload checksum.  A demand-loaded FAI reference has
       no whole-FASTA checksum pass (that would defeat the on-demand load), while a
       full FAI-backed load still verifies the checksum. */
    const bool skipChecksumByDemandFai =
        pRefGene->loadedFromFaiFile() && pRefGene->isDemandMode();
    if (!expectedRefeHash.empty() && !pRefGene->loadedFromNiFile() &&
        !skipChecksumByDemandFai) {
        const std::string actualRefeHash = pRefGene->getFastaChecksum();
        if (actualRefeHash.empty() || actualRefeHash != expectedRefeHash) {
            printFastqFileNotMatchInfo(metaRefe);
            LOG_ERROR("initialize reference failed: %s checksum mismatch (expected %s, got %s)",
                      checksumTypeName(refeChecksumType), expectedRefeHash.c_str(),
                      actualRefeHash.c_str());
            MemoryUtil::safeDeleteClass(pRefGene);
            pRefGene = nullptr;
            refeLoadFailed = true;
            return false;
        }
    }
    return true;
}

bool DecompressEngine::ensureReferenceLoaded() {
    if (pRefGene != nullptr || !hasRefeMeta || !refeRequired) {
        return true;
    }
    std::lock_guard<std::mutex> lock(refLoadMutex);
    if (pRefGene != nullptr) {
        return true;
    }
    return loadExternalReference();
}

void DecompressEngine::printFastqFileNotMatchInfo(const Json::Value& metaRefe) {
    fprintf(stderr, "need to specify the following FASTA file:\n\n");
    fprintf(stderr, "\t%-12s : %s\n", "File Name", metaRefe["fasta_name"].asString().c_str());
    fprintf(stderr, "\t%-12s : %ld\n", "File Length", metaRefe["fasta_len"].asInt64());
    const ChecksumType infoType = checksumTypeFromName(
        metaRefe.isMember(kChecksumMethodKey)
            ? metaRefe[kChecksumMethodKey].asString()
            : std::string());
    const char* infoKey = (infoType == ChecksumType::FarmHash128) ? "fasta_hash" : "fasta_md5";
    fprintf(stderr, "\t%-12s : %s\n", "File Hash",
            metaRefe.isMember(infoKey) ? metaRefe[infoKey].asString().c_str() : "");
}

bool DecompressEngine::initRefeIndex() {
    const std::string indexFileName = parameter.inputFile + ".pbgzi";
    if (!PathUtil::fileExists(indexFileName)) {
        LOG_ERROR("Index file(%s) is not exists.", indexFileName.c_str());
        return false;
    }
    if (!PathUtil::fileReadble(indexFileName)) {
        LOG_ERROR("no permission to access index file %s.", indexFileName.c_str());
        return false;
    }
    if (!SamIndex::getInstance().loadFromFile(indexFileName)) {
        LOG_ERROR("Load index file(%s) failed.", indexFileName.c_str());
        return false;
    }
    return true;
}

int64_t DecompressEngine::readBlocks(BlockReader* blockReader)  {
    if (!parameter.refeGenePos.empty()) {
        return readBlockByPostition(blockReader);
    } else {
        return CodecEngine::readBlocks(blockReader);
    }
}

bool DecompressEngine::archiveIsBamArchive() {
    const Json::Value& base = baseFileMeta.getMetaData();
    if (base.isMember("srcFileType")) {
        const uint32_t v = base["srcFileType"].asUInt();
        if (v == (uint32_t)BAM) {
            return true;
        }
        if (v == (uint32_t)SAM) {
            return false;
        }
    }
    return archiveIsBamFallback.load(std::memory_order_relaxed);
}

/*
 * Output routing.  A native BAM block (BamDecompressActuator or a BAM-archive
 * binary fallback) is already record bytes: with -b it goes straight to the
 * BGZF writer; with SAM output it goes through the independent BAM->SAM stage.
 * SAM text blocks keep their original path (direct when writing SAM, through
 * the independent SAM->BAM stage when writing BAM).
 */
void DecompressEngine::dispatchOutputBlock(RoughIOBlock* blockPtr) {
    if (blockPtr == nullptr) {
        return;
    }
    if (blockPtr->getBlockType() == BINARY && blockPtr->getDataLen() > 0 &&
        !blockPtr->isBamPrebuilt() && blockPtr->getBlockId() != 0 &&
        archiveIsBamArchive()) {
        /* BAM structured block that fell back to the generic binary coder:
           its payload is the raw BAM record stream of that block. */
        blockPtr->setBamPrebuilt(true);
    }

    if (parameter.isDecToBam) {
        if (blockPtr->isBamPrebuilt()) {
            const uint8_t* buf = blockPtr->getBuffer();
            const bool isHeader = blockPtr->getDataLen() >= 4 &&
                                  memcmp(buf, "BAM\1", 4) == 0;
            if (!isHeader) {
                outputDataPool->push(blockPtr);
                return;
            }
        }
        if (bamConvertPool == nullptr) {
            outputDataPool->push(blockPtr);
        } else {
            bamConvertPool->push(blockPtr);
        }
        return;
    }

    if (blockPtr->isBamPrebuilt() && blockPtr->getDataLen() > 0) {
        if (ensureBamToSamStage() != 0) {
            LOG_ERROR("Failed to start BAM->SAM conversion stage.");
            taskFailed.store(true);
            outputDataPool->push(blockPtr);
            return;
        }
        bamToSamPool->push(blockPtr);
    } else {
        outputDataPool->push(blockPtr);
    }
}

int32_t DecompressEngine::startOutputStage() {
    if (!parameter.isDecToBam) {
        return 0;
    }
    bamConvertPool = std::make_unique<BlockingQueueType>();
    /* Keep the in-flight window at least as wide as the worker set, so coder threads do
       not stall waiting for the converter's queue. */
    bamConvertPool->setCapility((parameter.threadNum << 1) + 2);
    bamConvertThreads.emplace_back(&DecompressEngine::bamConvertWorker, this);
    if (parameter.verbose) {
        fprintf(stderr, "[pipeline] SAM->BAM conversion stage up (1 thread)\n");
    }
    return 0;
}

int32_t DecompressEngine::ensureBamToSamStage() {
    if (bamToSamStageUp.load(std::memory_order_acquire)) {
        return 0;
    }
    std::lock_guard<std::mutex> lock(convertStageMutex);
    if (bamToSamPool != nullptr) {
        bamToSamStageUp.store(true, std::memory_order_release);
        return 0;
    }
    bamToSamPool = std::make_unique<BlockingQueueType>();
    bamToSamPool->setCapility((parameter.threadNum << 1) + 2);
    bamToSamThreads.emplace_back(&DecompressEngine::bamToSamWorker, this);
    bamToSamStageUp.store(true, std::memory_order_release);
    if (parameter.verbose) {
        fprintf(stderr, "[pipeline] BAM->SAM conversion stage up (1 thread)\n");
    }
    return 0;
}

void DecompressEngine::drainOutputStage() {
    auto drain = [](std::unique_ptr<BlockingQueueType>& pool, std::vector<std::thread>& threads) {
        if (pool == nullptr || threads.empty()) {
            return;
        }
        pool->push(nullptr);
        for (auto& t : threads) {
            if (t.joinable()) {
                t.join();
            }
        }
        threads.clear();
        pool.reset();
    };
    drain(bamConvertPool, bamConvertThreads);
    drain(bamToSamPool, bamToSamThreads);
    bamToSamStageUp.store(false, std::memory_order_release);
}

void DecompressEngine::bamConvertWorker() {
    pbgz_ctx::Scope scope(runtimeContext.get());
    pthread_setname_np(pthread_self(), "sam2bam");
    /* The per-block line conversion keeps its own small budget; the stage itself is the
       dedicated thread that decouples it from the writer. */
    SamToBamConverter converter(bamConvertThreadNum(parameter.threadNum));
    bool seeded = false;
    std::map<int64_t, RoughIOBlock*> pending;
    bool headerDone = false;

    auto forward = [this, &converter](RoughIOBlock* block) {
        if (converter.convert(block) != 0) {
            LOG_ERROR("SAM->BAM conversion failed for block(%ld)", (long)block->getBlockId());
            taskFailed.store(true);
        }
        outputDataPool->push(block);
    };
    auto flushPending = [&]() {
        for (auto& entry : pending) {
            forward(entry.second);
        }
        pending.clear();
    };

    while (true) {
        RoughIOBlock* block = bamConvertPool->get();
        if (block == nullptr) {
            break;
        }

        /* A region seek consumed the header block before any worker started;
           seed the reference table from the reader-captured header now that it is
           guaranteed to be published (the first data block carries the barrier). */
        if (!seeded && !seekHeaderText.empty()) {
            converter.seedHeader(seekHeaderText.data(), seekHeaderText.size());
            seeded = true;
            headerDone = true;
        }
        if (!headerDone) {
            const bool alignment = BlockUtil::isSAMBlock(block->getBlockType()) ||
                                   BlockUtil::isBAMBlock(block->getBlockType());
            /* Block 0 carries the SAM header; a data block can still overtake it in the
               completion queue, so hold such blocks until the header is converted. */
            const bool headerCandidate = block->getBlockId() == 0 ||
                (alignment && block->getDataLen() > 0 && block->getBuffer()[0] == '@');
            if (alignment && !headerCandidate) {
                pending[block->getBlockId()] = block;
                /* Region/partial streams may have no header block; after an in-flight
                   window, synthesize one instead of waiting forever. */
                if (pending.size() >= (size_t)parameter.threadNum + 1) {
                    headerDone = true;
                    auto it = pending.begin();
                    RoughIOBlock* first = it->second;
                    pending.erase(it);
                    forward(first);
                    flushPending();
                }
                continue;
            }
            headerDone = true;
        }

        forward(block);
        if (!pending.empty()) {
            flushPending();
        }
    }
    flushPending();
}

void DecompressEngine::bamToSamWorker() {
    pbgz_ctx::Scope scope(runtimeContext.get());
    pthread_setname_np(pthread_self(), "bam2sam");
    BamToSamConverter converter;
    while (true) {
        RoughIOBlock* block = bamToSamPool->get();
        if (block == nullptr) {
            break;
        }
        if (converter.convert(block) != 0) {
            LOG_ERROR("BAM->SAM conversion failed for block(%ld)", (long)block->getBlockId());
            taskFailed.store(true);
        }
        outputDataPool->push(block);
    }
}

int64_t DecompressEngine::readBlockByPostition(BlockReader* blockReader) {
    if (blockReader == nullptr) {
        return -1;
    }

    // Read the first block to parse the Pbgz file header
    std::unique_ptr<RoughIOBlock> inBlockPtr = std::make_unique<RoughIOBlock>(getBlockSize());
    if (inBlockPtr == nullptr) {
        LOG_ERROR("Get free block failed.");
        return -1;
    }
    std::unique_ptr<RoughIOBlock> outBlockPtr = std::make_unique<RoughIOBlock>(getBlockSize());
    if (outBlockPtr == nullptr) {
        LOG_ERROR("Get free block failed.");
        return -1;
    }

    std::unique_ptr<SamCodecActuator> actuator;
    std::vector<uint8_t> headerText;
    do {
        inBlockPtr->reset();
        int64_t ret = blockReader->readBlock(inBlockPtr.get(), TYPE_UNKNOW);
        if (ret <= 0) {
            break;
        }
        if (BlockUtil::isAuxiliaryBlock(inBlockPtr->getBlockType())) {
            /* Auxiliary blocks (e.g. the QUAL prior) are not data blocks; hand them to
               the consumer rather than parsing them as a SAM header. */
            PbgzBlockReader* pbgzReader = dynamic_cast<PbgzBlockReader*>(blockReader);
            (void)offerAuxBlock(inBlockPtr.get(),
                                pbgzReader ? pbgzReader->getCurrentFileIndex() : 0);
            continue;
        }
        outBlockPtr->reset();
        actuator = std::make_unique<SamCodecActuator>(inBlockPtr.get(), outBlockPtr.get(), this, pRefGene);
        actuator->initMetaInfo();
        if (actuator->getHeadLineNumber() > 0) {
            actuator->decompressHeader(outBlockPtr.get());
            if (headerText.empty() && outBlockPtr->getDataLen() > 0) {
                headerText.assign(outBlockPtr->getBuffer(),
                                  outBlockPtr->getBuffer() + outBlockPtr->getDataLen());
            }
        }
        if (actuator->getHeadLineNumber() == 0 || actuator->getSamLineNumber() > 0) {
            break;
        }
    } while (true);

    uint16_t chrIndex = 65535;
    if (refPosRegionValid && !refPosChrName.empty()) {
        chrIndex = SamInfo::getInstance().getChrNameIndex(refPosChrName);
    }

    /* Region streams have no header block in the selected block list; emit a synthetic
       BAM header block (blockId 0) so both SAM and BAM output remain valid complete files.
       This happens even for an invalid/unknown region, matching CRAM's header-only output. */
    if (!headerText.empty()) {
        std::vector<uint8_t> bamHeader;
        if (buildBamHeaderFromSamText(headerText.data(), headerText.size(), bamHeader) == 0 &&
            !bamHeader.empty()) {
            RoughIOBlock* hdr = freeOutputPool->get();
            if (hdr != nullptr) {
                hdr->reset();
                if (hdr->ensureCapacity(bamHeader.size()) == 0) {
                    memcpy(hdr->getBuffer(), bamHeader.data(), bamHeader.size());
                    hdr->setDataLen((int64_t)bamHeader.size());
                    hdr->setBlockId(0);
                    hdr->setBlockType(BAM);
                    hdr->setBamPrebuilt(true);
                    dispatchOutputBlock(hdr);
                } else {
                    freeOutputPool->push(hdr);
                }
            }
        }
    }

    if (!refPosRegionValid) {
        return 0;
    }
    if (chrIndex == 65535) {
        LOG_WARNING("Region \"%s\" specifies an invalid region or unknown reference; no records selected",
                    parameter.refeGenePos.c_str());
        return 0;
    }

    std::set<std::pair<uint32_t, int64_t>> blockList;
    SamIndex::getInstance().getSamBlockByRef(chrIndex, refPosBegin, refPosEnd, blockList);

    SeekableReader* fileReader = dynamic_cast<SeekableReader*>(ioReader);
    if (fileReader != nullptr) {
        BlockType fileType = TYPE_UNKNOW;
        for (auto block : blockList) {
            fileReader->seekIO(block.second);
            int64_t ret = readOneBlock(blockReader, fileType);
            if (ret <= 0) {
                break;
            }
        }
    } else {
        PipeReader* pipeReader = dynamic_cast<PipeReader*>(ioReader);
        if (pipeReader != nullptr) {
            BlockType fileType = TYPE_UNKNOW;
            int64_t ret = 0;
            do {
                RoughIOBlock* blockPtr = freeInputPool->get();
                if (blockPtr == nullptr) {
                    LOG_ERROR("Get free block failed.");
                    return -1;
                }
                blockPtr->reset();

                int64_t ret = blockReader->readBlock(blockPtr, fileType);
                if (ret <= 0) {
                    freeInputPool->push(blockPtr);
                    return ret;
                }

                if (BlockUtil::isAuxiliaryBlock(blockPtr->getBlockType())) {
                    PbgzBlockReader* pbgzReader = dynamic_cast<PbgzBlockReader*>(blockReader);
                    (void)offerAuxBlock(blockPtr, pbgzReader ? pbgzReader->getCurrentFileIndex() : 0);
                    freeInputPool->push(blockPtr);
                    continue;
                }

                bool isMatch = false;
                for (auto block : blockList) {
                    if (blockPtr->getBlockId() == block.first) {
                        updateInputStatics(blockPtr);
                        inputDataPool->push(blockPtr);
                        if (ret > 0) {
                            blockCount++;
                        }
                        isMatch = true;
                        break;
                    }
                }
                if (!isMatch) {
                    freeInputPool->push(blockPtr);
                }
            } while (ret > 0 || ret == -2);
        }
    }
    return 0;
}

bool QualPriorConsumer::claim(RoughIOBlock* blockPtr, int64_t packageIndex) {
    if (blockPtr == nullptr || blockPtr->getBlockType() != QUAL_PRIOR) {
        return false;
    }

    {
        /* Already cached (e.g. fetched by a random-access seek): claim without re-decompressing. */
        std::lock_guard<std::mutex> lock(mutex);
        if (byPackage.find(packageIndex) != byPackage.end()) {
            return true;
        }
    }

    coder_json cmeta;
    Json::Value meta;
    cmeta.decoder(blockPtr->getMetaBuffer(), blockPtr->getMetaLen(), meta);
    if (meta["coder"]["magic"].asString() != "bzip2") {
        LOG_ERROR("Unknown qual prior coder: %s", meta["coder"]["magic"].asString().c_str());
        return true;
    }

    const unsigned int srcLen = (unsigned int)meta["srclen"].asUInt64();
    const unsigned int dstLen = (unsigned int)meta["dstlen"].asUInt();
    if (srcLen == 0 || dstLen == 0 || blockPtr->getDataLen() < dstLen) {
        LOG_ERROR("Qual prior block malformed: srclen=%u dstlen=%u datalen=%u",
                  srcLen, dstLen, blockPtr->getDataLen());
        return true;
    }

    std::vector<uint8_t> plain(srcLen);
    unsigned int outLen = srcLen;
    int rc = BZ2_bzBuffToBuffDecompress((char*)plain.data(), &outLen,
                                        (char*)(void*)blockPtr->getBuffer(), dstLen, 0, 0);
    if (rc != BZ_OK || outLen != srcLen) {
        LOG_ERROR("Decompress qual prior failed, rc=%d, outLen=%u, expect=%u", rc, outLen, srcLen);
        return true;
    }

    {
        std::lock_guard<std::mutex> lock(mutex);
        byPackage[packageIndex] = std::make_shared<const std::vector<uint8_t> >(std::move(plain));
    }
    LOG_INFO("Qual prior loaded for package %lld: %u -> %u bytes", (long long)packageIndex, dstLen, srcLen);
    return true;
}

bool DecompressEngine::unpackReference(PbgzBlockReader* blockReader, Json::Value& refeMeta) {
    int64_t refeSquashLen = refeMeta["squash_len"].asInt64();
    std::string fastaName = refeMeta["fasta_name"].asString();
    int64_t maxLen = 16 << 20;
    if (refeMeta.isMember("max_block_len")) {
        maxLen = refeMeta["max_block_len"].asInt64();
    }
    int64_t blocks = refeMeta["blocks"].asInt64();
    std::string md5Packed = refeMeta["md5"].asString();
    int64_t offset = 0;
    if (refeMeta.isMember("offset")) {
        offset = refeMeta["offset"].asInt64();
        LOG_INFO("Reference offset = %lld", offset);
    }

    SeekableReader* fileReader = nullptr;
    size_t readPos = 0;
    if (offset > 0) {
        fileReader = dynamic_cast<SeekableReader*>(ioReader);
        if (fileReader == nullptr) {
            return false;
        }
        readPos = fileReader->getCurrentPos();
        /* refe offset is relative to this package's start, not absolute; add the
           package start so concatenated packages still resolve. */
        fileReader->seekIO((int64_t)blockReader->getCurrentFileStart() + offset);
    }
    const int64_t pcnt = parameter.threadNum;
    /* Heap vector because pcnt is runtime-dependent (no VLA). */
    std::vector<RoughIOBlock*> block((size_t)pcnt);
    for (int64_t n = 0; n < pcnt; n++) {
        block[n] = MemoryUtil::safeNewClass<RoughIOBlock>(maxLen);
    }
    
    BlockingQueue<RoughIOBlock*> inputPool(pcnt);
    BlockingQueue<RoughIOBlock*> inputBlock(1);
    pRefGene =  MemoryUtil::safeNewClass<Reference>(fastaName, parameter.threadNum);
    uint8_t* refeSquash = pRefGene->initSquashByStream(refeSquashLen);

    std::atomic<bool> decodeFailed{false};
    std::vector<std::thread> tpools;
    for (int64_t n = 0; n < blocks; n++) {
        if (n < pcnt) {
            blockReader->readBlock(block[n]);
            inputPool.push(block[n]);
            tpools.push_back(std::thread([&inputPool, &inputBlock, &refeSquash, &decodeFailed]() {
                auto failBlock = [&](RoughIOBlock* currBlock) {
                    decodeFailed.store(true, std::memory_order_relaxed);
                    inputBlock.push(currBlock);
                };
                for (;;) {
                    RoughIOBlock* currBlock = inputPool.get();
                    if (currBlock == nullptr) {
                        return;
                    }
                    if (decodeFailed.load(std::memory_order_relaxed)) {
                        inputBlock.push(currBlock);
                        continue;
                    }
                    /* Parse this block's meta to get its stream and encoder info */
                    coder_json cmeta;
                    Json::Value refBlockMeta;
                    cmeta.decoder(currBlock->getMetaBuffer(), currBlock->getMetaLen(), refBlockMeta);
                    if (refBlockMeta["coder"]["magic"].asString() == "coder_ppmd") {
                        int64_t offset = refBlockMeta["offset"].asInt64();
                        int32_t srcLen = refBlockMeta["srclen"].asInt();
                        int32_t dstLen = refBlockMeta["dstlen"].asInt();

                        /* Destination offset within the reference squash */
                        if (currBlock->getDataLen() != dstLen) {
                            LOG_ERROR("reference unpack failed in block %ld: encoded length expect %ld, actual is %ld",
                                refBlockMeta["block"].asInt(), dstLen, currBlock->getDataLen());
                            failBlock(currBlock);
                            continue;
                        }
                        coder_io refeIo(currBlock->getBuffer(), currBlock->getDataLen());
                        refeIo.meta = refBlockMeta["coder"];
                        coder_ppmd cppmd(&refeIo);
                        int32_t len = cppmd.decode(refeSquash + offset, srcLen);
                        if (srcLen != len) {
                            LOG_ERROR("reference unpack failed in block %ld: encoded length expect %ld, actual is %ld",
                                    refBlockMeta["block"].asInt(), srcLen, len);
                            failBlock(currBlock);
                            continue;
                        } 
                    } else {
                        LOG_ERROR("undefined coder %s", refBlockMeta["coder"]["magic"].asString().c_str());
                        failBlock(currBlock);
                        continue;
                    }
                    inputBlock.push(currBlock);
                }
            }));
        } else {
            RoughIOBlock* current = inputBlock.get(); 
            blockReader->readBlock(current);
            inputPool.push(current);
        }
    }

    if (fileReader != nullptr && readPos != 0) {
        fileReader->seekIO(readPos);
    }

    uint32_t poolSize = tpools.size();
    for (uint32_t i= 0; i < poolSize; ++i) {
        (void)inputBlock.get();
        inputPool.push(nullptr);
    }

    for (auto &t : tpools) {
        if (t.joinable()) {
            t.join();
        }
    }
    
    for (int64_t n = 0; n < pcnt; n++) {
        MemoryUtil::safeDeleteClass(block[n]);
    }
    if (decodeFailed.load(std::memory_order_relaxed)) {
        MemoryUtil::safeDeleteClass(pRefGene);
        return false;
    }
    return true;
}

Actuator* DecompressEngine::createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) {
     if (parameter.isMakeIndex) {
        fprintf(stderr, "Binary file will not make index.");
        parameter.isMakeIndex = false;
    }

    Actuator* pActuator = nullptr;
    const BlockType type = inBlockPtr->getBlockType();
    if (inBlockPtr->getBlockId() == 0) {
        archiveIsBamFallback.store(type == BAM, std::memory_order_relaxed);
    }
    if (BlockUtil::isFastqBlock(type)) {
        pActuator = MemoryUtil::safeNewClass<FastqDecompressActuator>(inBlockPtr, outBlockPtr, this, pRefGene);
    } else if (BlockUtil::isSAMBlock(type) || BlockUtil::isBAMBlock(type)) {
        /* Route strictly by the block's own codec meta: BAM-codec blocks go to
           BamDecompressActuator, everything else (SAM records and SAM headers) goes to
           SamDecompressActuator.  The decoded meta is handed over so it is decoded once. */
        Json::Value blockMeta;
        {
            coder_json metaCoder;
            metaCoder.decoder(inBlockPtr->getMetaBuffer(), (int32_t)inBlockPtr->getMetaLen(),
                              blockMeta);
        }
        bool needsRef = false;
        if (blockMeta.isMember("bam")) {
            needsRef = bamBlockNeedsReference(blockMeta, parameter.requiredFields);
        } else if (!blockMeta.isMember("header") && refeRequired) {
            /* Legacy SAM-text data blocks still decode their whole line; keep the
               strict reference requirement for those unless new-style partial BAM
               columns are in use. */
            needsRef = true;
        }
        if (needsRef && !ensureReferenceLoaded()) {
            LOG_ERROR("External reference is required to decode block %ld",
                      (long)inBlockPtr->getBlockId());
            return nullptr;
        }
        if (blockMeta.isMember("bam")) {
            auto* bam = MemoryUtil::safeNewClass<BamDecompressActuator>(
                inBlockPtr, outBlockPtr, this, pRefGene);
            if (bam == nullptr) {
                return nullptr;
            }
            if (bam->initial() != 0) {
                LOG_ERROR("actuator initial failed");
                MemoryUtil::safeDeleteClass(bam);
                return nullptr;
            }
            bam->getCodecActuator()->setMeta(std::move(blockMeta));
            return bam;
        }
        auto* sam = MemoryUtil::safeNewClass<SamDecompressActuator>(
            inBlockPtr, outBlockPtr, this, pRefGene);
        if (sam == nullptr) {
            return nullptr;
        }
        if (sam->initial() != 0) {
            LOG_ERROR("actuator initial failed");
            MemoryUtil::safeDeleteClass(sam);
            return nullptr;
        }
        sam->getCodecActuator()->setMeta(std::move(blockMeta));
        return sam;
    } else if (type == BINARY) {
        /* BAM raw-record blocks use the BAM-specific binary codec when their
           meta carries the record transform.  Legacy BINARY blocks have no
           marker and keep the original generic BinaryDecompressActuator path. */
        Json::Value blockMeta;
        if (BamRawBinaryCodecActuator::blockHasBamXform(inBlockPtr, &blockMeta)) {
            auto* bamRaw = MemoryUtil::safeNewClass<BamRawBinaryDecompressActuator>(
                inBlockPtr, outBlockPtr, this);
            if (bamRaw == nullptr) {
                return nullptr;
            }
            if (bamRaw->initial() != 0) {
                LOG_ERROR("actuator initial failed");
                MemoryUtil::safeDeleteClass(bamRaw);
                return nullptr;
            }
            bamRaw->getCodecActuator()->setMeta(std::move(blockMeta));
            return bamRaw;
        }
        pActuator = MemoryUtil::safeNewClass<BinaryDecompressActuator>(inBlockPtr, outBlockPtr, this);
    }

    if (pActuator == nullptr) {
        /* Don't release blocks here; cleanup is handled uniformly by startWorkTask. */
        LOG_ERROR("Not support block type: %d, blockId=%ld", (int)type, inBlockPtr->getBlockId());
        return nullptr;
    }

    if (pActuator->initial() != 0) {
        LOG_ERROR("actuator initial failed");
        MemoryUtil::safeDeleteClass(pActuator);
        return nullptr;
    }

    return pActuator;
}
