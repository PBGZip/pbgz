/*
 * compress_engine.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include "codec_engine.h"
#include "actuator.h"
#include <mutex>
#include <condition_variable>
#include <vector>
#include <deque>
#include "pbgz_stat.h"
#include "block_wrapper.h"
#include "preprocess_info.h"
#include "sam_info.h"
#include "codec_selector.h"
#include <atomic>
#include <cstdio>

class CompressEngine : public CodecEngine {
public:
    CompressEngine(PbgzParameter& para) : CodecEngine(para) {
        indexBlockQueue = std::make_unique<BlockingQueueType>();
        freeIndexBlockQueue = std::make_unique<BlockingQueueType>();
    }

    virtual ~CompressEngine();

    virtual int32_t init() override;

    PbgzStat* getStats() { return stats.get(); }

    virtual const PreprocessInfo* getPreprocessInfo() override { return &preprocessInfo; }

    virtual PreprocessInfo* getPreprocessInfoMut() override { return &preprocessInfo; }

    void initStatsBasedOnFileType(BlockType fileType);

    virtual void fileDecisionProc(RoughIOBlock* firstBlock) override;

    /* Computes the block MD5 on the reader thread (see PbgzEngine::readOneBlock). */
    virtual void preDispatchBlock(RoughIOBlock* blockPtr) override;

    /* Build the file-level OPTION layout plan on its own thread (see buildSamOptionPlan). */
    void startSamOptionPlan(RoughIOBlock* blockPtr);

    /* Default-mode BAM: launch the SAM render (conversion) thread pool. */
    virtual void engineReaderReady(BlockReader* blockReader) override;

    /* Default-mode BAM: divert raw-record blocks into the render stage. */
    virtual void dispatchInputBlock(RoughIOBlock* blockPtr) override;

    /* Default-mode BAM: flush + join the render stage before the coder end markers. */
    virtual void renderStageDrain() override;

protected:

    /* Render worker: BAM records -> SAM text + block MD5 for one raw block (see bamRenderRawBlockToText). */
    void renderWorker();

    /* True while raw BAM blocks are routed to the render stage (set on the reader thread). */
    bool renderStageEnabled = false;
    uint32_t renderThreadNum = 0;
    std::unique_ptr<BlockingQueueType> renderInputPool;
    std::vector<std::thread> renderThreads;

    /* File-level OPTION layout plan builder; joined before the engine goes away. */
    std::thread optionPlanThread;
    bool optionPlanStarted = false;

    /* Reader thread accumulates QUAL prior samples block by block until the target block
       count or the 45 MB cap is reached. */
    virtual void pretrainBlockProc(RoughIOBlock* blockPtr) override;

    /* Finalize any incomplete pretraining when the read loop ends (EOF/error). */
    virtual void readLoopPostProc() override;

    /* Coder thread startup latch: waits until the prior is published or decided absent. */
    virtual void workStartBarrier() override;

    /* Reader failed before pretraining could publish; release the startup latch. */
    virtual void abortWorkStart() override;

    /* Train on the accumulated QUAL, publish the prior, and notify waiting coder threads. */
    void finalizePretrain(bool atEof = false);

    /* Read through the first data block and run the file-level decision before the
       writer emits base meta, so all file-global decoding metadata is upfront. */
    int32_t prefetchFirstBlockForMeta();
    virtual BlockReader* createBlockReader() override;

    virtual BlockWriter* createBlockWriter() override;

    virtual void releaseBlockReader(BlockReader* &blockReader) override;

    virtual void releaseBlockWriter(BlockWriter* &blockWriter) override;

    virtual int32_t startEnginePreProc() override;

    virtual int32_t startEnginePostProc() override;

    virtual int32_t startReadTask() override;

    virtual void writeOneBlock(BlockWriter* blockWriter, RoughIOBlock* outblockPtr) override;

    virtual  Actuator* createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) override;

    virtual Actuator* actuatorPreProc(Actuator* actuator, RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) override;

    /* After a SEQ '*' SAM block is encoded, keep whichever of the column layout and the
       generic binary coder is smaller (see SamCodecActuator::usedMissingSeq). */
    virtual int32_t actuatorProc(Actuator* actuator, RoughIOBlock* inBlockPtr,
                                 RoughIOBlock* outBlockPtr) override;

    virtual void coderBlockDone(int64_t blockId) override;


    /* Build the QUAL_PRIOR auxiliary block and record its header offset. The writer
       thread performs the actual write via emitSyncAuxBlock. */
    void emitQualPrior();

    virtual void writeFilePostProc(BlockWriter* blockWriter) override;

    /* Incremental `<output>.pbgzi` writer on the writer thread: each block's cached
       index rows are emitted when that block is written, in block order. */
    void flushIndexBlock(uint32_t blockId);
    FILE* indexFile = nullptr;
    std::string indexFileName;
    bool indexFileOpened = false;

    virtual void printTailInfo(Timer& costTimer) override {
        PbgzManager::getInstance().printTailInfo(costTimer, true);
        if (parameter.verbose) {
            double secs = costTimer.elapsedSeconds();
            int64_t readLen = PbgzManager::getInstance().getTotalReadLen();
            int64_t writeLen = PbgzManager::getInstance().getTotalWriteLen();
            if (secs > 0) {
                fprintf(stderr, "Compress speed: %.2f MB/s in (%.2f MB/s out), %.3f s\n",
                        (readLen / (1024.0 * 1024.0)) / secs,
                        (writeLen / (1024.0 * 1024.0)) / secs,
                        secs);
            }
        }
        if (parameter.showStat && stats) {
            stats->printStats();
        }
    }

    virtual void setDataBlockPosition(uint32_t blockId) override;

    virtual int32_t prepareFileMeta() override;

    virtual int32_t startWorkPreProc() override;

    virtual Reference* getReference() override { return pRefGene; }

private:
    bool initReference();

    int64_t packReference(int64_t &maxBlockLen, int64_t &totalEncLen, bool isSanitizeRef = true,
                          bool syncAux = false);

    uint32_t calcPackRefeBlockSize();

    /* Header/prefix packing is the streaming (stdout) path; file output keeps the
       historical tail packing, whose unmatched reference bases are zeroed after all
       data has been encoded. */
    bool isPackRefeInHeader() const {
        return pRefGene != nullptr && !parameter.isUnpackRef && parameter.outputFile == STDOUT;
    }
    bool isPackRefeInTail() const {
        return pRefGene != nullptr && !parameter.isUnpackRef && parameter.outputFile != STDOUT;
    }

private:
    std::map<uint32_t, std::vector<int64_t>> blockRefePos;
    std::map<int64_t, uint32_t> blockRefeIndex;
    std::unique_ptr<BlockingQueueType> indexBlockQueue;
    std::unique_ptr<BlockingQueueType> freeIndexBlockQueue;
    std::unique_ptr<PbgzStat> stats;
    bool statsInitialized = false;
    PreprocessInfo preprocessInfo;

    /* Absolute offset of the QUAL prior block header; -1 means no prior. Written by the
       reader thread before the first block is dispatched, then read by all workers. */
    std::atomic<int64_t> qualPriorOffset{-1};

    /* Package-relative offset of the first tail-packed reference block (writer thread). */
    int64_t tailRefeOffset = -1;

    /* Trained prior snapshot, shared with worker threads; protected because it may
       be published mid-stream when the input size is unknown. */
    AuxPayloadPtr qualPriorBlob;
    mutable std::mutex qualPriorBlobMutex;

    /* Cross-block pretraining state (reader thread only); the 45 MB cap lives in the
       accumulator. */
    CodecSelector::QualPriorAccum qualPriorAccum;
    uint32_t pretrainBlockCount = 0;
    uint32_t pretrainTarget = 0;
    bool pretraining = false;
    std::atomic<bool> priorDeferred{false};
    bool priorFinalReady = false;
    /* Block id of the first data block dispatched in the deferred-prior path:
       it is the deterministic no-prior block; every later block waits for the
       prior to be published so worker scheduling cannot change the archive. */
    int64_t qualPriorDeferredBlockId = -1;

    /* Publication latch: signaled once the prior is published or decided absent; coder
       threads wait in workStartBarrier. */
    std::mutex priorMutex;
    std::condition_variable priorCv;
    bool priorSettled = false;

    /* Prefetched input state used to finalize base meta before the writer starts. */
    BlockReader* prefetchedReader = nullptr;
    std::deque<RoughIOBlock*> prefetchedBlocks;
    /* @SQ entries parsed from the buffered header block(s), for the prefetch-time SEQ
       reference trial only; the global SamInfo table stays untouched until the header
       block is dispatched, preserving the other fields' sample paths. */
    std::vector<ChromosomeInfo> prefetchedHeaderChromosomes;
    BlockType prefetchFileType = TYPE_UNKNOW;
    bool prefetchedEof = false;
    /* Index in prefetchedBlocks of the block that triggered fileDecisionProc.
       Earlier leading blocks (e.g. SAM/BAM header) are processed before the
       decision in the original read loop and must not contribute to pretraining. */
    size_t prefetchedDecisionIndex = 0;

    void signalPriorSettled()
    {
        std::lock_guard<std::mutex> lk(priorMutex);
        priorSettled = true;
        priorCv.notify_all();
    }

public:
    int64_t getQualPriorAddress() const override {
        return qualPriorOffset.load(std::memory_order_acquire);
    }

    void waitForQualPrior() override;

    AuxPayloadPtr getQualPrior(int64_t /*packageIndex*/) override {
        if (getQualPriorAddress() < 0) {
            return AuxPayloadPtr();
        }
        std::lock_guard<std::mutex> lock(qualPriorBlobMutex);
        return qualPriorBlob;
    }
};
