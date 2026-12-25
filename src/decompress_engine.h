/*
 * decompress_engine.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <atomic>
#include <map>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

#include "codec_engine.h"
#include "actuator.h"


/* Claims the QUAL prior: the reader thread decompresses and stores it, worker threads
   read it. Carries its own lock since there is no other synchronization point. */
class QualPriorConsumer : public AuxBlockConsumer {
public:
    bool claim(RoughIOBlock* blockPtr, int64_t packageIndex) override;

    /* Return the prior for the given package index, or empty. A shared_ptr keeps it
       alive for the caller's decompression. */
    AuxPayloadPtr forPackage(int64_t packageIndex) const {
        std::lock_guard<std::mutex> lock(mutex);
        std::map<int64_t, AuxPayloadPtr>::const_iterator it = byPackage.find(packageIndex);
        return (it == byPackage.end()) ? AuxPayloadPtr() : it->second;
    }

private:
    mutable std::mutex mutex;
    std::map<int64_t, AuxPayloadPtr> byPackage;
};

class DecompressEngine : public CodecEngine {
public:
    DecompressEngine(PbgzParameter& para) : CodecEngine(para) {
        readHeadBlockFlag = true;
        registerAuxConsumer(&qualPriorConsumer);
     }

    virtual ~DecompressEngine() { }

    AuxPayloadPtr getQualPrior(int64_t packageIndex) override {
        return qualPriorConsumer.forPackage(packageIndex);
    }

    AuxPayloadPtr getPosPrior() override {
        return posPriorBlob;
    }

    void setReadHeadFlag(bool flag) {
        readHeadBlockFlag = flag;
    }

    /* Region iteration: after reading/decompressing the header block, reposition
       the reader to this absolute block offset. 0 keeps sequential reading. */
    void setSeekOffset(uint64_t offset) {
        seekOffset = offset;
    }

    void setSeekBlockId(uint32_t blockId) {
        seekBlockId = blockId;
    }

protected:
    BlockReader* createBlockReader() override;

    BlockWriter* createBlockWriter() override;

    void releaseBlockReader(BlockReader* &blockReader) override;

    void releaseBlockWriter(BlockWriter* &BlockWriter) override;

    int64_t readBlocks(BlockReader* blockReader) override;

    /* Output conversion stages: SAM->BAM under -b, BAM->SAM for native BAM blocks. */
    virtual int32_t startOutputStage() override;

    virtual void drainOutputStage() override;

    virtual void dispatchOutputBlock(RoughIOBlock* blockPtr) override;

    virtual void printTailInfo(Timer& costTimer) override {
        PbgzManager::getInstance().printTailInfo(costTimer, false);
        if (parameter.verbose) {
            double secs = costTimer.elapsedSeconds();
            int64_t readLen = PbgzManager::getInstance().getTotalReadLen();
            int64_t writeLen = PbgzManager::getInstance().getTotalWriteLen();
            if (secs > 0) {
                fprintf(stderr, "Decompress speed: %.2f MB/s in (%.2f MB/s out), %.3f s\n",
                        (readLen / (1024.0 * 1024.0)) / secs,
                        (writeLen / (1024.0 * 1024.0)) / secs,
                        secs);
            }
        }
    }

    virtual Actuator* createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) override;

private:
    /* SAM->BAM conversion worker: consumes decoded text blocks, emits BAM byte blocks. */
    void bamConvertWorker();

    /* BAM->SAM conversion worker: consumes native BAM record blocks, emits SAM text. */
    void bamToSamWorker();

    /* Start the BAM->SAM stage on first use (only BAM archives need it). */
    int32_t ensureBamToSamStage();

    /* Archive source format, from the file header (or the first block as fallback). */
    bool archiveIsBamArchive();

    bool initRefGene(PbgzBlockReader* blockReader);

    /* Lazily load the external FASTA when a block actually needs it. Header-only
       and required-fields-only commands never hit this path. */
    bool ensureReferenceLoaded();
    bool loadExternalReference();

    /* Decompress block 0 before seeking so SamInfo has the @SQ table. */
    bool readHeaderForSeek(PbgzBlockReader* blockReader);

    bool initRefeIndex();

    int64_t readBlockByPostition(BlockReader* blockReader);

    bool unpackReference(PbgzBlockReader* blockReader, Json::Value& refeMeta);

    void printFastqFileNotMatchInfo(const Json::Value& metaRefe); 

    virtual Reference* getReference() override { return pRefGene; }

private:
    bool readHeadBlockFlag;
    QualPriorConsumer qualPriorConsumer;
    /* -b conversion stage: decoded SAM text -> BAM, off the writer thread. */
    std::unique_ptr<BlockingQueueType> bamConvertPool;
    std::vector<std::thread> bamConvertThreads;
    /* BAM archive -> SAM output conversion stage (created on demand). */
    std::unique_ptr<BlockingQueueType> bamToSamPool;
    std::vector<std::thread> bamToSamThreads;
    std::mutex convertStageMutex;
    std::atomic<bool> bamToSamStageUp{false};
    std::atomic<bool> archiveIsBamFallback{false};
    /* File-level POS delta prior, parsed once from base file meta (hex-encoded
       512-byte weight table); read-only after engine init. */
    AuxPayloadPtr posPriorBlob;
    std::string refPosChrName;
    uint32_t refPosBegin = 0;
    uint32_t refPosEnd = 0;
    bool refPosRegionValid = true;

    /* 0 = sequential; otherwise an absolute block offset from .pbgzi. */
    uint64_t seekOffset = 0;
    uint32_t seekBlockId = 0;
    /* Decompressed SAM header text captured for a seek, used to seed the SAM->BAM
       converter when converting a SAM archive after a region jump. */
    std::vector<uint8_t> seekHeaderText;

    /* Reference metadata retained for lazy external-reference loading. */
    Json::Value refeMeta;
    bool hasRefeMeta = false;
    bool refeRequired = true;
    bool refeLoadFailed = false;
    std::mutex refLoadMutex;
};
