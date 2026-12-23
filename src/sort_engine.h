/*
 * sort_engin.h - Head file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include "pbgz_engine.h"
#include "utils/timer.h"
#include "pbgz_manager.h"


class SamCombineOutputWriter {
public:
    virtual int32_t writerSam(int64_t samSortPos, std::string& samFileLine) = 0;

    virtual void flush() { return; }

    virtual void close() { return; }
};

class SamCombineOutputFileWriter : public SamCombineOutputWriter {
public:
    SamCombineOutputFileWriter(std::string& outputFile) : fileWriter(outputFile) {
        fileWriter.openIO();
    }

    virtual ~SamCombineOutputFileWriter() {
        fileWriter.closeIO();
    }

    virtual int32_t writerSam(int64_t samSortPos, std::string& samFileLine) override;

    virtual void close() override { fileWriter.closeIO(); }

private:
    DefaultFileWriter fileWriter;
};

class SamCombineOutputBlockWriter : public SamCombineOutputWriter {
public:
    SamCombineOutputBlockWriter(BlockingQueueType* freeOutputPool, BlockingQueueType* outputDataPool) 
      : freePool(freeOutputPool), outputPool(outputDataPool) {
        writeBlockId = 0;
    }

    int32_t initial(uint32_t beginBlockId);

    virtual ~SamCombineOutputBlockWriter() {
    }

    virtual void flush() override;

    virtual int32_t writerSam(int64_t, std::string& samFileLine) override;

    virtual void close() override;

private:
    RoughIOBlock* outBlock;
    uint32_t writeBlockId;
    BlockingQueueType* freePool;
    BlockingQueueType* outputPool;
};

class BamCombineOutputWriter {
public:
    virtual int32_t writerHeader(const uint8_t* /*data*/, size_t /*len*/) { return 0; }

    virtual int32_t writerRecord(int64_t sortPos, const uint8_t* record, uint32_t size) = 0;

    virtual void flush() { return; }

    virtual void close() { return; }
};

class BamCombineOutputFileWriter : public BamCombineOutputWriter {
public:
    explicit BamCombineOutputFileWriter(const std::string& outputFile) : fileWriter(outputFile) {
        fileWriter.openIO();
    }

    virtual ~BamCombineOutputFileWriter() {
        fileWriter.closeIO();
    }

    virtual int32_t writerRecord(int64_t sortPos, const uint8_t* record, uint32_t size) override;

    virtual void close() override { fileWriter.closeIO(); }

private:
    DefaultFileWriter fileWriter;
};

class BamCombineOutputBlockWriter : public BamCombineOutputWriter {
public:
    BamCombineOutputBlockWriter(BlockingQueueType* freeOutputPool, BlockingQueueType* outputDataPool)
      : outBlock(nullptr), writeBlockId(0), freePool(freeOutputPool), outputPool(outputDataPool) {
    }

    int32_t initial(uint32_t beginBlockId);

    virtual ~BamCombineOutputBlockWriter() {
    }

    virtual int32_t writerHeader(const uint8_t* data, size_t len) override;

    virtual int32_t writerRecord(int64_t, const uint8_t* record, uint32_t size) override;

    virtual void flush() override;

    virtual void close() override;

private:
    RoughIOBlock* takeRecordBlock();
    RoughIOBlock* outBlock;
    uint32_t writeBlockId;
    BlockingQueueType* freePool;
    BlockingQueueType* outputPool;
};

class SortEngine : public PbgzEngine {
public:
   
    SortEngine(const PbgzParameter& para);

    virtual ~SortEngine();

protected:
    virtual void printHeadInfo() override;

    virtual void printTailInfo(Timer& costTimer) override;

    virtual BlockReader* createBlockReader() override;

    virtual BlockWriter* createBlockWriter() override;

    virtual void releaseBlockReader(BlockReader* &blockReader) override;

    virtual void releaseBlockWriter(BlockWriter* &blockWriter) override;

    virtual Actuator* createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) override;

    virtual int32_t startEnginePostProc() override;

    virtual void updateInputStatics(RoughIOBlock* inBlockPtr) override { 
        PbgzManager::getInstance().updateReadDataLen(inBlockPtr);
    }

    virtual void updateOutputStatics(RoughIOBlock* outBlockPtr) override {
        PbgzManager::getInstance().updateWriteDataLen(outBlockPtr);
    }

    virtual uint32_t getBlockSize() override;

    int32_t combineAllSamFile(uint16_t inputLevel, uint32_t fileNumber, std::vector<std::string>& outputFiles);

    int32_t combineSamFile(std::vector<std::string> fileList, SamCombineOutputWriter* outputWriter);

    int32_t startBamStructuredPostProc();

    int32_t combineAllBamFile(uint16_t inputLevel, uint32_t fileNumber, std::vector<std::string>& outputFiles);

    int32_t combineBamFile(const std::vector<std::string>& fileList, BamCombineOutputWriter* outputWriter);

    bool bamStructuredMode;

};