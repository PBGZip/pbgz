/*
 * sort_engine.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <set>
#include <queue>
#include <cstring>
#include <vector>

#include "sort_engine.h"
#include "pbgz_manager.h"
#include "sam_sort_actuator.h"
#include "bam_sort_actuator.h"
#include "utils/path_util.h"
#include "sam_sort.h"
#include "block_wrapper.h"
#include "config_manager.h"

SortEngine::SortEngine(const PbgzParameter& para)
    : PbgzEngine(para), bamStructuredMode(false)
{
    /* BAM input with BAM output can sort raw structured record blocks directly;
       only a text output (or SAM input) uses the SAM-text pipeline. */
    if (parameter.isDecToBam && !parameter.inputFile.empty() &&
        parameter.inputFile != STDIN) {
        bamStructuredMode = BlockUtil::isBamFile(parameter.inputFile);
    }
}

int32_t SamCombineOutputFileWriter::writerSam(int64_t samSortPos, std::string& samFileLine) {
    fileWriter.seekToEnd();
    std::string writeBuff = std::to_string(samSortPos) + ":";
    fileWriter.writeIO(writeBuff.c_str(), writeBuff.length());
    fileWriter.writeIO(samFileLine.c_str(), samFileLine.length());
    fileWriter.writeIO("\n", 1);
    return 0;
}

int32_t BamCombineOutputFileWriter::writerRecord(int64_t sortPos, const uint8_t* record,
                                                 uint32_t size) {
    uint8_t prefix[12];
    const uint64_t u = (uint64_t)sortPos;
    for (int i = 0; i < 8; ++i) {
        prefix[i] = (uint8_t)((u >> (8 * i)) & 0xff);
    }
    prefix[8] = (uint8_t)(size & 0xff);
    prefix[9] = (uint8_t)((size >> 8) & 0xff);
    prefix[10] = (uint8_t)((size >> 16) & 0xff);
    prefix[11] = (uint8_t)((size >> 24) & 0xff);
    if (fileWriter.writeIO(prefix, sizeof(prefix)) != sizeof(prefix)) {
        return -1;
    }
    if (size > 0 && fileWriter.writeIO(record, size) != size) {
        return -1;
    }
    return 0;
}

int32_t BamCombineOutputBlockWriter::initial(uint32_t beginBlockId) {
    writeBlockId = beginBlockId;
    outBlock = nullptr;
    if (freePool == nullptr || outputPool == nullptr) {
        LOG_ERROR("BamCombineOutputBlockWriter: pool is null");
        return -1;
    }
    return 0;
}

int32_t BamCombineOutputBlockWriter::writerHeader(const uint8_t* data, size_t len) {
    if (freePool == nullptr || outputPool == nullptr) {
        return -1;
    }
    if (outBlock != nullptr) {
        flush();
    }
    RoughIOBlock* block = freePool->get();
    if (block == nullptr) {
        return -1;
    }
    block->reset();
    block->setBlockId(writeBlockId++);
    block->setBlockType(SAM);
    if ((size_t)block->getBufferSize() < len &&
        0 != block->ensureCapacity(len)) {
        return -1;
    }
    if (len > 0) {
        memcpy(block->getBuffer(), data, len);
    }
    block->setDataLen((int64_t)len);
    block->setBamPrebuilt(false);
    outputPool->push(block);
    return 0;
}

RoughIOBlock* BamCombineOutputBlockWriter::takeRecordBlock() {
    if (freePool == nullptr) {
        return nullptr;
    }
    RoughIOBlock* block = freePool->get();
    if (block == nullptr) {
        return nullptr;
    }
    block->reset();
    block->setBlockId(writeBlockId++);
    block->setBlockType(BINARY);
    block->setBamPrebuilt(true);
    return block;
}

int32_t BamCombineOutputBlockWriter::writerRecord(int64_t, const uint8_t* record, uint32_t size) {
    if (record == nullptr && size != 0) {
        return -1;
    }
    if (outBlock == nullptr) {
        outBlock = takeRecordBlock();
        if (outBlock == nullptr) {
            return -1;
        }
    }
    const size_t need = 4u + (size_t)size;
    if ((size_t)outBlock->getDataLen() + need > (size_t)outBlock->getBlockSize() &&
        outBlock->getDataLen() > 0) {
        outputPool->push(outBlock);
        outBlock = takeRecordBlock();
        if (outBlock == nullptr) {
            return -1;
        }
    }
    if ((size_t)outBlock->getBufferSize() < (size_t)outBlock->getDataLen() + need &&
        0 != outBlock->ensureCapacity((size_t)outBlock->getDataLen() + need + 4096)) {
        return -1;
    }
    uint8_t* dst = outBlock->getCurrent();
    dst[0] = (uint8_t)(size & 0xff);
    dst[1] = (uint8_t)((size >> 8) & 0xff);
    dst[2] = (uint8_t)((size >> 16) & 0xff);
    dst[3] = (uint8_t)((size >> 24) & 0xff);
    if (size > 0) {
        memcpy(dst + 4, record, size);
    }
    outBlock->setDataLen(outBlock->getDataLen() + (int64_t)need);
    return 0;
}

void BamCombineOutputBlockWriter::flush() {
    if (outBlock == nullptr) {
        return;
    }
    if (outBlock->getDataLen() > 0) {
        outputPool->push(outBlock);
        outBlock = nullptr;
    }
}

void BamCombineOutputBlockWriter::close() {
    if (outBlock == nullptr) {
        return;
    }
    if (outBlock->getDataLen() > 0) {
        outputPool->push(outBlock);
    } else if (freePool != nullptr) {
        freePool->push(outBlock);
    }
    outBlock = nullptr;
}

int32_t SamCombineOutputBlockWriter::writerSam(int64_t, std::string& samFileLine) {
    if (samFileLine.length() == 0) {
        return 0;
    }
    if (outBlock->getDataLen() + samFileLine.length() + 1 > outBlock->getBlockSize()) {
        outputPool->push(outBlock);
        outBlock = freePool->get();
        outBlock->reset();
        outBlock->setBlockId(writeBlockId++);
        outBlock->setBlockType(SAM);
    }
    memcpy(outBlock->getCurrent(), samFileLine.c_str(), samFileLine.length());
    outBlock->setDataLen(outBlock->getDataLen() + samFileLine.length());
    *outBlock->getCurrent() = '\n';
    outBlock->setDataLen(outBlock->getDataLen() + 1);
    return 0;
}

int32_t SamCombineOutputBlockWriter::initial(uint32_t beginBlockId) {
    writeBlockId = beginBlockId;
    if (freePool == nullptr) {
        LOG_ERROR("freePool is null");
        return -1;
    }
    outBlock = freePool->get();
    outBlock->reset();
    outBlock->setBlockId(writeBlockId++);
    outBlock->setBlockType(SAM);
    return 0;
}

void SamCombineOutputBlockWriter::flush() {
    if (outBlock == nullptr) {
        LOG_ERROR("outBlock is null");
        return;
    }
    if (freePool == nullptr) {
        LOG_ERROR("freePool is null");
        return;
    }
    if (outBlock->getDataLen() > 0) {
        outputPool->push(outBlock);
        outBlock = freePool->get();
        outBlock->reset();
        outBlock->setBlockId(writeBlockId++);
        outBlock->setBlockType(SAM);
    }
    return;
}

void SamCombineOutputBlockWriter::close() {
    if (outBlock == nullptr) {
        LOG_ERROR("outBlock is null");
        return;
    }
    if (freePool == nullptr) {
        LOG_ERROR("freePool is null");
        return;
    }
    outputPool->push(outBlock);
    outBlock = nullptr;
    return;
}

SortEngine::~SortEngine() {

}

uint32_t SortEngine::getBlockSize() {
    if (parameter.compressLevel > 6) {
        return ConfigManager::getInstance().getBlockSizeByCompressLevel(parameter.compressLevel);
    }
    return 128 << 20; /// 128M 
}

void SortEngine::printHeadInfo() {
    PbgzManager::getInstance().printHeadInfo(parameter);
}

void SortEngine::printTailInfo(Timer& costTimer) {
    fprintf(stderr, "\nSort finish, cost %um%us.\n", (costTimer.elapsed() / 1000) / 60, (costTimer.elapsed() / 1000) % 60);
}

BlockReader* SortEngine::createBlockReader() {
    /* Each block must carry its @SQ, so the header is not a standalone block.
       BAM->BAM sorting keeps raw structured record streams; text sorting uses
       the BAM->SAM rendering path instead. */
    BlockReader* blockReader = BlockFactory::createBlockReader(
        ioReader, parameter.compressLevel, false, bamStructuredMode, false,
        bamInflateThreadNum(parameter.threadNum, parameter.mode == PBGZ_MODE_FAST));
    if (blockReader == nullptr) {
        LOG_ERROR("Create block reader failed.");
        return nullptr;
    }
    return blockReader;
}

BlockWriter* SortEngine::createBlockWriter() {
    if (parameter.isDecToBam) {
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
        LOG_ERROR("Create block writer failed.");
        return nullptr;
    }
    return blockWriter;
}

void SortEngine::releaseBlockReader(BlockReader* &blockReader) {
    MemoryUtil::safeDeleteClass(blockReader);
}

void SortEngine::releaseBlockWriter(BlockWriter* &blockWriter) {
    BamWriter* bamWriter = dynamic_cast<BamWriter*>(blockWriter);
    if (bamWriter != nullptr && 0 != bamWriter->finish()) {
        LOG_ERROR("Bam writer finish failed.");
    }
    MemoryUtil::safeDeleteClass(blockWriter);
}

Actuator* SortEngine::createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) {
    Actuator* sortActuator = nullptr;
    if (bamStructuredMode) {
        sortActuator = MemoryUtil::safeNewClass<BAMSortActuator>(inBlockPtr, outBlockPtr, this);
    } else {
        sortActuator = MemoryUtil::safeNewClass<SAMSortActuator>(inBlockPtr, outBlockPtr, this);
    }
    if (sortActuator == nullptr || sortActuator->initial() != 0) {
        LOG_ERROR("SortActuator initial failed.");
        MemoryUtil::safeDeleteClass(sortActuator);
        return nullptr;
    }
    return sortActuator;
}

int32_t SortEngine::startEnginePostProc() {
    if (bamStructuredMode) {
        return startBamStructuredPostProc();
    }
    std::vector<std::string> outputFiles;
    combineAllSamFile(0, blockCount, outputFiles);

    /// Merge the generated sorted files
    /// Write the header first
    uint32_t writeBlockId = blockCount;
    std::string headFileName = getSortedHeadFileName();
    SamCombineOutputBlockWriter blockWriter (freeOutputPool.get(), outputDataPool.get());
    blockWriter.initial(writeBlockId);
    if (PathUtil::fileExists(headFileName)) {
        DefaultFileReader headReader(headFileName);
        headReader.openIO();
        std::string readLine;
        while (size_t readed = headReader.readLine(readLine)) {
            if (readed == 0) {
                break;
            }
            blockWriter.writerSam(-1, readLine);
        }
        blockWriter.flush();
        headReader.closeIO();
        PathUtil::removeFile(headFileName);
    }

    LOG_DEBUG("Block count: %d", blockCount);

    int32_t ret = combineSamFile(outputFiles, &blockWriter);
    if (0 != ret ) {
        LOG_ERROR("Combine sam file failed.");
    }
    blockWriter.close();
    for (std::string& outfile : outputFiles) {
        PathUtil::removeFile(outfile);
    }

    return ret;
}

int32_t SortEngine::combineAllSamFile(uint16_t inputLevel, uint32_t fileNumber, std::vector<std::string>& outputFiles) {
    if (fileNumber <= 128) {
        for (uint32_t fileIdx = 0; fileIdx < fileNumber; ++fileIdx) {
            outputFiles.push_back(getSortedSamFileName(inputLevel, fileIdx));
        }
        return 0;
    }

    std::vector<std::string> inputiles;
    std::vector<std::string> outFiles;
    uint16_t outFileIdx = 0;
    for (uint32_t fileIdx = 0; fileIdx < fileNumber; ++fileIdx) {
        inputiles.push_back(getSortedSamFileName(inputLevel, fileIdx));
        if ((inputiles.size()) % 128 == 0) {
            std::string outputFile = getSortedSamFileName(inputLevel + 1, outFileIdx++);
            SamCombineOutputFileWriter fileWriter(outputFile);
            combineSamFile(inputiles, &fileWriter);
            fileWriter.close();
            outFiles.push_back(outputFile);
            for (std::string fileName : inputiles) {
                std::remove(fileName.c_str());
            }
            inputiles.clear();
        }
    }

    if (!inputiles.empty()) {
        std::string outputFile = getSortedSamFileName(inputLevel + 1, outFileIdx++);
        SamCombineOutputFileWriter fileWriter(outputFile);
        combineSamFile(inputiles, &fileWriter);
        fileWriter.close();
        outFiles.push_back(outputFile);
        for (std::string fileName : inputiles) {
            std::remove(fileName.c_str());
        }
        inputiles.clear();
    }

    if (outFiles.size() < 128) {
        outputFiles.insert(outputFiles.end(), outFiles.begin(), outFiles.end());
    } else {
       return combineAllSamFile(inputLevel + 1, outFiles.size(), outputFiles);
    }
    
    return 0;
}

int32_t SortEngine::combineSamFile(std::vector<std::string> fileList, SamCombineOutputWriter* outputWriter) {
    if (outputWriter == nullptr) {
        return -1;
    }
    if (fileList.empty()) {
        return 0;
    }

    uint32_t combineFileSize = fileList.size();
    std::map<uint32_t, std::unique_ptr<DefaultFileReader>> sortedFileReader;
    for (uint32_t fileIdx =0; fileIdx < combineFileSize; ++fileIdx) {
        sortedFileReader[fileIdx] = std::make_unique<DefaultFileReader>(fileList[fileIdx]);
        sortedFileReader[fileIdx]->openIO();
        LOG_DEBUG("Open file : %s", fileList[fileIdx].c_str());
    }

    SamFileSort<SortedSamItem> samSorter;
    std::map<uint32_t, SortedSamItem> fisrtUnMapSamLines;
    std::map<uint32_t, std::pair<int64_t, SortedSamItem>> samLineCache;
    uint32_t index = 0;
    for (uint32_t fileIdx = 0; fileIdx < combineFileSize; ++fileIdx) {
        SortedSamItem oneItem;
        oneItem.fileIndex = fileIdx;
        std::string readLine;
        int64_t lastSortPos = -1;
        while (true) {
            size_t readedLine = sortedFileReader[fileIdx]->readLine(readLine);
            if (readedLine > 0) {
                int64_t sortPos = oneItem.parseData(readLine);
                if (sortPos >= 0) {
                    // First read
                    if (lastSortPos == -1) {
                        samSorter.push(sortPos, oneItem, (fileIdx << 16) + index++);
                        lastSortPos = sortPos;
                    } else {
                        // Same position, continue to add to sorting
                        if (lastSortPos == sortPos) {
                            samSorter.push(sortPos, oneItem, (fileIdx << 16) + index++);
                        } else {
                            // Different position, enter cache, end the reading of this block
                            samLineCache[fileIdx] = std::make_pair(sortPos, oneItem);
                            break;
                        }
                    }
                } else {
                    fisrtUnMapSamLines[fileIdx] = oneItem;
                    break;
                }
            } else {
                break;
            }
        }
    }

    while(!samSorter.empty()) {
        std::set<uint32_t> fileIdxSet;
        int64_t lastSortPos = -1;
        while (!samSorter.empty()) {
            if (lastSortPos != -1 && lastSortPos != samSorter.topSortPos()) {
                break;
            }
            lastSortPos = samSorter.topSortPos();
            SortedSamItem& fisrtItem = samSorter.top();
            outputWriter->writerSam(lastSortPos, fisrtItem.samLine);
            fileIdxSet.insert(fisrtItem.fileIndex);
            samSorter.pop();
        }

        index = 0;
        for (auto nextFileIdx : fileIdxSet) {
            int64_t lastReadSortPos = -1;
            while (true) {
                SortedSamItem nextItem;
                int64_t nextRefPos = -1;
                if (samLineCache.find(nextFileIdx) != samLineCache.end()) {
                    nextRefPos = samLineCache[nextFileIdx].first;
                    nextItem = samLineCache[nextFileIdx].second;
                    samLineCache.erase(nextFileIdx);
                } else {
                    if (fisrtUnMapSamLines.find(nextFileIdx) != fisrtUnMapSamLines.end()) {
                        break;
                    }
                    std::string nextLine;
                    size_t readedLine = sortedFileReader[nextFileIdx]->readLine(nextLine);
                    if (readedLine == 0) {
                        break;
                    }
                    nextItem.fileIndex = nextFileIdx;
                    nextRefPos = nextItem.parseData(nextLine);
                }
                if (nextRefPos >= 0) {
                    if (lastReadSortPos == -1) {
                        samSorter.push(nextRefPos, nextItem, (nextFileIdx << 16) + index++);
                        lastReadSortPos = nextRefPos;
                    } else {
                        if (lastReadSortPos == nextRefPos) {
                            samSorter.push(nextRefPos, nextItem, (nextFileIdx << 16) + index++);
                        } else {
                            samLineCache[nextFileIdx] = std::make_pair(nextRefPos, nextItem);
                            break;
                        }
                    }
                } else {
                    fisrtUnMapSamLines[nextFileIdx] = nextItem;
                    break;
                }
            }
        }
        fileIdxSet.clear();
    }

    outputWriter->flush();

     /// Write unmatched data to SAM in blockID order
     for (uint32_t fileIdx = 0; fileIdx < combineFileSize; ++fileIdx) {
        if (fisrtUnMapSamLines.find(fileIdx) != fisrtUnMapSamLines.end()) {
            SortedSamItem& unmapItem = fisrtUnMapSamLines[fileIdx];
            outputWriter->writerSam(-1, unmapItem.samLine);
        }

        std::string line;
        while (uint32_t readedLength = sortedFileReader[fileIdx]->readLine(line)) {
            if (readedLength == 0) {
                break;
            }
            SortedSamItem item;
            item.parseData(line);
            outputWriter->writerSam(-1, item.samLine);
        }
        sortedFileReader[fileIdx]->closeIO();
    }
    sortedFileReader.clear();
    outputWriter->flush();

    return 0;
 }
namespace {

struct BamTempEntry {
    int64_t key = 0;
    std::vector<uint8_t> data;
};

bool readBamTempEntry(DefaultFileReader* reader, BamTempEntry& entry)
{
    uint8_t header[12];
    const size_t got = reader->readIO(header, sizeof(header));
    if (got == 0) {
        return false;
    }
    if (got != sizeof(header)) {
        return false;
    }
    uint64_t u = 0;
    for (int i = 0; i < 8; ++i) {
        u |= (uint64_t)header[i] << (8 * i);
    }
    entry.key = (int64_t)u;
    const uint32_t size = (uint32_t)header[8] | ((uint32_t)header[9] << 8) |
                          ((uint32_t)header[10] << 16) | ((uint32_t)header[11] << 24);
    if (size > (1u << 30)) {
        return false;
    }
    entry.data.resize(size);
    if (size > 0) {
        const size_t n = reader->readIO(entry.data.data(), size);
        if (n != size) {
            return false;
        }
    }
    return true;
}

}  // namespace

int32_t SortEngine::startBamStructuredPostProc() {
    std::vector<std::string> outputFiles;
    if (combineAllBamFile(0, blockCount, outputFiles) != 0) {
        LOG_ERROR("Combine sorted BAM temp files failed.");
        return -1;
    }

    uint32_t writeBlockId = blockCount;
    BamCombineOutputBlockWriter blockWriter(freeOutputPool.get(), outputDataPool.get());
    if (blockWriter.initial(writeBlockId) != 0) {
        LOG_ERROR("Initialize BAM combine output writer failed.");
        return -1;
    }

    std::vector<uint8_t> headerData;
    std::string headFileName = getSortedHeadFileName();
    if (PathUtil::fileExists(headFileName)) {
        DefaultFileReader headReader(headFileName);
        if (headReader.openIO() == 0) {
            uint8_t buf[64 * 1024];
            while (true) {
                const size_t n = headReader.readIO(buf, sizeof(buf));
                if (n == 0) {
                    break;
                }
                if (n == (size_t)-1) {
                    break;
                }
                headerData.insert(headerData.end(), buf, buf + n);
            }
            headReader.closeIO();
        }
        PathUtil::removeFile(headFileName);
    }
    if (headerData.empty()) {
        const char* fallback = "@HD\tVN:1.6\n";
        headerData.assign(fallback, fallback + strlen(fallback));
    }
    if (blockWriter.writerHeader(headerData.data(), headerData.size()) != 0) {
        LOG_ERROR("Write BAM header block failed.");
        return -1;
    }

    int32_t ret = combineBamFile(outputFiles, &blockWriter);
    if (ret != 0) {
        LOG_ERROR("Combine BAM records failed.");
    }
    blockWriter.close();
    for (const std::string& outfile : outputFiles) {
        PathUtil::removeFile(outfile);
    }
    return ret;
}

int32_t SortEngine::combineAllBamFile(uint16_t inputLevel, uint32_t fileNumber,
                                      std::vector<std::string>& outputFiles) {
    if (fileNumber <= 128) {
        for (uint32_t fileIdx = 0; fileIdx < fileNumber; ++fileIdx) {
            outputFiles.push_back(getSortedBamFileName(inputLevel, fileIdx));
        }
        return 0;
    }

    std::vector<std::string> inputiles;
    std::vector<std::string> outFiles;
    uint16_t outFileIdx = 0;
    for (uint32_t fileIdx = 0; fileIdx < fileNumber; ++fileIdx) {
        inputiles.push_back(getSortedBamFileName(inputLevel, fileIdx));
        if (inputiles.size() % 128 == 0) {
            std::string outputFile = getSortedBamFileName(inputLevel + 1, outFileIdx++);
            PathUtil::removeFile(outputFile);
            BamCombineOutputFileWriter fileWriter(outputFile);
            if (combineBamFile(inputiles, &fileWriter) != 0) {
                return -1;
            }
            fileWriter.close();
            outFiles.push_back(outputFile);
            for (const std::string& fileName : inputiles) {
                PathUtil::removeFile(fileName);
            }
            inputiles.clear();
        }
    }
    if (!inputiles.empty()) {
        std::string outputFile = getSortedBamFileName(inputLevel + 1, outFileIdx++);
        PathUtil::removeFile(outputFile);
        BamCombineOutputFileWriter fileWriter(outputFile);
        if (combineBamFile(inputiles, &fileWriter) != 0) {
            return -1;
        }
        fileWriter.close();
        outFiles.push_back(outputFile);
        for (const std::string& fileName : inputiles) {
            PathUtil::removeFile(fileName);
        }
        inputiles.clear();
    }
    if (outFiles.size() < 128) {
        outputFiles.insert(outputFiles.end(), outFiles.begin(), outFiles.end());
    } else {
        return combineAllBamFile(inputLevel + 1, (uint32_t)outFiles.size(), outputFiles);
    }
    return 0;
}

int32_t SortEngine::combineBamFile(const std::vector<std::string>& fileList,
                                   BamCombineOutputWriter* outputWriter) {
    if (outputWriter == nullptr) {
        return -1;
    }
    if (fileList.empty()) {
        return 0;
    }

    struct FileState {
        std::unique_ptr<DefaultFileReader> reader;
        BamTempEntry current;
        bool valid = false;
    };
    const size_t fileCount = fileList.size();
    std::vector<FileState> states(fileCount);
    for (size_t i = 0; i < fileCount; ++i) {
        states[i].reader = std::make_unique<DefaultFileReader>(fileList[i]);
        if (states[i].reader->openIO() != 0) {
            return -1;
        }
        states[i].valid = readBamTempEntry(states[i].reader.get(), states[i].current);
    }

    struct HeapItem {
        int64_t key;
        uint32_t fileIdx;
    };
    struct HeapCmp {
        bool operator()(const HeapItem& a, const HeapItem& b) const {
            if (a.key != b.key) {
                return a.key > b.key;
            }
            return a.fileIdx > b.fileIdx;
        }
    };
    std::priority_queue<HeapItem, std::vector<HeapItem>, HeapCmp> heap;
    for (uint32_t i = 0; i < (uint32_t)fileCount; ++i) {
        if (states[i].valid && states[i].current.key >= 0) {
            heap.push({states[i].current.key, i});
        }
    }

    while (!heap.empty()) {
        const HeapItem top = heap.top();
        heap.pop();
        FileState& state = states[top.fileIdx];
        if (outputWriter->writerRecord(state.current.key,
                                       state.current.data.data(),
                                       (uint32_t)state.current.data.size()) != 0) {
            return -1;
        }
        state.valid = readBamTempEntry(state.reader.get(), state.current);
        if (state.valid && state.current.key >= 0) {
            heap.push({state.current.key, top.fileIdx});
        }
    }

    /* Unmapped records follow mapped records, preserving temp-file order. */
    for (uint32_t i = 0; i < (uint32_t)fileCount; ++i) {
        FileState& state = states[i];
        if (state.valid) {
            if (outputWriter->writerRecord(state.current.key,
                                           state.current.data.data(),
                                           (uint32_t)state.current.data.size()) != 0) {
                return -1;
            }
            while (true) {
                state.valid = readBamTempEntry(state.reader.get(), state.current);
                if (!state.valid) {
                    break;
                }
                if (outputWriter->writerRecord(state.current.key,
                                               state.current.data.data(),
                                               (uint32_t)state.current.data.size()) != 0) {
                    return -1;
                }
            }
        }
        state.reader->closeIO();
    }
    outputWriter->flush();
    return 0;
}
