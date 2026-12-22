/*
 * pbgz_index.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */


#include "pbgz_index.h"
#include <algorithm>   /* std::upper_bound / std::sort */
#include <cstdio>
#include <sstream>     /* std::istringstream */
#include <tuple>
#include "io_wrapper.h"
#include "log/logger.h"


void BlockPosition::setBlockPosition(uint32_t blockId, int64_t position) {
    std::lock_guard<std::mutex> lock(mutex_);
    blockPositions[blockId] = position;
}

BlockPosition& BlockPosition::getInstance() {
    static BlockPosition instance;
    return instance;
}


SamIndex& SamIndex::getInstance() {
    static SamIndex instance;
    return instance;
}

void SamIndex::beginBuild() {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        samIndexList.clear();
        blockIndex.clear();
        buildMode = true;
    }
    BlockPosition::getInstance().clear();
}

int formatSamIndexRow(char* buffer, size_t size, uint16_t chrIndex,
                      const SamIndexItem& item)
{
    if (item.referenceEndPos >= 0) {
        return snprintf(buffer, size, "%hu\t%ld\t%u\t%u\t%ld\t%ld\n",
                        chrIndex, (long)item.referenceMapPos, item.readNumber,
                        item.blockId, (long)item.fileOffset,
                        (long)item.referenceEndPos);
    }
    return snprintf(buffer, size, "%hu\t%ld\t%u\t%u\t%ld\n",
                    chrIndex, (long)item.referenceMapPos, item.readNumber,
                    item.blockId, (long)item.fileOffset);
}

void SamIndex::addSamIndex(uint16_t chrIndex, int64_t refPos, uint32_t readNumber, uint32_t blockId, int64_t offset, int64_t refEndPos) {
    SamIndexItem item;
    item.referenceMapPos = refPos;
    item.readNumber = readNumber;
    item.blockId = blockId;
    item.fileOffset = offset;
    item.referenceEndPos = refEndPos;
    std::lock_guard<std::mutex> lock(mutex_);
    if (buildMode) {
        BlockIndexRow row;
        row.chrIndex = chrIndex;
        row.item = item;
        blockIndex[blockId].push_back(row);
    } else {
        samIndexList[chrIndex].push_back(item);
    }
}

std::vector<BlockIndexRow> SamIndex::takeBlockIndex(uint32_t blockId) {
    std::vector<BlockIndexRow> rows;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        auto it = blockIndex.find(blockId);
        if (it == blockIndex.end()) {
            return rows;
        }
        rows = std::move(it->second);
        blockIndex.erase(it);
    }
    const int64_t position = BlockPosition::getInstance().getBlockPosition(blockId);
    for (auto& row : rows) {
        if (position != -1) {
            row.item.fileOffset = position;
        }
    }
    std::sort(rows.begin(), rows.end(),
              [](const BlockIndexRow& a, const BlockIndexRow& b) {
                  if (a.chrIndex != b.chrIndex) {
                      return a.chrIndex < b.chrIndex;
                  }
                  return a.item.referenceMapPos < b.item.referenceMapPos;
              });
    return rows;
}

int32_t SamIndex::getSamBlockByRef(uint16_t chrIndex, int64_t beginRefPos, int64_t endRefPos,
                                   std::set<std::pair<uint32_t, int64_t>>& outBlockList) {
    outBlockList.clear();
    if (samIndexList.find(chrIndex) == samIndexList.end()) {
        return 0;
    }

    auto& items = samIndexList[chrIndex];
    if (beginRefPos == 0 && endRefPos == 0) {
        for (auto it = items.begin(); it != items.end(); ++it) {
            outBlockList.insert(std::make_pair(it->blockId, it->fileOffset));
        }
    } else {
        /* Items are ordered by start position. A read starting before beginRefPos
           can still overlap the query, so include every item whose reference span
           reaches beginRefPos (legacy items without a max end are conservative). */
        for (const auto& item : items) {
            if (item.referenceMapPos > endRefPos) {
                break;
            }
            if (item.referenceEndPos < 0 || item.referenceEndPos >= beginRefPos) {
                LOG_DEBUG("BlockId = %d, offset = %ld", item.blockId, (long)item.fileOffset);
                outBlockList.insert(std::make_pair(item.blockId, item.fileOffset));
            }
        }
    }

    return outBlockList.size();
}

void SamIndex::dumpToFile(std::string& fileName) {
    DefaultFileWriter fileWriter(fileName);
    fileWriter.openIO();

    if (buildMode) {
        /* Streaming build mode: emit cached blocks in block order without
           materialising the whole index in another vector. */
        while (true) {
            uint32_t blockId = 0;
            {
                std::lock_guard<std::mutex> lock(mutex_);
                if (blockIndex.empty()) {
                    break;
                }
                blockId = blockIndex.begin()->first;
            }
            const std::vector<BlockIndexRow> rows = takeBlockIndex(blockId);
            char buffer[256];
            for (const auto& row : rows) {
                const int len = formatSamIndexRow(buffer, sizeof(buffer), row.chrIndex, row.item);
                if (len > 0) {
                    fileWriter.writeIO(buffer, len);
                }
            }
        }
        fileWriter.closeIO();
        return;
    }

    /* Emit in the same order as the `pbgz index` command path:
       blockId, then chromosome, then reference position. */
    std::vector<std::tuple<uint32_t, uint16_t, SamIndexItem>> rows;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        for (const auto& samIndex : samIndexList) {
            const uint16_t chrIndex = samIndex.first;
            for (const auto& samItem : samIndex.second) {
                rows.emplace_back(samItem.blockId, chrIndex, samItem);
            }
        }
    }
    std::sort(rows.begin(), rows.end(),
              [](const auto& a, const auto& b) {
                  if (std::get<0>(a) != std::get<0>(b)) {
                      return std::get<0>(a) < std::get<0>(b);
                  }
                  if (std::get<1>(a) != std::get<1>(b)) {
                      return std::get<1>(a) < std::get<1>(b);
                  }
                  return std::get<2>(a).referenceMapPos < std::get<2>(b).referenceMapPos;
              });

    char buffer[256];
    for (const auto& row : rows) {
        const uint16_t chrIndex = std::get<1>(row);
        const SamIndexItem& samItem = std::get<2>(row);
        const int len = formatSamIndexRow(buffer, sizeof(buffer), chrIndex, samItem);
        if (len > 0) {
            fileWriter.writeIO(buffer, len);
        }
    }
    fileWriter.closeIO();
}

bool SamIndex::loadFromFile(const std::string& fileName) {
    LOG_DEBUG("Load index file : %s", fileName.c_str());
    DefaultFileReader fileReader(fileName);
    fileReader.openIO();

    {
        std::lock_guard<std::mutex> lock(mutex_);
        samIndexList.clear();
        blockIndex.clear();
        buildMode = false;
    }

    bool ok = true;
    try {
        while(!fileReader.isEOF()) {
            std::string line;
            uint32_t readLen = fileReader.readLine(line);
            if (readLen == 0 || line.empty()) {
                continue;
            }

            std::istringstream iss(line);
            std::string token;
            std::vector<std::string> tokens;
            while (std::getline(iss, token, '\t')) {
                tokens.push_back(token);
            }

            if (tokens.size() == 5 || tokens.size() == 6) {
                uint16_t chrIndex = static_cast<uint16_t>(std::stoul(tokens[0]));
                int64_t referenceMapPos = std::stoll(tokens[1]);
                uint32_t readNumber = static_cast<uint32_t>(std::stoul(tokens[2]));
                uint32_t blockId = static_cast<uint32_t>(std::stoul(tokens[3]));
                /* A pbgz container can be larger than 4 GiB, so the block offset must stay 64-bit. */
                int64_t fileOffset = std::stoll(tokens[4]);
                int64_t refEndPos = (tokens.size() == 6) ? std::stoll(tokens[5]) : -1;
                addSamIndex(chrIndex, referenceMapPos, readNumber, blockId, fileOffset, refEndPos);
            } else if (!tokens.empty()) {
                LOG_WARNING("Malformed pbgzi row ignored: %s", line.c_str());
            }
        }
    } catch (const std::exception& e) {
        LOG_ERROR("Invalid pbgzi file %s: %s", fileName.c_str(), e.what());
        ok = false;
    }
    fileReader.closeIO();
    if (!ok) {
        std::lock_guard<std::mutex> lock(mutex_);
        samIndexList.clear();
        blockIndex.clear();
    }
    return ok;
}

void SamIndex::updateFileOffsetsFromBlockPosition() {
    BlockPosition& blockPosition = BlockPosition::getInstance();
    for (auto& samIndexPair : samIndexList) {
        for (auto& samIndexItem : samIndexPair.second) {
            int64_t position = blockPosition.getBlockPosition(samIndexItem.blockId);
            if (position != -1) {
                samIndexItem.fileOffset = position;
            }
        }
    }
    return;
}

