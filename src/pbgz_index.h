/*
 * pbgz_index.h - Header file for pbgz project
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

#pragma once

#include <stdint.h>
#include <map>
#include <mutex>
#include <vector>
#include <string>
#include <set>


class BlockPosition {
public:
    void setBlockPosition(uint32_t blockId, int64_t position);

    static BlockPosition& getInstance();

    std::map<uint32_t, int64_t> getBlockPosition() {
        std::lock_guard<std::mutex> lock(mutex_);
        return blockPositions;
    }

    int64_t getBlockPosition(uint32_t blockId) {
        std::lock_guard<std::mutex> lock(mutex_);
        auto it = blockPositions.find(blockId);
        if (it == blockPositions.end()) {
            return -1;
        }
        return it->second;
    }

    void clear() {
        std::lock_guard<std::mutex> lock(mutex_);
        blockPositions.clear();
    }

private:
    mutable std::mutex mutex_;
    std::map<uint32_t, int64_t> blockPositions;
};

struct SamIndexItem{
    int64_t referenceMapPos;
    uint32_t readNumber;
    uint32_t blockId;
    int64_t fileOffset;

    SamIndexItem() {
        referenceMapPos = -1;
        readNumber = 0;
        blockId = 0;
        fileOffset = 0;
    }

    bool operator<(const SamIndexItem& other) const {
        return referenceMapPos < other.referenceMapPos;
    }
};

struct BlockIndexRow {
    uint16_t chrIndex = 0;
    SamIndexItem item;
};

class SamIndex {
public:
    SamIndex() {
    }

    static SamIndex& getInstance();

    void addSamIndex(uint16_t chrIndex, int64_t refPos, uint32_t readNumber, uint32_t blockId, int64_t offset = 0); 

    int32_t getSamBlockByRef(uint16_t chrIndex, int64_t beginRefPos, int64_t endRefPos, 
        std::set<std::pair<uint32_t, int64_t>>& outBlockList);

    void dumpToFile(std::string& fileName);

    void loadFromFile(std::string& fileName);

    const std::map<uint16_t, std::vector<SamIndexItem>>& getSamIndexList() const {
        return samIndexList;
    }

    void clear() {
        std::lock_guard<std::mutex> lock(mutex_);
        samIndexList.clear();
        blockIndex.clear();
        buildMode = false;
    }

    /* Ordered build mode for the index command and `compress -i`: workers append
       entries per block; the writer thread takes and emits one block at a time
       in block order, so only in-flight blocks are cached. */
    void beginBuild();
    std::vector<BlockIndexRow> takeBlockIndex(uint32_t blockId);
    bool isBuildMode() const { return buildMode; }

    void updateFileOffsetsFromBlockPosition();

private:
    mutable std::mutex mutex_;
    std::map<uint16_t, std::vector<SamIndexItem>> samIndexList;
    bool buildMode = false;
    std::map<uint32_t, std::vector<BlockIndexRow>> blockIndex;
};