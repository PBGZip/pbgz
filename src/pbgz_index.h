/*
 * pbgz_index.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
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
    /* Maximum reference end position covered by reads in this index chunk.
       -1 means unknown (legacy 5-column index or CIGAR unavailable). */
    int64_t referenceEndPos;

    SamIndexItem() {
        referenceMapPos = -1;
        readNumber = 0;
        blockId = 0;
        fileOffset = 0;
        referenceEndPos = -1;
    }

    bool operator<(const SamIndexItem& other) const {
        return referenceMapPos < other.referenceMapPos;
    }
};

/* One index chunk: up to SAM_INDEX_CHUNK_RECORDS records of one chromosome. */
struct SamIndexChunk {
    uint32_t firstPos = 0;
    uint32_t lastPos = 0;
    uint32_t count = 0;
    int64_t maxRefEnd = -1;  /* -1: unknown */
};

static const uint32_t SAM_INDEX_CHUNK_RECORDS = 1000;

inline void addSamIndexRecord(std::vector<SamIndexChunk>& chunks, uint32_t mapPos,
                              int64_t refEnd)
{
    if (chunks.empty()) {
        SamIndexChunk c;
        c.firstPos = mapPos;
        c.lastPos = mapPos;
        c.count = 1;
        c.maxRefEnd = refEnd;
        chunks.push_back(c);
        return;
    }
    SamIndexChunk& last = chunks.back();
    if (last.count >= SAM_INDEX_CHUNK_RECORDS && mapPos != last.lastPos) {
        SamIndexChunk c;
        c.firstPos = mapPos;
        c.lastPos = mapPos;
        c.count = 1;
        c.maxRefEnd = refEnd;
        chunks.push_back(c);
        return;
    }
    last.lastPos = mapPos;
    last.count++;
    if (refEnd < 0) {
        last.maxRefEnd = -1;
    } else if (last.maxRefEnd >= 0 && refEnd > last.maxRefEnd) {
        last.maxRefEnd = refEnd;
    }
}

/* Serialize one index row; the optional sixth column is emitted only when the
   chunk's maximum reference end is known, preserving the legacy format for
   callers that only add a start position. */
int formatSamIndexRow(char* buffer, size_t size, uint16_t chrIndex,
                      const SamIndexItem& item);

struct BlockIndexRow {
    uint16_t chrIndex = 0;
    SamIndexItem item;
};

class SamIndex {
public:
    SamIndex() {
    }

    static SamIndex& getInstance();

    void addSamIndex(uint16_t chrIndex, int64_t refPos, uint32_t readNumber, uint32_t blockId,
                     int64_t offset = 0, int64_t refEndPos = -1);

    int32_t getSamBlockByRef(uint16_t chrIndex, int64_t beginRefPos, int64_t endRefPos, 
        std::set<std::pair<uint32_t, int64_t>>& outBlockList);

    void dumpToFile(std::string& fileName);

    bool loadFromFile(const std::string& fileName);

    /* Per-chromosome mapped/unmapped counts for samtools idxstats. The sidecar
       is written next to .pbgzi; old 5-column indexes simply have no sidecar. */
    void addStat(uint16_t chrIndex, bool mapped);
    void addNoCoord();
    void dumpStatsToFile(const std::string& fileName) const;
    bool loadStatsFromFile(const std::string& fileName);
    void clearStats();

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

    std::map<uint16_t, std::pair<uint64_t, uint64_t>> stats; // mapped, unmapped
    uint64_t noCoord = 0;
    mutable std::mutex statsMutex;
};