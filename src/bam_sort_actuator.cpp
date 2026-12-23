/*
 * bam_sort_actuator.cpp - BAM structured-record sorting actuator implementation
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <vector>

#include "bam_sort_actuator.h"
#include "bam_columns.h"
#include "io_block.h"
#include "io_wrapper.h"
#include "sam_info.h"
#include "sam_sort_actuator.h"

namespace {

inline uint16_t readU16Le(const uint8_t* p)
{
    return (uint16_t)((uint16_t)p[0] | ((uint16_t)p[1] << 8));
}

inline int32_t readI32Le(const uint8_t* p)
{
    const uint32_t v = (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
                       ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
    return (int32_t)v;
}

void appendU32Le(std::vector<uint8_t>& out, uint32_t v)
{
    out.push_back((uint8_t)(v & 0xff));
    out.push_back((uint8_t)((v >> 8) & 0xff));
    out.push_back((uint8_t)((v >> 16) & 0xff));
    out.push_back((uint8_t)((v >> 24) & 0xff));
}

void appendI64Le(std::vector<uint8_t>& out, int64_t v)
{
    uint64_t u = (uint64_t)v;
    for (int i = 0; i < 8; ++i) {
        out.push_back((uint8_t)((u >> (8 * i)) & 0xff));
    }
}


std::string updateSortHeader(const uint8_t* data, size_t len)
{
    std::string out;
    size_t start = 0;
    while (start < len) {
        size_t end = start;
        while (end < len && data[end] != '\n') {
            ++end;
        }
        std::string line((const char*)data + start, end - start);
        if (line.rfind("@HD", 0) == 0) {
            const size_t soPos = line.find("\tSO:");
            if (soPos != std::string::npos) {
                size_t valStart = soPos + 4;
                size_t valEnd = line.find('\t', valStart);
                if (valEnd == std::string::npos) {
                    line.replace(valStart, std::string::npos, "coordinate");
                } else {
                    line.replace(valStart, valEnd - valStart, "coordinate");
                }
            } else {
                line += "\tSO:coordinate";
            }
        }
        out += line;
        if (end < len) {
            out += '\n';
            start = end + 1;
        } else {
            break;
        }
    }
    return out;
}

}  // namespace

std::string getSortedBamFileName(uint16_t level, uint32_t blockId)
{
    return "sorted_bam_" + std::to_string(level) + "_" +
           std::to_string(blockId) + ".bamtmp";
}

BAMSortActuator::~BAMSortActuator()
{
}

int32_t BAMSortActuator::initial()
{
    if (inBlockPtr == nullptr) {
        return -1;
    }
    const std::shared_ptr<BamColumns> cols = inBlockPtr->getBamColumns();
    if (cols == nullptr) {
        LOG_ERROR("BAMSortActuator: structured BAM columns missing.");
        return -1;
    }
    const uint8_t* buffer = inBlockPtr->getBuffer();
    const int64_t dataLen = inBlockPtr->getDataLen();
    if (buffer == nullptr || dataLen < 0) {
        return -1;
    }
    headerBytes = cols->recordStreamOffset;
    if ((int64_t)headerBytes > dataLen) {
        LOG_ERROR("BAMSortActuator: invalid header offset %u > block length %lld.",
                  headerBytes, (long long)dataLen);
        return -1;
    }

    if (headerBytes > 0) {
        /* Keep the SAM header text for the BAM writer, and parse @SQ into the shared
           chromosome table so refID -> genomic offset matches the SAM sort path. */
        std::string headName = getSortedHeadFileName();
        if (inBlockPtr->getBlockId() == 0) {
            std::remove(headName.c_str());
        }
        std::string headerOut = updateSortHeader(buffer, headerBytes);
        DefaultFileWriter headFileWrite(headName);
        headFileWrite.openIO();
        headFileWrite.seekToEnd();
        headFileWrite.writeIO(headerOut.data(), headerOut.size());
        headFileWrite.closeIO();

        size_t lineStart = 0;
        for (size_t i = 0; i <= (size_t)headerBytes; ++i) {
            if (i < (size_t)headerBytes && buffer[i] != '\n') {
                continue;
            }
            size_t lineEnd = i;
            if (lineEnd > lineStart && buffer[lineEnd - 1] == '\r') {
                --lineEnd;
            }
            if (lineEnd > lineStart + 3 &&
                buffer[lineStart] == '@' && buffer[lineStart + 1] == 'S' &&
                buffer[lineStart + 2] == 'Q') {
                if (SamUtil::parseChromosomeInfo(
                        std::string((const char*)buffer + lineStart, lineEnd - lineStart)) != 0) {
                    LOG_ERROR("BAMSortActuator: parse @SQ failed.");
                    return -1;
                }
            }
            lineStart = i + 1;
            if (i == (size_t)headerBytes) {
                break;
            }
        }
    }

    /* Structured BAM blocks carry raw [u32 size][record] payloads after the optional
       header text.  Sort the raw record bytes directly; no SAM text conversion.
       Match samtools coordinate sort: placed records by (tid order, pos, strand),
       then unplaced records (forward before reverse), preserving input order on ties. */
    sortItems.clear();
    const int64_t kUnplacedBase = (int64_t)1 << 60;
    size_t pos = headerBytes;
    const size_t totalLen = (size_t)dataLen;
    while (pos + 4 <= totalLen) {
        uint32_t recordSize = 0;
        recordSize = (uint32_t)buffer[pos] | ((uint32_t)buffer[pos + 1] << 8) |
                     ((uint32_t)buffer[pos + 2] << 16) |
                     ((uint32_t)buffer[pos + 3] << 24);
        if (recordSize < 32 || pos + 4 + (size_t)recordSize > totalLen) {
            LOG_ERROR("BAMSortActuator: invalid raw BAM record at offset %zu (size %u, block %lld).",
                      pos, recordSize, (long long)dataLen);
            return -1;
        }
        const uint8_t* rec = buffer + pos + 4;
        const int32_t refId = readI32Le(rec);
        const int32_t bamPos = readI32Le(rec + 4);
        const uint16_t flag = readU16Le(rec + 14);
        BamSortItem item;
        item.offset = (uint32_t)(pos + 4);
        item.size = recordSize;
        const int64_t rev = (flag & 0x10u) ? 1 : 0;
        int64_t chrStart = -1;
        if (refId >= 0 && bamPos >= 0) {
            chrStart = SamInfo::getInstance().getPositionByIndex((uint32_t)refId);
        }
        if (chrStart >= 0) {
            const int64_t samPos = (int64_t)bamPos + 1;
            item.referencePos = ((chrStart + samPos) << 1) | rev;
        } else {
            item.referencePos = kUnplacedBase | rev;
        }
        sortItems.push_back(item);
        pos += 4 + (size_t)recordSize;
    }
    if (pos != totalLen) {
        LOG_ERROR("BAMSortActuator: trailing %zu bytes after BAM record stream.",
                  totalLen - pos);
        return -1;
    }
    return 0;
}

int32_t BAMSortActuator::process()
{
    if (inBlockPtr == nullptr) {
        return -1;
    }
    std::stable_sort(sortItems.begin(), sortItems.end());
    const uint8_t* buffer = inBlockPtr->getBuffer();
    std::string sortName = getSortedBamFileName(0, inBlockPtr->getBlockId());
    std::remove(sortName.c_str());
    DefaultFileWriter fileWrite(sortName);
    fileWrite.openIO();
    fileWrite.seekToEnd();

    auto writeItem = [&](int64_t key, const BamSortItem& item) -> int32_t {
        std::vector<uint8_t> prefix;
        prefix.reserve(12);
        appendI64Le(prefix, key);
        appendU32Le(prefix, item.size);
        if (fileWrite.writeIO(prefix.data(), prefix.size()) != prefix.size()) {
            return -1;
        }
        if (fileWrite.writeIO(buffer + item.offset, item.size) != item.size) {
            return -1;
        }
        return 0;
    };

    for (const BamSortItem& item : sortItems) {
        if (writeItem(item.referencePos, item) != 0) {
            fileWrite.closeIO();
            return -1;
        }
    }
    fileWrite.closeIO();
    return 0;
}
