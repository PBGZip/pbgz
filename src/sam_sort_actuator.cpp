/*
 * sam_sort_actuator.cpp - SAM file sorting actuator implementation file
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <vector>
#include <algorithm>   /* std::stable_sort */
#include <cstdio>

#include "sam_sort_actuator.h"
#include "sam_info.h"
#include "io_wrapper.h"

static std::string updateSortHeaderLine(const std::string& line)
{
    if (line.rfind("@HD", 0) != 0) {
        return line;
    }
    std::string out = line;
    const size_t soPos = out.find("\tSO:");
    if (soPos != std::string::npos) {
        size_t valStart = soPos + 4;
        size_t valEnd = out.find('\t', valStart);
        if (valEnd == std::string::npos) {
            out.replace(valStart, std::string::npos, "coordinate");
        } else {
            out.replace(valStart, valEnd - valStart, "coordinate");
        }
    } else {
        out += "\tSO:coordinate";
    }
    return out;
}

SAMSortActuator::~SAMSortActuator() {

}

int32_t SAMSortActuator::initial() {
    if (inBlockPtr == nullptr) {
        return -1;
    }

    std::vector<size_t>& npos = inBlockPtr->getNpos();
    uint32_t lineNum = npos.size();
    uint8_t* buffer = inBlockPtr->getBuffer();

    for (uint32_t idx = 0; idx < lineNum; ++idx) {
        uint32_t begin = (idx == 0 ? 0 : npos[idx - 1]  + 1);
        uint32_t end = (idx < npos.size() ? npos[idx] : strlen((char*)buffer + begin));
        if (begin >= end) {
            return -1;
        }
        std::string line((char*)buffer + begin, end - begin);
        if (buffer[begin] == '@') {
            if (line.length() < 3) {
                return -1;
            }
            headLineNum++;

            if (line.substr(0, 3) == "@SQ") {
                if (SamUtil::parseChromosomeInfo(line) != 0) {
                    LOG_ERROR("Parse chromosome info failed");
                    return -1;
                }
            }
        } else {
            uint32_t lastTabPosInlie = 0;
            uint32_t tabCount = 0;
            uint16_t flag = 0xFFFF;

            int64_t chrStart = -1;
            for (uint32_t i = 0; i < line.length(); ++i) {
                if (line.at(i) == '\t' || line.at(i) == '\n') {
                    if (tabCount == 1) {
                        flag = std::stoul(line.substr(lastTabPosInlie + 1, i - lastTabPosInlie - 1));
                    } else if (tabCount == 2) {   /// Chromonome Name
                        std::string chrName = line.substr(lastTabPosInlie + 1, i - lastTabPosInlie - 1);
                        if (chrName != "*") {
                            uint16_t chrIndex = SamInfo::getInstance().getChrNameIndex(chrName);
                            if (chrIndex != 0xFFFF) {
                                chrStart =  SamInfo::getInstance().getPositionByIndex(chrIndex);
                            }
                        }
                    } else if (tabCount == 3) {  ///
                        SamSortItem samItem;
                        const int64_t mapPos =
                            std::stoull(line.substr(lastTabPosInlie + 1, i - lastTabPosInlie - 1));
                        const int64_t rev = (flag & 0x10u) ? 1 : 0;
                        if (chrStart != -1 && mapPos > 0) {
                            samItem.referencePos = ((chrStart + mapPos) << 1) | rev;
                            samItem.lineId = idx;
                            mappedSamItem.push_back(samItem);
                        } else {
                            samItem.referencePos = ((int64_t)1 << 60) | rev;
                            samItem.lineId = idx;
                            unmappedSamItem.push_back(samItem);
                        }
                    }
                    tabCount++;
                    lastTabPosInlie = i;
                }
            }
        }
    }

    return 0;
}

int32_t SAMSortActuator::process() {
    std::stable_sort(mappedSamItem.begin(), mappedSamItem.end());
    std::stable_sort(unmappedSamItem.begin(), unmappedSamItem.end());

    std::vector<size_t>& npos =  inBlockPtr->getNpos();
    // Write the header separately to the file first
    if (headLineNum > 0) {
        std::string headName = getSortedHeadFileName();
        if (inBlockPtr->getBlockId() == 0) {
            std::remove(headName.c_str());
        }
        DefaultFileWriter headFileWrite(headName);
        headFileWrite.openIO();
        headFileWrite.seekToEnd();
        for (uint32_t lineId = 0; lineId < headLineNum; ++lineId) {
            uint32_t begin = (lineId == 0) ? 0 : npos[lineId - 1] + 1;
            uint32_t lineLength = npos[lineId] - begin + 1;
            std::string raw((const char*)inBlockPtr->getBuffer() + begin, lineLength);
            if (!raw.empty() && raw.back() == '\n') {
                raw.pop_back();
            }
            std::string updated = updateSortHeaderLine(raw);
            updated.push_back('\n');
            headFileWrite.writeIO(updated.data(), updated.size());
        }
        headFileWrite.closeIO();
    }

    /// Write the sorted data to a temporary file
    std::string sortSamName = getSortedSamFileName(0, inBlockPtr->getBlockId());
    std::remove(sortSamName.c_str());
    DefaultFileWriter fileWrite(sortSamName);
    fileWrite.openIO();
    fileWrite.seekToEnd();
    for (auto item = mappedSamItem.begin(); item < mappedSamItem.end(); ++item) {
        uint32_t lineId = item->lineId;
        uint32_t begin = (lineId == 0) ? 0 : npos[lineId - 1] + 1;
        uint32_t lineLength = npos[lineId] - begin + 1;
        std::string writeBuff = std::to_string(item->referencePos) + ":";
        fileWrite.writeIO(writeBuff.c_str(), writeBuff.length());
        fileWrite.writeIO(inBlockPtr->getBuffer() + begin,  lineLength);
    }

    /// Write the unmatched part to the file
    for (auto item = unmappedSamItem.begin(); item < unmappedSamItem.end(); ++item) {
        uint32_t lineId = item->lineId;
        uint32_t begin = (lineId == 0) ? 0 : npos[lineId - 1] + 1;
        uint32_t lineLength = npos[lineId] - begin + 1;
        std::string writeBuff = std::to_string(item->referencePos) + ":";
        fileWrite.writeIO(writeBuff.c_str(), writeBuff.length());
        fileWrite.writeIO(inBlockPtr->getBuffer() + begin,  lineLength);
    }

    fileWrite.closeIO();
    return 0;
}

std::string getSortedHeadFileName() {
    return "sorted_head.sam";
}

std::string getSortedSamFileName(uint16_t level, uint32_t blockId) {
    std::string fileName = "sorted_sam_";
    fileName += std::to_string(level) +"_" + std::to_string(blockId) + ".sam";
    return fileName;
}