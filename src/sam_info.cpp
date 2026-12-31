/*
 * sam_info.cpp - Implementation of sam_info
 * Copyright (C) 2025 PBGZip
 * 
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include "sam_info.h"
#include <algorithm>   /* std::sort */
#include <unordered_map>
#include "log/logger.h"

void SamInfo::addChrNameIndex(const std::string& chrName) {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    chrNameIndex[chrName] = chrNameIndex.size();
}

uint16_t SamInfo::getChrNameIndex(const std::string& chrName) const {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    auto it = chrNameIndex.find(chrName);
    if (it != chrNameIndex.end()) {
        return it->second;
    }
    // Return a value indicating not found, using 65535 (maximum value of uint16_t)
    return 65535;
}

bool SamInfo::hasChrName(const std::string& chrName) const {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    return chrNameIndex.find(chrName) != chrNameIndex.end();
}

void SamInfo::addChromosomeInfo(const std::string& name, uint32_t length) {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    
    // Check if chromosome with this name already exists
    auto it = chrNameIndex.find(name);
    if (it != chrNameIndex.end()) {
        // Chromosome already exists, update its info if needed
        for (auto& chrInfo : chromosomeInfoList) {
            if (chrInfo.name == name && chrInfo.length != length) {
                chrInfo.length = length; // Update length if different
                // Recalculate position offsets for all chromosomes
                calculateChromosomePositions();
                return;
            }
        }
    } else {
        // New chromosome, get next available ID and add it
        LOG_INFO("Parsed chromosome info: Name=%s, Length=%u", name.c_str(), length);
        uint16_t newId = chrIdCounter++;
        ChromosomeInfo chrInfo;
        chrInfo.id = newId;
        chrInfo.name = name;
        chrInfo.length = length;
        chromosomeInfoList.push_back(chrInfo);
        
        // Also add to name-to-id map for quick lookup
        chrNameIndex[name] = newId;
        // Calculate position offsets for all chromosomes
        calculateChromosomePositions();
    }

    return;
}

const ChromosomeInfo& SamInfo::getChromosomeInfo(uint16_t id) const {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    static ChromosomeInfo emptyInfo; // Default object returning empty information
    if (id < chromosomeInfoList.size()) {
        return chromosomeInfoList[id];
    }
    return emptyInfo;
}

const std::vector<ChromosomeInfo>& SamInfo::getAllChromosomeInfo() const {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    return chromosomeInfoList;
}

void SamInfo::clearChromosomeInfo() {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    chromosomeInfoList.clear();
    chrNameIndex.clear();
}

uint16_t SamInfo::getNextChrId() {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    return chrIdCounter++;
}

void SamInfo::resetChrIdCounter() {
    std::lock_guard<std::mutex> lock(chrNameMutex);
    chrIdCounter = 0;
}

void SamInfo::calculateChromosomePositions() {
    // Sort chromosome information list by ID in ascending order
    std::sort(chromosomeInfoList.begin(), chromosomeInfoList.end(), 
              [](const ChromosomeInfo& a, const ChromosomeInfo& b) {
                  return a.id < b.id;
              });
    
    // Calculate position offset for each chromosome
    uint64_t accumulatedPosition = 0;
    for (auto& chrInfo : chromosomeInfoList) {
        chrInfo.position = accumulatedPosition;
        accumulatedPosition += chrInfo.length;
    }
    return;
}

int64_t SamInfo::getPositionByIndex(uint32_t index) {
    if (chromosomeInfoList.size() < index) {
        return -1;
    }
    return chromosomeInfoList[index].position;
}


static int32_t parseSqLineFields(const std::string& sqLine, std::string& chrName,
                                 uint32_t& chrLength) {
    // Parse @SQ line, format: @SQ SN:chr_name LN:length [other optional fields]
    chrName.clear();
    chrLength = 0;
    size_t snPos = sqLine.find("SN:");
    if (snPos != std::string::npos) {
        snPos += 3;
        size_t snEnd = sqLine.find("\t", snPos);
        if (snEnd == std::string::npos) {
            snEnd = sqLine.length();
        }
        chrName = sqLine.substr(snPos, snEnd - snPos);
        if (chrName.empty()) {
            LOG_ERROR("Invalid empty SN field in @SQ line: %s", sqLine.c_str());
            return -1;
        }
    } else {
        LOG_ERROR("Cannot find SN field in @SQ line: %s", sqLine.c_str());
        return -1;
    }

    // Parse LN field (chromosome length): positive decimal only, bounded to uint32.
    size_t lnPos = sqLine.find("LN:");
    if (lnPos != std::string::npos) {
        lnPos += 3;
        size_t lnEnd = sqLine.find("\t", lnPos);
        if (lnEnd == std::string::npos) {
            lnEnd = sqLine.length();
        }
        while (lnEnd > lnPos &&
               (sqLine[lnEnd - 1] == '\r' || sqLine[lnEnd - 1] == '\n')) {
            --lnEnd;
        }
        if (lnEnd <= lnPos) {
            LOG_ERROR("Invalid chromosome length in @SQ line: %s", sqLine.c_str());
            return -1;
        }
        uint64_t parsed = 0;
        for (size_t i = lnPos; i < lnEnd; ++i) {
            const uint8_t ch = (uint8_t)sqLine[i];
            if ((uint8_t)(ch - (uint8_t)'0') > 9 || parsed > (UINT32_MAX - (uint64_t)(ch - '0')) / 10) {
                LOG_ERROR("Invalid chromosome length in @SQ line: %s", sqLine.c_str());
                return -1;
            }
            parsed = parsed * 10 + (uint64_t)(ch - '0');
        }
        if (parsed == 0) {
            LOG_ERROR("Invalid chromosome length in @SQ line: %s", sqLine.c_str());
            return -1;
        }
        chrLength = (uint32_t)parsed;
    } else {
        LOG_ERROR("Cannot find LN field in @SQ line: %s", sqLine.c_str());
        return -1;
    }
    return 0;
}

int32_t SamUtil::parseChromosomeInfo(const std::string& sqLine) {
    std::string chrName;
    uint32_t chrLength = 0;
    if (parseSqLineFields(sqLine, chrName, chrLength) != 0) {
        return -1;
    }
    SamInfo::getInstance().addChromosomeInfo(chrName, chrLength);
    return 0;
}

int32_t SamUtil::parseHeaderChromosomes(const uint8_t* buffer, int64_t dataLen,
                                        const std::vector<size_t>& npos,
                                        std::vector<ChromosomeInfo>& out) {
    if (buffer == nullptr || dataLen <= 0 || buffer[0] != '@') {
        return 0;
    }
    std::unordered_map<std::string, size_t> seen;
    seen.reserve(out.size() * 2 + 64);
    for (size_t i = 0; i < out.size(); ++i) {
        seen.emplace(out[i].name, i);
    }
    int32_t headerLines = 0;
    for (size_t i = 0; i < npos.size(); ++i) {
        const size_t lineStart = (i == 0) ? 0 : npos[i - 1] + 1;
        const size_t lineEnd = npos[i];
        if (lineEnd <= lineStart || lineEnd >= (size_t)dataLen) {
            break;
        }
        if (buffer[lineStart] != '@') {
            break;
        }
        ++headerLines;
        if (lineEnd > lineStart + 2 && buffer[lineStart + 1] == 'S' &&
            buffer[lineStart + 2] == 'Q') {
            std::string name;
            uint32_t length = 0;
            if (parseSqLineFields(std::string((const char*)buffer + lineStart,
                                              lineEnd - lineStart),
                                  name, length) == 0) {
                const auto it = seen.find(name);
                if (it != seen.end()) {
                    out[it->second].length = length;
                } else {
                    ChromosomeInfo info;
                    info.name = name;
                    info.length = length;
                    seen.emplace(name, out.size());
                    out.push_back(info);
                }
            }
        }
    }
    uint64_t pos = 0;
    for (size_t i = 0; i < out.size(); ++i) {
        out[i].id = (uint16_t)i;
        out[i].position = pos;
        pos += out[i].length;
    }
    return headerLines;
}

int32_t SamUtil::prefetchHeaderChromosomes(const uint8_t* buffer, int64_t dataLen,
                                           const std::vector<size_t>& npos) {
    if (buffer == nullptr || dataLen <= 0 || buffer[0] != '@') {
        return 0;
    }

    /* Walk the block's leading '@' lines; a data line never starts with '@'. */
    int32_t headerLines = 0;
    for (size_t i = 0; i < npos.size(); ++i) {
        const size_t lineStart = (i == 0) ? 0 : npos[i - 1] + 1;
        const size_t lineEnd = npos[i];
        if (lineEnd <= lineStart || lineEnd >= (size_t)dataLen) {
            break;
        }
        if (buffer[lineStart] != '@') {
            break;
        }
        ++headerLines;
        if (lineEnd > lineStart + 2 && buffer[lineStart + 1] == 'S' &&
            buffer[lineStart + 2] == 'Q') {
            /* Best effort: the actuator's own header pass reports parse failures. */
            parseChromosomeInfo(std::string((const char*)buffer + lineStart, lineEnd - lineStart));
        }
    }
    return headerLines;
}
