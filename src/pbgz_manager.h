/*
 * pbgz_manager.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <vector>
#include <string>
#include <string.h>
#include <atomic>

#include "log/logger.h"
#include "io_block.h"
#include "pbgz_types.h"
#include "utils/timer.h"

class PbgzManager {
public:
    PbgzManager() {
        totalReadLen = 0;
        totalWriteLen = 0;
    }

    PbgzManager& operator=(const PbgzManager& item) = delete;
    PbgzManager(const PbgzManager& item) = delete;

    ~PbgzManager() {

    }

    void exitProc(int errorCode, const char* errorMessage);

    /* Register an output file for cleanup on abnormal exit. */
    void addOutputFile(const std::string& fileName);

    /* Input file of the current run, for diagnostics (set before the reader threads start). */
    void setCurrentInputFile(const std::string& fileName) { currentInputFile = fileName; }
    const std::string& getCurrentInputFile() const { return currentInputFile; }

    static PbgzManager& getInstance();

    std::string getVersion();

    std::vector<char> getVersionAsArray();

    void updateReadDataLen(RoughIOBlock* blockPtr);
    
    void updateWriteDataLen(RoughIOBlock* blockPtr);

    void printHeadInfo(PbgzParameter& para);

    void printFileType(BlockType blockType);

    void printTailInfo(Timer costTime, bool isPrintRatio);

    /* CLI keeps the live progress bar; library/quiet mode disables it. */
    void setProgressEnabled(bool enabled) { progressEnabled.store(enabled); }
    bool isProgressEnabled() const { return progressEnabled.load(); }

    void printBufferContent(uint8_t* buffer, uint32_t bufferLen) {
        char temp[2048 + 1] = {0};
        bufferLen = std::min<uint32_t>(bufferLen, 2048);
        memcpy(temp, (char*)buffer, bufferLen);
        temp[2048] = 0;
        LOG_DEBUG("%s", temp);
    }

    void printBufferContentHex(uint8_t* buffer, uint32_t bufferLen) {
        bufferLen = std::min<uint32_t>(bufferLen, 2048);
        for (uint32_t i = 0; i < bufferLen; ++i) {
            fprintf(stderr, "%02X", buffer[i]);
        }
        fprintf(stderr, "\n");
    }

    void printBufferContentBinary(uint8_t* buffer, uint32_t bufferLen) {
        for (uint32_t j = 0; j < bufferLen; j++) {
            // Output src[i] in binary format
            for (int n = 7; n >= 0; n--) {
                fprintf(stderr, "%d", (buffer[j] >> n) & 1);
            }
            fprintf(stderr, "\t");

            if ((j+1) % 8 == 0) {
                fprintf(stderr, "\n");
            }
        }
        fprintf(stderr, "\n");
    }
private:
    void updateDataInfo();

    std::vector<std::pair<std::string, bool>> outfiles;
    std::string currentInputFile;

    /* Total decompressed input size; updated by multiple threads, so atomic. */
    std::atomic<uint64_t> totalReadLen;

    /* Set false in library/quiet mode to suppress the live progress line. */
    std::atomic<bool> progressEnabled{true};

    /* Total compressed output size; written by writer threads, so atomic. */
    std::atomic<uint64_t> totalWriteLen;

public:
    uint64_t getTotalReadLen() const { return totalReadLen.load(); }
    uint64_t getTotalWriteLen() const { return totalWriteLen.load(); }
};

void pbgzExitProc(int errorCode, const char* errorMessage);

void coderLog(int logLevel, const char* logMessage);

int32_t powerof2Proximal(int32_t i);
