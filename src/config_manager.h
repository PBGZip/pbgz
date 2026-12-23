/*
 * config_manager.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <map>

#include "log/logger.h"
#include "pbgz_types.h"


class ConfigManager{

public:
    LogLevel getLogLevel();

    LogAppender getLogAppender();

    void init(PbgzParameter& para);

    static ConfigManager& getInstance();

    std::string& getLogFileName();

    uint32_t getBlockSizeByCompressLevel(uint8_t compressLevel) {
        const uint32_t defaultBlockSize = 32 << 20;
        if (compressLevel < 1 || compressLevel > 9) {
            return defaultBlockSize;
        }
        auto item = compressLevelBlockMap.find(compressLevel);
        if (item == compressLevelBlockMap.end()) {
            return defaultBlockSize;
        }
        return item->second;
    }

private:
    ConfigManager();
    ConfigManager(ConfigManager&) = delete;
    const ConfigManager& operator=(const ConfigManager&) = delete;

private:
    LogLevel logLevel;
    LogAppender logAppender;
    std::string logFile;
    std::map<uint8_t, uint32_t> compressLevelBlockMap = {
        {1, 256 << 10},    // 256K
        {2, 512 << 10},      // 512K
        {3, 1 << 20},      // 1M 
        {4, 2 << 20},     // 2M
        {5, 4 << 20},     // 4M
        {6, 8 << 20},     // 8M
        {7, 16 << 20},    // 16M
        {8, 32 << 20},    // 32M
        {9, 64 << 20},    // 64M
    };
};


