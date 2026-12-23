/*
 * config_manager.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <json/json.h>
#include <unistd.h>
#include <pwd.h>

#include "config_manager.h"


ConfigManager& ConfigManager::getInstance() {
    static ConfigManager instance;
    return instance;
}

LogLevel ConfigManager::getLogLevel() {
    return logLevel;
}

LogAppender ConfigManager::getLogAppender(){
    return logAppender;
}

std::string& ConfigManager::getLogFileName() {
    return logFile;
}

ConfigManager::ConfigManager() {
    logLevel = LogLevel::OFF;
    logAppender = LogAppender::CONSOLE;
}

void ConfigManager::init(PbgzParameter& para) {
    switch (para.logLevel) {
    case 1:
        logLevel = LogLevel::DEBUGGING;
        break;
    case 2:
        logLevel = LogLevel::INFO;
        break;
    case 3:
        logLevel = LogLevel::WARNING;
        break;
    case 4:
        logLevel = LogLevel::ERROR;
        break;
    case 5:
        logLevel = LogLevel::FATAL;
        break;
    case 6:
    default:
        logLevel = LogLevel::OFF;
        break;
    }
    
    if (logFile.empty()) {
        logAppender = LogAppender::CONSOLE;
    } else {
        logAppender = LogAppender::FILE;
        logFile = para.logFile;
    }
}



