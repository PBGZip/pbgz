/*
 * logger.cpp - CPP file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <cstdarg>
#include <cstring>
#include <iostream>
#include <stdio.h>
#include <time.h>

#include "logger.h"
#include "config_manager.h"


Logger& Logger::getInstance() {
    static Logger logInstance;
    return logInstance;
}

Logger::Logger() {
    logFileName = ConfigManager::getInstance().getLogFileName();
}

std::string Logger::getLogLevelString(LogLevel logLevel) {
    switch (logLevel) {
        case LogLevel::TRACE: return "TRACE";
        case LogLevel::DEBUGGING: return "DEBUG";
        case LogLevel::INFO: return "INFO";
        case LogLevel::WARNING: return "WARNING";
        case LogLevel::ERROR: return "ERROR";
        case LogLevel::FATAL: return "FATAL";
        case LogLevel::OFF: return "OFF";
        default: return "UNKNOWN";
    }
}

int32_t Logger::buildLogString(char* logBuffer, uint32_t bufferLen, LogLevel logLevel, uint32_t line, const char* function, const char* fileName, 
                const char* logContent) {
    time_t now = time(nullptr);
    struct tm *ltm = localtime(&now);
    char timeBuffer[32];
    strftime(timeBuffer, sizeof(timeBuffer), "%Y-%m-%d %H:%M:%S", ltm); 

    std::string logLevelStr = getLogLevelString(logLevel);

    /// No length check, will truncate if space is insufficient
    snprintf(logBuffer, bufferLen, "[%s][%s][%s]%s[%s:%d]\n",
         getLogLevelString(logLevel).c_str(), function, timeBuffer, logContent, fileName, line);

    return 0;
}

void Logger::log(LogLevel logLevel, uint32_t line, const char* function, const char* fileName, 
                const char* logFormat, ...) {
    LogLevel configLevel = ConfigManager::getInstance().getLogLevel();
    if (configLevel == LogLevel::OFF) {
        return;
    }
    if (configLevel > logLevel) {
        return;
    }

    char logContent[512];
    va_list args;
    va_start(args, logFormat);
    vsnprintf(logContent, sizeof(logContent), logFormat, args);
    va_end(args);

    char logBuffer[1024];
    buildLogString(logBuffer, sizeof(logBuffer), logLevel, line, function, fileName, logContent);
    
    return log(configLevel, logBuffer);
}

void Logger::log(LogLevel logLevel, const char* logMessage) {
    LogLevel configLevel = ConfigManager::getInstance().getLogLevel();
    if (configLevel == LogLevel::OFF) {
        return;
    } 

    if (configLevel > logLevel) {
        return;
    }

    // Simple implementation for now, can be optimized to async file writing later to prevent IO blocking main process
    LogAppender appender = ConfigManager::getInstance().getLogAppender();
    switch (appender) {
        case LogAppender::CONSOLE:{
            std::cerr << logMessage;
            break;
        }
        case LogAppender::FILE:{
            FILE* pLogFile = fopen(logFileName.c_str(), "a");
            if (pLogFile != nullptr) {
                fwrite(logMessage, 1, strlen(logMessage), pLogFile);
                fflush(pLogFile);
                fclose(pLogFile);
                pLogFile = nullptr;
            }
            break;
        }
        default:
            break;
    }   
}


