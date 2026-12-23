/*
 * logger.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#ifndef LOGGER_H
#define LOGGER_H

#include <stdint.h>
#include <string>

enum class LogLevel{
    TRACE = 0,     // Trace log
    DEBUGGING = 1, // Debug log
    INFO = 2,      // Important information
    WARNING = 3,   // Warning log
    ERROR = 4,     // Error log
    FATAL = 5,     // Fatal error
    OFF = 6        // Turn off all logs
 };

 enum class LogAppender{
    CONSOLE = 0,  // Output to console
    FILE = 1,     // Output to file
 };


class Logger {
public:
    void log(LogLevel logLevel, uint32_t line, const char* function, const char* fileName, 
                const char* logFormat, ...);

    static Logger& getInstance();

    void log(LogLevel logLevel, const char* logMessage);

private:
    std::string getLogLevelString(LogLevel logLevel);

    int32_t buildLogString(char* logBuffer, uint32_t bufferLen, LogLevel logLevel, uint32_t line, const char* function, const char* fileName, 
                const char* logContent);
    
    Logger();

private:
    std::string logFileName;
};




#define LOG_TRACE(logFormat, ... )  \
    Logger::getInstance().log(LogLevel::TRACE, __LINE__, __FUNCTION__, __FILE__, logFormat, ##__VA_ARGS__) 

#define LOG_DEBUG(logFormat, ... )  \
    Logger::getInstance().log(LogLevel::DEBUGGING, __LINE__, __FUNCTION__, __FILE__, logFormat, ##__VA_ARGS__) 

#define LOG_INFO(logFormat, ... )  \
    Logger::getInstance().log(LogLevel::INFO, __LINE__, __FUNCTION__, __FILE__, logFormat, ##__VA_ARGS__) 

#define LOG_WARNING(logFormat, ... )  \
    Logger::getInstance().log(LogLevel::WARNING, __LINE__, __FUNCTION__, __FILE__, logFormat, ##__VA_ARGS__) 

#define LOG_ERROR(logFormat, ... )  \
    Logger::getInstance().log(LogLevel::ERROR, __LINE__, __FUNCTION__, __FILE__, logFormat, ##__VA_ARGS__) 

#define LOG_FATAL(logFormat, ... )  \
    Logger::getInstance().log(LogLevel::FATAL, __LINE__, __FUNCTION__, __FILE__, logFormat, ##__VA_ARGS__) 


#endif

