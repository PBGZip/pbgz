/*
 * path_util.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <cstdint>
#include <string>

namespace PathUtil {
    /// @brief Check if filename ends with suffix
    /// @param fileName  File name
    /// @param suffix    Suffix
    /// @return bool     true/false
    bool suffixCheck(const std::string& fileName, const std::string& suffix);

    /// @brief Check if file exists
    /// @param fileName  File name
    /// @return bool     true: exists / false: not exists
    bool fileExists(const std::string& fileName);

    /// @brief Check if file is readable
    /// @param fileName 
    /// @return  bool  true/false
    bool fileReadble(const std::string& fileName);

    /// @brief Check if file is writable
    /// @param fileName 
    /// @return  bool  true/false
    bool fileWriteable(const std::string& fileName);

    /// @brief Get file name without directory from full path
    /// @param fullFileName 
    /// @return File name without directory
    std::string getFileName(const std::string& fullFileName);

    /// @brief Get directory path from full file name
    /// @param fullFileName 
    /// @return Directory where file is located
    std::string getFilePath(const std::string& fullFileName);

    /// @brief Get absolute path of file
    /// @param fileName 
    /// @return Absolute path of file
    std::string getAbsPath(const std::string& fileName);

    /// @brief Get absolute path of file relative to base directory
    /// @param fileName 
    /// @param baseDir Base directory path
    /// @return Absolute path of file
    std::string getAbsPath(const std::string& fileName, const std::string& baseDir);

    /// @brief Create directory
    /// @param dir 
    /// @return Absolute path of created directory
    std::string createDir(const std::string& dir);

    /// @brief Check if path is a directory
    /// @param filename 
    /// @return  bool  true/false
    bool isDir(const std::string& filename);

    /// @brief Check if path is a regular file
    /// @param filename 
    /// @return bool  true/false
    bool isFile(const std::string& filename);

    /// @brief Remove file
    /// @param fileName 
    /// @return bool  true/false
    bool removeFile(const std::string& fileName);

    /// @brief Get home directory
    /// @return Absolute path of home directory
    std::string getHomePath();

    /// @brief Get file last modification time
    /// @return 
    int64_t getFileMtime(const std::string& fileName);

    /// @brief Get file size
    /// @param fileName 
    /// @return File size
    int64_t getFileSize(const std::string& fileName);

    /// @brief Check if file is a gzip file by reading magic bytes
    /// @param fileName File name to check
    /// @return bool true if file is gzip format, false otherwise
    bool isGzFile(const std::string& fileName);

    /// @brief Check if file is a BGZF-compressed stream (gzip with the "BC" extra field).
    /// @param fileName File name to check
    /// @return bool true if file is BGZF format, false otherwise
    bool isBgzfFile(const std::string& fileName);

    /// @brief Uncompressed size a gzip file stands for, read from its trailer (ISIZE,
    ///        length modulo 2^32). Returns 0 ("unknown") when the value cannot be trusted
    ///        (ISIZE smaller than the compressed file, multi-member file, or not gzip).
    ///
    /// @param fileName Gzip file name
    /// @return Uncompressed size in bytes, or 0 when unknown
    int64_t getGzUncompressedSize(const std::string& fileName);

    /// @brief Estimate the uncompressed size of a BGZF/gzip file from a head sample.
    ///
    /// BGZF members carry their uncompressed length (ISIZE) and total length (BSIZE)
    /// in every member, so a small head sample gives the compression ratio without
    /// reading the whole file. Single-member gzip is measured exactly.
    ///
    /// @param fileName Gzip/BGZF file name
    /// @param sampleBytes Bytes of the file to inspect before extrapolating
    /// @return Estimated uncompressed size in bytes, or 0 when the file is not a
    ///         recognised BGZF/gzip stream
    int64_t estimateGzUncompressedSize(const std::string& fileName,
                                       uint64_t sampleBytes = 4ull << 20);

    /// @brief Extract original filename from gzip file header
    /// @param fileName Gzip file name
    /// @return Original filename extracted from gz header or derived from gz filename
    std::string getFileNameFromGz(const std::string& fileName);
}
