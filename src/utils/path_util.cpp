/*
 * path_util.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <cstdio>
#include <cstring>
#include <filesystem>
#include <system_error>
#include <fstream>
#include <pwd.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>

#include "path_util.h"
#include "log/logger.h"
#include <vector>


namespace PathUtil {
    bool suffixCheck(const std::string& fileName,const std::string& suffix) {
        if (suffix.empty())
            return true;
        if (suffix.length() > fileName.length())
            return false;
        return (!strncmp(fileName.c_str() + fileName.length() - suffix.length(), suffix.c_str(), suffix.length()));
    }

    bool fileExists(const std::string& fileName) {
        return std::filesystem::exists(fileName);
    }

    bool fileReadble(const std::string& fileName) {
        std::error_code ec;
        auto perms = std::filesystem::status(fileName, ec).permissions();
        return (perms & std::filesystem::perms::owner_read) != std::filesystem::perms::none && !ec;
    }

    bool fileWriteable(const std::string& fileName) {
        std::error_code ec;
        auto perms = std::filesystem::status(fileName, ec).permissions();
        return (perms & std::filesystem::perms::owner_write) != std::filesystem::perms::none && !ec;
    }

    bool isFile(const std::string& filename) {
        return std::filesystem::is_regular_file(filename);
    }

    bool isDir(const std::string& filename) {
        return std::filesystem::is_directory(filename);
    }

    std::string getFileName(const std::string& fullFileName) {
        return std::filesystem::path(fullFileName).filename().string();
    }

    std::string getFilePath(const std::string& fullFileName) {
        std::string&& absFileName = std::filesystem::absolute(fullFileName).lexically_normal();
        return std::filesystem::path(absFileName).parent_path().string() + std::filesystem::path::preferred_separator;
    }

    std::string getAbsPath(const std::string& fileName) {
        std::filesystem::path fileNamePath(fileName);
        if (fileNamePath.is_absolute()) {
            return fileNamePath.lexically_normal();
        }
        return std::filesystem::absolute(fileName).lexically_normal();
    }

    std::string getAbsPath(const std::string& fileName, const std::string& baseDir) {
        std::filesystem::path fileNamePath(fileName);
        // If path is absolute, use it directly
        if (fileNamePath.is_absolute()) {
            return fileNamePath.lexically_normal();
        }
        
        // Otherwise, use base directory
        return std::filesystem::path((baseDir + std::filesystem::path::preferred_separator + fileName)).lexically_normal();
    }

    std::string createDir(const std::string& dir) {
        if (dir.empty()) {
            return "";
        }
        std::error_code ec;
        if (std::filesystem::exists(dir) && !std::filesystem::is_directory(dir)) {
            return "";
        }
        if (std::filesystem::create_directories(dir, ec)) {
            return getAbsPath(dir);
        }
        return "";
    }

    bool removeFile(const std::string& fileName) {
        std::error_code ec;
        return std::filesystem::remove(fileName, ec) && !ec;
    }

    std::string getHomePath() {
#if defined(_WIN32)
        char path[MAX_PATH];
        if (SUCCEEDED(SHGetFolderPath(NULL, CSIDL_PERSONAL, NULL, 0, path))) {
            return std::string(path);
        }
#else 
        const char* home = getenv("HOME");
        if (home != nullptr) {
            return std::string(home);
        }

        struct passwd *pwd = getpwuid(getuid());
        if (pwd != nullptr) {
            return std::string(pwd->pw_dir);
        }

        return "";
#endif
    }

    int64_t getFileMtime(const std::string& fileName) {
        struct stat st;
        if (0 != stat(fileName.c_str(), &st)) {
            return INT64_MAX;
        }
#if defined(__APPLE__) || defined(__MACH__) 
        return st.st_mtimespec.tv_sec;
#else
        return st.st_mtim.tv_sec;
#endif
    }

    int64_t getFileSize(const std::string& fileName) {
        struct stat st;
        if (0 != stat(fileName.c_str(), &st)) {
            return -1;
        }
        return st.st_size;
    }

    int64_t getGzUncompressedSize(const std::string& fileName) {
        struct stat st;
        if (0 != stat(fileName.c_str(), &st)) {
            return 0;
        }
        const int64_t fileSize = st.st_size;
        /* The trailer is ISIZE(4) + CRC32(4); a smaller file cannot carry one. */
        if (fileSize <= 8) {
            return 0;
        }

        FILE* fp = fopen(fileName.c_str(), "rb");
        if (fp == nullptr) {
            LOG_ERROR("File %s open failed.", fileName.c_str());
            return 0;
        }
        /* The trailer is only meaningful for a gzip stream. Without this check a
           plain text file's last four bytes are read as ISIZE. */
        uint8_t magic[2] = {0};
        if (2 != fread(magic, 1, sizeof(magic), fp) ||
            magic[0] != 0x1f || magic[1] != 0x8b) {
            fclose(fp);
            return 0;
        }
        uint8_t trailer[4] = {0};
        const bool readOk = (0 == fseek(fp, (long)(fileSize - 4), SEEK_SET)) &&
                            (4 == fread(trailer, 1, 4, fp));
        fclose(fp);
        if (!readOk) {
            return 0;
        }

        /* ISIZE is little-endian. */
        const uint32_t isize = (uint32_t)trailer[0] | ((uint32_t)trailer[1] << 8) |
                               ((uint32_t)trailer[2] << 16) | ((uint32_t)trailer[3] << 24);

        /* A length that does not even reach the compressed size is untrustworthy (wrapped past
           4 GiB, or a multi-member file where ISIZE covers the last member only): report unknown. */
        if ((int64_t)isize < fileSize) {
            return 0;
        }
        return (int64_t)isize;
    }

    int64_t estimateGzUncompressedSize(const std::string& fileName, uint64_t sampleBytes) {
        struct stat st;
        if (0 != stat(fileName.c_str(), &st) || st.st_size <= 0) {
            return 0;
        }
        const int64_t fileSize = st.st_size;
        FILE* fp = fopen(fileName.c_str(), "rb");
        if (fp == nullptr) {
            return 0;
        }
        if (sampleBytes == 0 || sampleBytes > (uint64_t)fileSize) {
            sampleBytes = (uint64_t)fileSize;
        }

        uint64_t isizeSum = 0;
        uint64_t compressed = 0;
        bool readError = false;
        while (compressed < sampleBytes) {
            const int64_t memberStart = (int64_t)compressed;
            if (memberStart + 18 > fileSize) {
                break;
            }
            if (0 != fseeko(fp, (off_t)memberStart, SEEK_SET)) {
                readError = true;
                break;
            }
            uint8_t head[12];
            if (12 != fread(head, 1, 12, fp)) {
                readError = true;
                break;
            }
            /* BGZF is gzip with an FEXTRA block holding BC (BSIZE). Plain gzip
               members have no such field and are not handled here. */
            if (head[0] != 0x1f || head[1] != 0x8b || head[2] != 8 || (head[3] & 0x04) == 0) {
                break;
            }
            const uint32_t xlen = (uint32_t)head[10] | ((uint32_t)head[11] << 8);
            std::vector<uint8_t> extra(xlen);
            if (xlen != 0 && fread(extra.data(), 1, xlen, fp) != xlen) {
                readError = true;
                break;
            }
            uint32_t bsize = 0;
            bool haveBsize = false;
            for (uint32_t i = 0; i + 4 <= xlen;) {
                const uint32_t subLen = (uint32_t)extra[i + 2] | ((uint32_t)extra[i + 3] << 8);
                if (extra[i] == 'B' && extra[i + 1] == 'C' && subLen == 2 && i + 6 <= xlen) {
                    bsize = (uint32_t)extra[i + 4] | ((uint32_t)extra[i + 5] << 8);
                    haveBsize = true;
                }
                i += 4 + subLen;
            }
            if (!haveBsize) {
                break;
            }
            const uint64_t memberLen = (uint64_t)bsize + 1;
            if (memberLen < 18 || (uint64_t)memberStart + memberLen > (uint64_t)fileSize) {
                readError = true;
                break;
            }
            /* ISIZE is the last 4 bytes of every member (after CRC32). */
            if (0 != fseeko(fp, (off_t)((uint64_t)memberStart + memberLen - 4), SEEK_SET) ||
                4 != fread(head, 1, 4, fp)) {
                readError = true;
                break;
            }
            isizeSum += (uint32_t)head[0] | ((uint32_t)head[1] << 8) |
                        ((uint32_t)head[2] << 16) | ((uint32_t)head[3] << 24);
            compressed += memberLen;
        }
        fclose(fp);

        /* No member was understood: not BGZF, or not a gzip stream at all. */
        if (compressed == 0) {
            return 0;
        }
        if (readError && compressed < sampleBytes / 2) {
            /* A truncated head sample is not a reliable ratio sample. */
            return 0;
        }
        if (compressed >= (uint64_t)fileSize) {
            return (int64_t)isizeSum;
        }
        const double ratio = (double)isizeSum / (double)compressed;
        if (ratio <= 0.0) {
            return 0;
        }
        return (int64_t)((double)fileSize * ratio);
    }

    bool isGzFile(const std::string& fileName) {
        // Open file in binary mode for reading
        FILE* fp = fopen(fileName.c_str(), "rb");
        if (fp == nullptr) {
            LOG_ERROR("File %s open failed.", fileName.c_str());
            return false;
        }
        
        // Get file status to check file size
        struct stat st;
        if (0 != stat(fileName.c_str(), &st)) {
            fclose(fp);
            return false;
        }
        
        int64_t fileSize = st.st_size;
        // Check if file has at least 3 bytes for gzip header magic number
        if (fileSize > 3) {
            uint8_t tmpBuf[3] = {0};
            if (fread(tmpBuf, 3, 1, fp) != 1) {
                fclose(fp);
                return false;
            }
            fclose(fp);
            // Check for gzip magic bytes: 0x1F 0x8B
            return (tmpBuf[0] == 0x1F && tmpBuf[1] == 0x8B);
        }
        fclose(fp);
        return false;
    }

    bool isBgzfFile(const std::string& fileName) {
        FILE* fp = fopen(fileName.c_str(), "rb");
        if (fp == nullptr) {
            return false;
        }
        uint8_t head[12] = {0};
        const size_t got = fread(head, 1, sizeof(head), fp);
        if (got != sizeof(head) || head[0] != 0x1f || head[1] != 0x8b ||
            head[2] != 8 || (head[3] & 0x04) == 0) {
            fclose(fp);
            return false;
        }
        const uint16_t xlen = (uint16_t)head[10] | ((uint16_t)head[11] << 8);
        if (xlen < 6) {
            fclose(fp);
            return false;
        }
        std::vector<uint8_t> extra(xlen);
        const size_t gotExtra = fread(extra.data(), 1, xlen, fp);
        fclose(fp);
        if (gotExtra != xlen) {
            return false;
        }
        size_t off = 0;
        while (off + 4 <= extra.size()) {
            const uint8_t si1 = extra[off];
            const uint8_t si2 = extra[off + 1];
            const uint16_t slen = (uint16_t)extra[off + 2] | ((uint16_t)extra[off + 3] << 8);
            off += 4;
            if (slen > extra.size() - off) {
                return false;
            }
            if (si1 == 'B' && si2 == 'C' && slen == 2) {
                return true;
            }
            off += slen;
        }
        return false;
    }

    std::string getFileNameFromGz(const std::string& gzFileName) {
        std::string originalName;
        do {
            std::ifstream file(gzFileName, std::ios::binary);
            if (!file.is_open()) {
                LOG_ERROR("Cannot open file:%s", gzFileName.c_str());
                break;
            }
            
            // Read gzip header
            unsigned char header[10];
            file.read(reinterpret_cast<char*>(header), 10);
            if (file.gcount() != 10) {
                LOG_ERROR("Not a valid gz file: %s", gzFileName.c_str());
                break;
            }
            
            // Check gzip magic bytes
            if (header[0] != 0x1F || header[1] != 0x8B) {
                LOG_ERROR("Not a valid gz file: %s", gzFileName.c_str());
                break;
            }
            
            // Check compression method (must be 8 = DEFLATE)
            if (header[2] != 8) {
                LOG_ERROR("Not supported compress format for gz file: %s", gzFileName.c_str());
                break;
            }
            
            // Get flags
            uint8_t flags = header[3];
            
            // Skip modification time (4 bytes), extra flags (1 byte), operating system (1 byte)
            // File pointer is already after the 10th byte
            
            // If extra field exists
            if (flags & 0x04) {
                uint8_t xlen[2];
                file.read(reinterpret_cast<char*>(xlen), 2);
                if (file.gcount() != 2) {
                    LOG_ERROR("Get extend info failed for gz file: %s", gzFileName.c_str());
                    break;
                }
                uint16_t extra_len = xlen[0] | (xlen[1] << 8);
                // Skip extra field
                file.seekg(extra_len, std::ios::cur);
            }
            
            // Read original filename (if exists)
            if (flags & 0x08) {
                std::vector<char> name;
                char ch;
                while (file.get(ch)) {
                    if (ch == '\0') {
                        break;
                    }
                    name.push_back(ch);
                }
                
                if (file.eof()) {
                    LOG_ERROR("Not a valid gz file: %s", gzFileName.c_str());
                    break;
                }
                
                originalName.assign(name.begin(), name.end());
                break;
            } else {
                LOG_ERROR("Cannot find file name in gz file: %s", gzFileName.c_str());
                break;
            }
        } while(0);

        
        if (originalName.empty()) {
            std::string gzName = getFileName(gzFileName);
            // Remove .gz extension
            if (gzName.length() > 3 && gzName.substr(gzName.length() - 3) == ".gz") {
                originalName = gzName.substr(0, gzName.length() - 3);
            } 
            // Remove .tgz extension and add .tar
            else if (gzName.length() > 4 && gzName.substr(gzName.length() - 4) == ".tgz") {
                originalName = gzName.substr(0, gzName.length() - 4) + ".tar";
            } 
            else {
                originalName = gzName;
            }
        }

        return originalName;
    }
}



