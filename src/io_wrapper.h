/*
 * io_wrapper.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */


#pragma once

#include "io_interface.h"
#include "portable_file_io.h"

#include <string>
#include <stdint.h>
#include <cerrno>
#include <memory>
#include <htslib/bgzf.h>
#include <isa-l/igzip_lib.h>
#include <zlib.h>
#include <cstring>

#if !defined(_WIN32)
#include <fcntl.h>
#include <sys/mman.h>
#endif

// Architecture detection - header only, no optimizations yet
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86) || defined(_X86_)
    #define ARCH_X86_64
    #include <immintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64) || defined(__aarch64__)
    #define ARCH_ARM64
    #include <arm_neon.h>
#endif

#if !defined(_WIN32)
class FileOperator {
public:
    friend class FileReader;
    friend class FileWriter;
public:
    int32_t openIO();

    void closeIO();

    FileOperator(const std::string& inFileName) : fileName(inFileName) {
        mappedAddress = nullptr;
        fileSize = 0;
        fd = -1;
        position = 0;
    }

    virtual ~FileOperator() {
        closeIO();
    }

    int32_t seekIO(uint64_t seekOffset, IOWhence whence);

protected:
    int32_t mmapFile(size_t mapFileSize);

protected:
    std::string fileName;
    int fd;
    uint8_t* mappedAddress;
    size_t fileSize;
    size_t position;
    int32_t mapMode;
    int32_t openMode;
};

class FileReader : public IOReader, public SeekableReader {

public:
    int32_t openIO() override;

    void closeIO() override {return fo.closeIO();}

    size_t readIO(void* pBuffer, size_t readSize) override;

    size_t readLine(std::string& line) override;

    FileReader(const std::string& inFileName): fo(inFileName) {
        fo.openMode = O_RDONLY;
        fo.mapMode = PROT_READ;
    }

    void* getAt(size_t pos);

    int32_t seekIO(uint64_t seekOffset,
                   IOWhence whence = IOWhence::IO_WHENCE_SET) override {
        return fo.seekIO(seekOffset, whence);
    }

    size_t getFileSize() override {
        return fo.fileSize;
    }

    size_t getCurrentPos() override {
        return fo.position;
    }

private:
    FileOperator fo;
};

class FileWriter : public IOWriter, public SeekableWriter {
public:
    int32_t openIO();

    void closeIO();

    size_t writeIO(const void* pBuffer, size_t writeLen);

    FileWriter(const std::string& inFileName): fo(inFileName)  {
        fo.openMode = O_RDWR | O_CREAT;
        fo.mapMode = PROT_READ|PROT_WRITE;
        mapSize = 0;
        initialMapSize = 0;
    }

    int32_t seekIO(uint64_t seekOffset,
                   IOWhence whence = IOWhence::IO_WHENCE_SET) override {
        return fo.seekIO(seekOffset, whence);
    }

    int32_t seekToEnd() override {
        return fo.seekIO(fo.fileSize, IOWhence::IO_WHENCE_SET);
    }

    int32_t writeIOAt(size_t seekOffset, const void* pBuffer, size_t writeLen) override;

    void flushIO() override {
        if (fo.mappedAddress != nullptr && fo.fileSize > 0) {
            /* Synchronous write-back: data must be durable before the call returns. */
            if (0 != msync(fo.mappedAddress, fo.fileSize, MS_SYNC)) {
                latchWriteError(errno);
            }
        }
    }

    ~FileWriter() {
    }

    size_t getMappedSize(size_t fileSize);

    size_t calculateNextMapSize();

    size_t getCurrentPos() override {
        return fo.position;
    }

    size_t getFileSize() override {
        return fo.fileSize;
    }

protected:
    FileOperator fo;
    size_t mapSize;
    size_t initialMapSize;
};

#endif  /* !_WIN32 */

/*
 * Default file implementation used by the engines.  Streaming is the default so
 * resident memory stays bounded; define PBGZ_USE_MMAP_IO=1 to use the original
 * mmap implementation on POSIX platforms.
 */
#if !defined(_WIN32) && defined(PBGZ_USE_MMAP_IO) && (PBGZ_USE_MMAP_IO)
using DefaultFileReader = FileReader;
using DefaultFileWriter = FileWriter;
#else
using DefaultFileReader = BufferedFileReader;
using DefaultFileWriter = BufferedFileWriter;
#endif

#if !defined(_WIN32)
/*
 * STDOUT/pipe writer for pbgz containers. The container needs a seekable
 * target to patch its dynamic-meta offset, so writes go to a temporary file and
 * are copied to stdout by closeIO().
 */
class StagedPipeWriter : public IOWriter, public SeekableWriter {
public:
    StagedPipeWriter() = default;
    ~StagedPipeWriter() override { closeIO(); }

    int32_t openIO() override;
    void closeIO() override;
    size_t writeIO(const void* pBuffer, size_t writeLen) override;

    int32_t seekIO(uint64_t seekOffset,
                   IOWhence whence = IOWhence::IO_WHENCE_SET) override;
    int32_t seekToEnd() override;
    int32_t writeIOAt(size_t seekOffset, const void* pBuffer, size_t writeLen) override;
    void flushIO() override;
    size_t getCurrentPos() override;
    size_t getFileSize() override;

private:
    std::string tempPath_;
    std::unique_ptr<DefaultFileWriter> writer_;
    bool closed_ = true;
};
#endif

class PipeReader : public IOReader {
public:
    PipeReader() : lineBuffer(nullptr), bufferSize(0), bufferPos(0), bytesRead(0) { }

    // Pipe reading does not require open and close operations
    int openIO() override { return 0; }
    void closeIO() override { return; }

    size_t readIO(void* pBuffer, size_t readSize) override;
    size_t readLine(std::string& line) override;

    ~PipeReader();

private:
    char* lineBuffer;      // Buffer pointer
    size_t bufferSize;     // Buffer size
    size_t bufferPos;      // Current buffer position
    ssize_t bytesRead;     // Number of bytes read this time
};


class PipeWriter : public IOWriter {
public:
    PipeWriter() { }

    // Pipe writing does not require open and close operations
    int openIO() { return 0; }
    void closeIO() { return; }

    size_t writeIO(const void* pBuffer, size_t writeLen);
};

class GzFileReader : public IOReader {
public:
    GzFileReader(const std::string& fileName, uint32_t parall) {
        gzFileName = fileName;
        parallel = parall;
        lineBuffer = nullptr;
        bufferSize = 0;
        bufferPos = 0;
        bytesRead = 0;
    }

    int openIO() override;

    size_t readIO(void* pBuffer, size_t readSize) override;

    size_t readLine(std::string& line) override;
    size_t readLine(std::string& line, ChecksumStream* sink) override;

    void closeIO() override;

    ~GzFileReader() {
        closeIO();
    }
private:
    std::string gzFileName;
    BGZF* fpGz;
    uint32_t parallel;

    // Buffer state management
    char* lineBuffer;      // Buffer pointer
    size_t bufferSize;     // Buffer size
    size_t bufferPos;      // Current buffer position
    ssize_t bytesRead;     // Number of bytes read this time
};

class GzFileWriter : public IOWriter {
public:
    GzFileWriter(std::string& fileName, uint32_t parall) {
        gzFileName = fileName;
        parallel = parall;
    }

    int openIO() override;

    size_t writeIO(const void* pBuffer, size_t writeLen) override;

    void closeIO() override;

    ~GzFileWriter() {
        closeIO();
    }

private:
    std::string gzFileName;
    BGZF* fpGz;
    uint32_t parallel;
};

class FastGzFileReader : public IOReader {
public:
    FastGzFileReader(const std::string& fileName) : fileReader(fileName) {
        gzFileName = fileName;
        lineBuffer = nullptr;
        bufferSize = 0;
        bufferPos = 0;
        bytesRead = 0;
    }

    int openIO() override;

    size_t readIO(void* pBuffer, size_t readSize) override;

    size_t readLine(std::string& line) override;
    size_t readLine(std::string& line, ChecksumStream* sink) override;

    void closeIO() override;

    ~FastGzFileReader() {
        closeIO();
    }

private:
    std::string gzFileName;
    DefaultFileReader fileReader;

    struct inflate_state isalState;
    struct isal_gzip_header isalHeader;
    size_t isalExtraEach;
    uint8_t* isalExtraBuffer;
    uint32_t isalExtraLen;
    uint8_t* isalInputBuffer;
    int64_t isalInputLength;
    int64_t firstReadLen;

    // Buffer state management
    char* lineBuffer;      // Buffer pointer
    size_t bufferSize;     // Buffer size
    size_t bufferPos;      // Current buffer position
    size_t bytesRead;     // Number of bytes read this time

    // Helper function
    bool readMoreDataAndReset(uint8_t* isalIn, uint32_t isalInLen, uint8_t* isalOut, uint32_t isalOutLen, bool isMultipleHeaders);
    int64_t processMultipleGzipHeaders();
};

class GzPipeReader : public IOReader {
public:
    GzPipeReader(uint32_t paral);

    int openIO() override;

    size_t readIO(void* pBuffer, size_t readSize) override;

    size_t readLine(std::string& line) override;

    void closeIO() override;

    ~GzPipeReader() {
        closeIO();
    }
private:
    BGZF* fpGz;
    uint32_t parallel;

    // Buffer state management
    char* lineBuffer;      // Buffer pointer
    size_t bufferSize;     // Buffer size
    size_t bufferPos;      // Current buffer position
    ssize_t bytesRead;     // Number of bytes read this time
};

class GzPipeWriter : public IOWriter {
public:
    GzPipeWriter(uint32_t paral);

    int openIO() override;

    size_t writeIO(const void* pBuffer, size_t writeLen) override;

    void closeIO() override;

    ~GzPipeWriter() {
        closeIO();
    }
private:
    BGZF* fpGz;
    uint32_t parallel;
};

class FastGzPipeReader : public IOReader {
public:
    FastGzPipeReader();

    int openIO() override;
    size_t readIO(void* pBuffer, size_t readSize) override;
    size_t readLine(std::string& line) override;
    void closeIO() override;

    ~FastGzPipeReader() {
        closeIO();
    }
private:
    PipeReader pipeReader;

    // ISAL decompression state
    struct inflate_state state;
    bool stateInitialized;

    // ISAL gzip header
    struct isal_gzip_header gzipHeader;

    // Buffers
    uint8_t* inputBuffer;
    uint8_t* outputBuffer;
    uint8_t* remainingBuffer;
    size_t inputBufferSize;
    size_t outputBufferSize;
    size_t remainingBufferSize;
    size_t remainingSize;

    // Status flags
    bool streamEnded;
};
