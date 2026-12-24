/*
 * pbgz_file_handler.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <stdint.h>

#include "pbgz_file.h"
#include "io_wrapper.h"
#include "io_block.h"

class RoughIOBlock;


/// @brief Reader for pbgz format files
class PbgzFileReader {
public:
    int32_t open();

    PbgzFileHeader& getFileHeader();

    PbgzFileMeta& getBaseFileMeta();

    /* True when the most recent readDataBlock() parsed a data block (not EOF/end frame). */
    bool lastReadWasDataBlock() const { return lastReadWasData; }

    /* Prefetched format-probing bytes, consumed in order before regular reads. */
    void setPreReadData(const uint8_t* data, size_t len);

    /* Start byte offset of the currently read pbgz package in the input stream. */
    uint64_t getCurrentFileStart() const;

    /* Absolute start of the block most recently read by readDataBlock. */
    uint64_t getCurrentBlockStart() const { return currentBlockStart; }

    /* Reposition the underlying stream (used by the region iterator). Discards
       any prefetched bytes; only valid for seekable input. */
    int32_t seekToOffset(uint64_t offset);

    /* Index of the pbgz package currently being read. */
    int32_t getCurrentFileIndex() const { return currentFileIndex; }

    /* Read one data block; if dst is non-null, resize it and read the data into it. */
    int32_t readDataBlock(PbgzDataBlock& dataBlock, RoughIOBlock* dst = nullptr);

    PbgzFileReader(IOReader* pReader) : ioReader(pReader) {
        currentFileIndex = -1;  // -1 indicates no file has been read yet
        currentBlockStart = 0;
        preReadSize = 0;
        preReadPos = 0;
        lastReadWasData = false;
    }

    void close();

    virtual ~PbgzFileReader() { }

private:
    uint64_t currentBlockStart;

    int32_t initFileHeadAndMeta(bool isCheckMagic = false);

    static uint8_t* getFileReadBuffer();

    int32_t readFileMeta(PbgzFileMeta& fileMeta, bool isCheckMagic = true, bool usePreRead = true);

    /* New-format file-output archives pack the reference after the data. Locate the
       end frame, read its tail-reference offset and record it in base meta. */
    int32_t resolveTailReference();

    /* Consume the prefetch buffer first, then read directly from ioReader. */
    size_t readFromSource(void* pBuffer, size_t n);

private:
    std::map<int32_t, PbgzFileHeader> fileHeaderMap;  // File headers; a file may hold several concatenated packages
    std::map<int32_t, PbgzFileMeta> baseFileMetaMap;      // Base file metadata
    std::map<int32_t, uint64_t> fileStartMap;             // Start position of each concatenated package, for offset translation
    std::map<int32_t, bool> endFrameSeenMap;              // Whether the current package ended with an END frame
    int32_t currentFileIndex; // Current file sequence number
    IOReader* ioReader;
    bool lastReadWasData = false;

    /* Prefetched format-probing bytes, consumed in order first when reading back */
    uint8_t preReadBuf[BLOCK_TYPE_DETECT_SIZE];
    size_t preReadSize;   // prefetch bytes not yet consumed
    size_t preReadPos;    // Position within the prefetch buffer
};

/// @brief Writer for pbgz format files
/// @note: 
class PbgzFileWriter {
public:
    int32_t open();

    /* Writes the fixed-size stream end frame once. When the reference was packed
       after the data blocks, hasTailReference records its package-relative offset
       in the end frame so a seekable reader can locate it. */
    int32_t close(bool hasTailReference = false, uint64_t tailReferenceOffset = 0);

    int32_t writeFileMeta(PbgzFileMeta& fileMeta);

    int32_t writeBaseFileMeta() {
        return writeFileMeta(baseFileMeta);
    }

    int32_t writeBlockData(PbgzDataBlock& dataBlock);

    int32_t setBaseFileMeta(const PbgzFileMeta& metaInfo) {
        baseFileMeta = metaInfo;
        return 0;
    }

    PbgzFileWriter(IOWriter* pWriter ) : ioWriter(pWriter) {}

    virtual ~PbgzFileWriter() { 
        ioWriter = nullptr;
    }

    PbgzFileHeader& getFileHeader() {
        return fileHeader;
    }

    PbgzFileMeta& getBaseFileMeta() {
        return baseFileMeta;
    }

    /* Logical stream offset from package start; works for non-seekable writers too. */
    uint64_t getCurrentPos() const { return bytesWritten; }

    bool isEndWritten() const { return endWritten; }

private:
    static uint8_t* getFileWriteBuffer();

    int32_t initFileHead();

private:
    PbgzFileHeader fileHeader; // File header
    PbgzFileMeta baseFileMeta; // Base file meta
    IOWriter* ioWriter;
    uint64_t bytesWritten = 0;
    uint64_t blocksWritten = 0;
    bool opened = false;
    bool endWritten = false;
};
