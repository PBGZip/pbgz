/*
 * pbgz_file_handler.cpp - CPP file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include "pbgz_file_wrapper.h"
#include "io_block.h"
#include "log/logger.h"
#include "coder_json.h"

// Temporary buffer for parsing meta; a fixed moderate size suffices
const uint32_t PBGZ_FILE_READ_BUFFER_LENGTH = 16 * 1024 * 1024;

uint8_t* PbgzFileReader::getFileReadBuffer(){
	// Thread-local buffer, freed on thread exit
    thread_local static std::unique_ptr<uint8_t[]> pReadBuffer;
    
    if (!pReadBuffer) {
        // Allocate the buffer
        pReadBuffer = std::make_unique<uint8_t[]>(PBGZ_FILE_READ_BUFFER_LENGTH);
        if (!pReadBuffer) { // make_unique returns null on failure
            LOG_ERROR("Failed to allocate memory for write buffer.");
        }
    }

    // Return the raw buffer
    return pReadBuffer.get();
}

void PbgzFileReader::setPreReadData(const uint8_t* data, size_t len) {
    preReadPos = 0;
    preReadSize = 0;
    if (data != nullptr && len > 0) {
        const size_t toCopy = (len <= sizeof(preReadBuf)) ? len : sizeof(preReadBuf);
        memcpy(preReadBuf, data, toCopy);
        preReadSize = toCopy;
    }
}

/* Regular read entry: consume the prefetch buffer first, then read ioReader. */
size_t PbgzFileReader::readFromSource(void* pBuffer, size_t n) {
    size_t got = 0;
    if (pBuffer == nullptr) {
        return 0;
    }
    while (got < n && preReadSize > 0) {
        const size_t toCopy = (n - got < preReadSize) ? (n - got) : preReadSize;
        memcpy((uint8_t*)pBuffer + got, preReadBuf + preReadPos, toCopy);
        preReadPos += toCopy;
        preReadSize -= toCopy;
        got += toCopy;
    }
    while (got < n) {
        const size_t r = ioReader->readIO((uint8_t*)pBuffer + got, n - got);
        if (r == (size_t)-1) {
            return (size_t)-1;
        }
        if (r == 0) {
            break;
        }
        got += r;
    }
    return got;
}

int32_t PbgzFileReader::seekToOffset(uint64_t offset) {
    if (ioReader == nullptr) {
        return -1;
    }
    SeekableReader* seekable = dynamic_cast<SeekableReader*>(ioReader);
    if (seekable == nullptr) {
        return -1;
    }
    /* The format probe prefetches up to 1MB; discard it before a real seek. */
    preReadSize = 0;
    preReadPos = 0;
    if (seekable->seekIO(offset) != 0) {
        return -1;
    }
    currentBlockStart = offset;
    return 0;
}

int32_t PbgzFileReader::open() {
     // Read the PBGZ file header and meta
    if (0 != initFileHeadAndMeta()) {
        LOG_ERROR("Create PbgzFileReader, load head and meta failed");
        return -1;
    }
    return 0;
}

int32_t PbgzFileReader::initFileHeadAndMeta(bool isCheckMagic) {
    if (ioReader == nullptr) {
        LOG_ERROR("IO reader is NULL.");
        return -1;
    }

    /* Record the start position of this package in the input stream. */
    uint64_t fileStartPos = 0;
    SeekableReader* posReader = dynamic_cast<SeekableReader*>(ioReader);
    if (posReader != nullptr) {
        const uint64_t curPos = (uint64_t)posReader->getCurrentPos();
        const uint64_t realPos = (curPos >= preReadSize) ? (curPos - preReadSize) : 0;
        const uint64_t consumed = isCheckMagic ? PBGZ_FILE_MAGIC_LENGTH : 0;
        fileStartPos = (realPos >= consumed) ? (realPos - consumed) : 0;
    }

    uint8_t* pReadBuffer = getFileReadBuffer();
    if (pReadBuffer == nullptr) {
        LOG_ERROR("Failed to get read buffer.");
        return -1;
    }

    PbgzFileHeader fileHeader;
    size_t readLen = 0;
    if (!isCheckMagic) {
        readLen = readFromSource(pReadBuffer, PBGZ_FILE_MAGIC_LENGTH);
        if (readLen != PBGZ_FILE_MAGIC_LENGTH) {
            LOG_ERROR("Failed to read file header from io, readLen=%d", readLen);
            return -1;
        }
        if (memcmp(pReadBuffer, PBGZ_FILE_MAGIC.c_str(), PBGZ_FILE_MAGIC_LENGTH) != 0) {
            LOG_ERROR("IO is not a valid pbgz format, magic no is %X", (uint32_t)(*(uint32_t*)pReadBuffer));
            return -1;
        }
    }
    fileHeader.setBlockType(FILE_HEADER);

    readLen = readFromSource(pReadBuffer, PBGZ_FILE_VERSION_LENGTH);
    if (readLen != PBGZ_FILE_VERSION_LENGTH) {
        LOG_ERROR("Failed to read file version from IO");
        return -1;
    }
    fileHeader.setVersion(pReadBuffer, PBGZ_FILE_VERSION_LENGTH);

    /* The header extension is retained for wire compatibility with older readers.
       New writers always leave it zero; the stream is self-describing from base meta. */
    readLen = readFromSource(pReadBuffer, sizeof(uint32_t));
    if (readLen != sizeof(uint32_t)) {
        LOG_ERROR("Failed to read file header extension length from IO");
        return -1;
    }
    uint32_t fileHeadSize = *(uint32_t*)pReadBuffer;
    if (fileHeadSize > 0) {
        if (fileHeadSize > PBGZ_FILE_READ_BUFFER_LENGTH) {
            LOG_ERROR("File header extension too large: %u", fileHeadSize);
            return -1;
        }
        readLen = readFromSource(pReadBuffer, fileHeadSize);
        if (readLen != fileHeadSize) {
            LOG_ERROR("Failed to read file header extension from IO");
            return -1;
        }
        if (readLen >= sizeof(uint64_t)) {
            /* Ignored for the streaming format; kept for old header layout parsing. */
            fileHeader.setDynamicMetaOffset(*(uint64_t*)pReadBuffer);
        }
    }

    const int32_t packageIndex = ++currentFileIndex;
    fileHeaderMap[packageIndex] = fileHeader;
    fileStartMap[packageIndex] = fileStartPos;
    endFrameSeenMap[packageIndex] = false;

    PbgzFileMeta baseFileMeta;
    baseFileMeta.setMetaType(BASE_FILE_META);
    if (0 != readFileMeta(baseFileMeta)) {
        LOG_ERROR("Read base file meta failed.");
        return -1;
    }
    baseFileMetaMap[packageIndex] = baseFileMeta;
    if (0 != resolveTailReference()) {
        LOG_ERROR("Resolve tail-packed reference failed.");
        return -1;
    }
    return 0;
}

int32_t PbgzFileReader::resolveTailReference() {
    if (currentFileIndex < 0 || baseFileMetaMap.find(currentFileIndex) == baseFileMetaMap.end()) {
        return 0;
    }
    PbgzFileMeta& baseMeta = baseFileMetaMap[currentFileIndex];
    Json::Value& meta = baseMeta.getMetaData();
    if (!meta.isMember("refe") || !meta["refe"].isObject() ||
        !meta["refe"].isMember("in_tail") || !meta["refe"]["in_tail"].asBool()) {
        return 0;
    }

    SeekableReader* seekable = dynamic_cast<SeekableReader*>(ioReader);
    if (seekable == nullptr) {
        LOG_ERROR("Tail-packed reference requires seekable file input");
        fprintf(stderr, "Error: this archive stores its packed reference at the end of the file and cannot be decompressed from a pipe; use a regular file as input.\n");
        return -1;
    }

    /* preReadBuf may already contain bytes past the logical position; convert to the
       logical stream offset and discard the prefetch cache while seeking. */
    const uint64_t curPos = seekable->getCurrentPos();
    const uint64_t savedLogical = (curPos >= preReadSize) ? (curPos - preReadSize) : 0;
    preReadPos = 0;
    preReadSize = 0;
    if (seekable->seekIO(savedLogical) != 0) {
        return -1;
    }

    auto readExact = [&](uint8_t* dst, size_t n) -> bool {
        const size_t got = readFromSource(dst, n);
        return got == n;
    };
    auto restoreAndFail = [&]() -> int32_t {
        (void)seekable->seekIO(savedLogical);
        return -1;
    };

    const uint64_t fileSize = seekable->getFileSize();
    uint64_t refOffset = 0;
    bool found = false;
    for (;;) {
        uint32_t magic = 0;
        if (!readExact((uint8_t*)&magic, PBGZ_DATA_BLOCK_MAGIC_LENGTH)) {
            LOG_ERROR("Tail reference scan reached EOF before end frame");
            return restoreAndFail();
        }
        if (magic == PBGZ_DATA_BLOCK_MAGIC) {
            uint32_t metaLength = 0;
            if (!readExact((uint8_t*)&metaLength, PBGZ_DATA_BLOCK_META_SIZE_LENGTH) ||
                metaLength == 0 || metaLength > PBGZ_FILE_READ_BUFFER_LENGTH) {
                LOG_ERROR("Tail reference scan found invalid data block meta length");
                return restoreAndFail();
            }
            uint64_t pos = seekable->getCurrentPos();
            /* Skip block meta and its checksum to reach the data-length field. */
            uint64_t next = pos + (uint64_t)metaLength + PBGZ_DATA_BLOCK_META_CHECKSUM_LENGTH;
            if (next > fileSize || seekable->seekIO(next) != 0) {
                LOG_ERROR("Tail reference scan failed seeking over block meta");
                return restoreAndFail();
            }
            uint32_t dataLength = 0;
            if (!readExact((uint8_t*)&dataLength, PBGZ_DATA_BLOCK_DATA_SIZE_LENGTH)) {
                LOG_ERROR("Tail reference scan failed reading data block length");
                return restoreAndFail();
            }
            pos = seekable->getCurrentPos();
            next = pos + (uint64_t)dataLength + PBGZ_DATA_BLOCK_CHECKSUM_LENGTH;
            if (next > fileSize || seekable->seekIO(next) != 0) {
                LOG_ERROR("Tail reference scan failed seeking over block data");
                return restoreAndFail();
            }
        } else if (magic == PBGZ_FILE_META_MAGIC) {
            uint32_t metaLength = 0;
            if (!readExact((uint8_t*)&metaLength, PBGZ_FILE_META_SIZE_LENGTH) ||
                metaLength > PBGZ_FILE_READ_BUFFER_LENGTH) {
                LOG_ERROR("Tail reference scan found invalid file meta length");
                return restoreAndFail();
            }
            const uint64_t pos = seekable->getCurrentPos();
            const uint64_t next = pos + (uint64_t)metaLength + PBGZ_FILE_META_CHECKSUM_LENGTH;
            if (next > fileSize || seekable->seekIO(next) != 0) {
                LOG_ERROR("Tail reference scan failed seeking over file meta");
                return restoreAndFail();
            }
        } else if (magic == PBGZ_END_FRAME_MAGIC) {
            uint8_t tail[PBGZ_END_FRAME_SIZE - sizeof(uint32_t)];
            if (!readExact(tail, sizeof(tail))) {
                LOG_ERROR("Tail reference scan found truncated end frame");
                return restoreAndFail();
            }
            uint32_t flags = 0;
            uint64_t packageSize = 0, blockCount = 0, reserved = 0;
            memcpy(&flags, tail + 0, 4);
            memcpy(&packageSize, tail + 4, 8);
            memcpy(&blockCount, tail + 12, 8);
            memcpy(&reserved, tail + 20, 8);
            (void)packageSize;
            (void)blockCount;
            if ((flags & PBGZ_END_FLAG_TAIL_REFE) != 0) {
                refOffset = reserved;
                found = true;
            }
            break;
        } else {
            LOG_ERROR("Tail reference scan found unknown frame magic: %X", magic);
            return restoreAndFail();
        }
    }

    if (seekable->seekIO(savedLogical) != 0) {
        LOG_ERROR("Tail reference scan failed restoring input position");
        return -1;
    }
    if (!found || refOffset == 0) {
        LOG_ERROR("Tail-packed reference metadata missing in end frame");
        return -1;
    }
    meta["refe"]["offset"] = (Json::Value::Int64)refOffset;
    return 0;
}

int32_t PbgzFileReader::readFileMeta(PbgzFileMeta& fileMeta, bool isCheckMagic, bool usePreRead) {
     if (ioReader == nullptr) {
        LOG_ERROR("IO reader is NULL.");
        return -1;
    }
    // Read the file header
    uint8_t* pReadBuffer = getFileReadBuffer();
    if (pReadBuffer == nullptr) {
        LOG_ERROR("Failed to get read buffer.");   
        return -1; 
    }

    size_t readLen = 0;

    // read file meta magic
    if (isCheckMagic) {
        readLen = usePreRead ? readFromSource(pReadBuffer, PBGZ_FILE_META_MAGIC_LENGTH)
                             : ioReader->readIO(pReadBuffer, PBGZ_FILE_META_MAGIC_LENGTH);
        if (readLen == 0) {
            LOG_INFO("No file meta information found in IO");
            return 0; // No file meta information, not an error
        }
        if (readLen != PBGZ_FILE_META_MAGIC_LENGTH) {
            LOG_ERROR("IO is not a valid pbgz file.");
            return -1;
        }
        if (0 != memcmp(pReadBuffer, &PBGZ_FILE_META_MAGIC, PBGZ_FILE_META_MAGIC_LENGTH)) {
            LOG_ERROR("IO is not a valid pbgz format, file meta magic no is %X, expect %X", 
                (*(uint32_t*)pReadBuffer), PBGZ_FILE_META_MAGIC);
            return -1;
        }
    }
    fileMeta.setBlockType(FILE_META);

    // read file meta length
    readLen = usePreRead ? readFromSource(pReadBuffer, PBGZ_FILE_META_SIZE_LENGTH)
                         : ioReader->readIO(pReadBuffer, PBGZ_FILE_META_SIZE_LENGTH);
    if (readLen != PBGZ_FILE_META_SIZE_LENGTH) {
        LOG_ERROR("Failed to read file meta length from IO.");
        return -1; // File read error       
    }

    const uint32_t metaLength = (uint32_t)(*(uint32_t*)(pReadBuffer));
    // read the the meta data 
    readLen = usePreRead ? readFromSource(pReadBuffer, metaLength)
                         : ioReader->readIO(pReadBuffer, metaLength);
    if (readLen != metaLength) {
        LOG_ERROR("Failed to read file meta data from IO.");
        return -1; // File read error   
    }
    coder_json fileMetaCoder;
    fileMetaCoder.decoder(pReadBuffer, metaLength, fileMeta.getMetaData());

    readLen = usePreRead ? readFromSource(pReadBuffer, PBGZ_FILE_META_CHECKSUM_LENGTH)
                         : ioReader->readIO(pReadBuffer, PBGZ_FILE_META_CHECKSUM_LENGTH);
    if (readLen != PBGZ_FILE_META_CHECKSUM_LENGTH) {
        LOG_ERROR("Failed to read file meta data from IO.");
        return -1; // File read error   
    }
    fileMeta.setMetaChecksum(*(uint64_t*)pReadBuffer);
    return 0;
}

void PbgzFileReader::close() {
    if (ioReader) {
        ioReader->closeIO();
    }

    return;
}

PbgzFileHeader& PbgzFileReader::getFileHeader() {
    if (currentFileIndex < 0) {
        LOG_ERROR("No file has been read yet.");
        throw std::runtime_error("No file has been read yet.");
    }

    if (fileHeaderMap.find(currentFileIndex) == fileHeaderMap.end()) {
        LOG_ERROR("File header not found for current file index: %d", currentFileIndex);
        throw std::runtime_error("File header not found for current file index.");
    }
    
    return fileHeaderMap[currentFileIndex];
}

PbgzFileMeta& PbgzFileReader::getBaseFileMeta() {
    // if currentFileIndex is -1, it means no file has been read yet
    if (currentFileIndex < 0) {
        LOG_ERROR("No file has been read yet.");
        throw std::runtime_error("No file has been read yet.");
    }

    return baseFileMetaMap[currentFileIndex];
}

uint64_t PbgzFileReader::getCurrentFileStart() const {
    if (currentFileIndex < 0) {
        return 0;
    }
    std::map<int32_t, uint64_t>::const_iterator it = fileStartMap.find(currentFileIndex);
    return (it == fileStartMap.end()) ? 0 : it->second;
}

int32_t PbgzFileReader::readDataBlock(PbgzDataBlock& dataBlock, RoughIOBlock* dst) {
    if (!ioReader) {
        LOG_ERROR("File is not open.");
        return -1;
    }
    lastReadWasData = false;

    uint8_t* pReadBuffer = getFileReadBuffer();
    if (!pReadBuffer) {
        LOG_ERROR("Failed to get read buffer.");
        return -1;
    }

    SeekableReader* seekableReader = dynamic_cast<SeekableReader*>(ioReader);
    if (seekableReader != nullptr) {
        const uint64_t curPos = (uint64_t)seekableReader->getCurrentPos();
        currentBlockStart = (curPos >= preReadSize) ? (curPos - preReadSize) : 0;
    } else {
        currentBlockStart = 0;
    }

    for (;;) {
        size_t readLen = readFromSource(pReadBuffer, PBGZ_DATA_BLOCK_MAGIC_LENGTH);
        if (readLen == 0) {
            const PbgzFileHeader& hdr = getFileHeader();
            if (!hdr.isLegacyV21()) {
                bool ended = false;
                auto it = endFrameSeenMap.find(currentFileIndex);
                if (it != endFrameSeenMap.end()) ended = it->second;
                if (!ended) {
                    LOG_ERROR("Truncated pbgz stream: missing end frame");
                    return -1;
                }
            }
            return 0;
        }
        if (readLen != PBGZ_DATA_BLOCK_MAGIC_LENGTH) {
            LOG_ERROR("Failed to read PBGZ data block header.");
            return -1;
        }

        uint32_t magic = 0;
        memcpy(&magic, pReadBuffer, sizeof(magic));

        if (magic == PBGZ_DATA_BLOCK_MAGIC) {
            dataBlock.setBlockType(FILE_DATA);

            readLen = readFromSource(pReadBuffer, PBGZ_DATA_BLOCK_META_SIZE_LENGTH);
            if (readLen != PBGZ_DATA_BLOCK_META_SIZE_LENGTH) {
                LOG_ERROR("Failed to read PBGZ data block meta size.");
                return -1;
            }
            uint32_t metaLength = (uint32_t)(*(uint32_t*)pReadBuffer);
            if (metaLength == 0 || metaLength > PBGZ_FILE_READ_BUFFER_LENGTH) {
                LOG_ERROR("Invalid PBGZ data block meta length: %u", metaLength);
                return -1;
            }
            readLen = readFromSource(pReadBuffer, metaLength);
            if (readLen != metaLength) {
                LOG_ERROR("Failed to read PBGZ data block meta data.");
                return -1;
            }
            coder_json blockMetaCoder;
            blockMetaCoder.decoder(pReadBuffer, metaLength, dataBlock.getMetaData());

            readLen = readFromSource(pReadBuffer, PBGZ_DATA_BLOCK_META_CHECKSUM_LENGTH);
            if (readLen != PBGZ_DATA_BLOCK_META_CHECKSUM_LENGTH) {
                LOG_ERROR("Failed to read PBGZ data block meta checksum.");
                return -1;
            }
            dataBlock.setMetaCheckSum(*(uint64_t*)pReadBuffer);

            readLen = readFromSource(pReadBuffer, PBGZ_DATA_BLOCK_DATA_SIZE_LENGTH);
            if (readLen != PBGZ_DATA_BLOCK_DATA_SIZE_LENGTH) {
                LOG_ERROR("Failed to read PBGZ data block data length.");
                return -1;
            }
            uint32_t dataLength = (uint32_t)(*(uint32_t*)pReadBuffer);
            if (dataLength == 0) {
                LOG_ERROR("Data length is zero, invalid data block.");
                return -1;
            }
            dataBlock.setDataLength(dataLength);

            if (dst != nullptr) {
                if (0 != dst->ensureCapacity(dataLength)) {
                    LOG_ERROR("Failed to ensure input block capacity %u", dataLength);
                    return -1;
                }
                dataBlock.setDataPtr(dst->getBuffer());
            }

            readLen = readFromSource(dataBlock.getDataPtr(), dataLength);
            if (readLen != dataLength) {
                LOG_ERROR("Failed to read PBGZ data block data. expect %d, actual %d", dataLength, readLen);
                return -1;
            }

            readLen = readFromSource(pReadBuffer, PBGZ_DATA_BLOCK_CHECKSUM_LENGTH);
            if (readLen != PBGZ_DATA_BLOCK_CHECKSUM_LENGTH) {
                LOG_ERROR("Failed to read PBGZ data block checksum.");
                return -1;
            }
            dataBlock.setDataCheckSum(*(uint64_t*)pReadBuffer);
            lastReadWasData = true;
            return 0;
        }

        if (magic == PBGZ_END_FRAME_MAGIC) {
            uint8_t tail[PBGZ_END_FRAME_SIZE - 4];
            readLen = readFromSource(tail, sizeof(tail));
            if (readLen != sizeof(tail)) {
                LOG_ERROR("Truncated pbgz end frame");
                return -1;
            }
            uint32_t flags = 0;
            uint64_t packageSize = 0, blockCount = 0, reserved = 0;
            memcpy(&flags, tail + 0, 4);
            memcpy(&packageSize, tail + 4, 8);
            memcpy(&blockCount, tail + 12, 8);
            memcpy(&reserved, tail + 20, 8);
            (void)flags;
            (void)packageSize;
            (void)blockCount;
            (void)reserved;
            endFrameSeenMap[currentFileIndex] = true;

            /* Concatenated packages are allowed: a new PBGZ magic may follow the end frame. */
            readLen = readFromSource(pReadBuffer, PBGZ_FILE_MAGIC_LENGTH);
            if (readLen == 0) {
                return 0;
            }
            if (readLen != PBGZ_FILE_MAGIC_LENGTH) {
                LOG_ERROR("Truncated data after pbgz end frame");
                return -1;
            }
            if (memcmp(pReadBuffer, PBGZ_FILE_MAGIC.c_str(), PBGZ_FILE_MAGIC_LENGTH) != 0) {
                LOG_ERROR("Unexpected trailing bytes after pbgz end frame");
                return -1;
            }
            if (0 != initFileHeadAndMeta(true)) {
                LOG_ERROR("Failed to initialize concatenated PBGZ package.");
                return -1;
            }
            continue;
        }

        if (magic == PBGZ_FILE_META_MAGIC) {
            /* Legacy 2.1 files may append an (often empty) dynamic meta block at EOF.
               New stream files carry no trailing dynamic meta and use the end frame. */
            if (getFileHeader().isLegacyV21()) {
                PbgzFileMeta trailingMeta;
                if (0 != readFileMeta(trailingMeta, false)) {
                    LOG_ERROR("Failed to read legacy trailing meta block.");
                    return -1;
                }
                continue;
            }
            LOG_ERROR("Unexpected file meta block inside pbgz stream");
            return -1;
        }

        if (memcmp(pReadBuffer, PBGZ_FILE_MAGIC.c_str(), PBGZ_FILE_MAGIC_LENGTH) == 0) {
            LOG_INFO("Detected a new PBGZ package.");
            if (0 != initFileHeadAndMeta(true)) {
                LOG_ERROR("Failed to initialize file header and meta.");
                return -1;
            }
            continue;
        }

        LOG_ERROR("Unknown pbgz block magic: %X", magic);
        return -1;
    }
}

uint8_t* PbgzFileWriter::getFileWriteBuffer() {
    // Thread-local buffer, freed on thread exit
    thread_local static std::unique_ptr<uint8_t[]> pWriteBuffer;
    
    if (!pWriteBuffer) {
        // Allocate the buffer
        pWriteBuffer = std::make_unique<uint8_t[]>(PBGZ_FILE_READ_BUFFER_LENGTH);
        if (!pWriteBuffer) { // make_unique returns null on failure
            LOG_ERROR("Failed to allocate memory for write buffer.");
        }
    }

    // Return the raw buffer
    return pWriteBuffer.get();
}

int32_t PbgzFileWriter::open(){
    if (ioWriter == nullptr) {
        return -1;
    }
    if (0 != initFileHead()) {
        return -1;
    }
    opened = true;
    return 0;
}

int32_t PbgzFileWriter::close(bool hasTailReference, uint64_t tailReferenceOffset){
    if (!opened || endWritten || ioWriter == nullptr) {
        return ioWriter == nullptr ? -1 : 0;
    }

    PbgzEndFrame frame;
    frame.magic = PBGZ_END_FRAME_MAGIC;
    frame.flags = hasTailReference ? PBGZ_END_FLAG_TAIL_REFE : 0;
    frame.packageSize = bytesWritten + PBGZ_END_FRAME_SIZE;
    frame.blockCount = blocksWritten;
    frame.reserved = hasTailReference ? tailReferenceOffset : 0;

    auto writeChecked = [this](const void* buf, size_t len) -> bool {
        if (len == 0) return true;
        size_t n = ioWriter->writeIO(buf, len);
        if (n != len) {
            if (ioWriter->getWriteError() == 0) ioWriter->latchWriteError(EIO);
            return false;
        }
        bytesWritten += len;
        return true;
    };

    bool ok = true;
    ok = ok && writeChecked(&frame.magic, 4);
    ok = ok && writeChecked(&frame.flags, 4);
    ok = ok && writeChecked(&frame.packageSize, 8);
    ok = ok && writeChecked(&frame.blockCount, 8);
    ok = ok && writeChecked(&frame.reserved, 8);
    if (!ok) {
        return -1;
    }
    endWritten = true;
    return 0;
}

int32_t PbgzFileWriter::initFileHead() {
    if (!ioWriter) {
        LOG_ERROR("IO is not open.");
        return -1;
    }

    bytesWritten = 0;
    blocksWritten = 0;
    endWritten = false;

    auto writeChecked = [this](const void* buf, size_t len) -> bool {
        if (len == 0) return true;
        size_t n = ioWriter->writeIO(buf, len);
        if (n != len) {
            if (ioWriter->getWriteError() == 0) ioWriter->latchWriteError(EIO);
            return false;
        }
        bytesWritten += len;
        return true;
    };

    PbgzFileHeaderExt ext;
    ext.dynamicMetaOffset = 0;
    uint32_t fileHeadExtLength = sizeof(PbgzFileHeaderExt);
    const char* magic = PBGZ_FILE_MAGIC.c_str();

    bool ok = true;
    ok = ok && writeChecked(magic, PBGZ_FILE_MAGIC_LENGTH);
    ok = ok && writeChecked(fileHeader.getVerion(), PBGZ_FILE_VERSION_LENGTH);
    ok = ok && writeChecked(&fileHeadExtLength, sizeof(uint32_t));
    ok = ok && writeChecked(&ext, fileHeadExtLength);
    return ok ? 0 : -1;
}

int32_t PbgzFileWriter::writeFileMeta(PbgzFileMeta& fileMeta){
    if (!ioWriter) {
        LOG_ERROR("IO is not open.");
        return -1;
    }

    if (fileMeta.getMetaData().empty()) {
        return 0;
    }

    coder_json fileMetaCoder;
    std::string fileMetaEncodeStr;
    fileMetaCoder.encoder(fileMeta.getMetaData(), fileMetaEncodeStr);
    uint32_t metaLength = fileMetaEncodeStr.length();
    uint64_t checksum = fileMeta.getMetaChecksum();

    auto writeChecked = [this](const void* buf, size_t len) -> bool {
        if (len == 0) return true;
        size_t n = ioWriter->writeIO(buf, len);
        if (n != len) {
            if (ioWriter->getWriteError() == 0) ioWriter->latchWriteError(EIO);
            return false;
        }
        bytesWritten += len;
        return true;
    };

    bool ok = true;
    ok = ok && writeChecked(&PBGZ_FILE_META_MAGIC, PBGZ_FILE_META_MAGIC_LENGTH);
    ok = ok && writeChecked(&metaLength, PBGZ_FILE_META_SIZE_LENGTH);
    ok = ok && writeChecked(fileMetaEncodeStr.data(), metaLength);
    ok = ok && writeChecked(&checksum, PBGZ_FILE_META_CHECKSUM_LENGTH);
    return ok ? 0 : -1;
}

int32_t PbgzFileWriter::writeBlockData(PbgzDataBlock& dataBlock) {
    if (!ioWriter) {
        LOG_ERROR("IO is not open.");
        return -1;
    }

    coder_json blockMetaCoder;
    std::string blockMetaOut;
    blockMetaCoder.encoder(dataBlock.getMetaData(), blockMetaOut);
    uint32_t dataMetaLength = (uint32_t)blockMetaOut.length();
    uint64_t metaChecksum = dataBlock.getMetaCheckSum();
    uint32_t blockDataLength = dataBlock.getDataLength();
    uint64_t dataChecksum = dataBlock.getDataCheckSum();
    void* pBlockData = dataBlock.getDataPtr();

    auto writeChecked = [this](const void* buf, size_t len) -> bool {
        if (len == 0) return true;
        size_t n = ioWriter->writeIO(buf, len);
        if (n != len) {
            if (ioWriter->getWriteError() == 0) ioWriter->latchWriteError(EIO);
            return false;
        }
        bytesWritten += len;
        return true;
    };

    bool ok = true;
    ok = ok && writeChecked(&PBGZ_DATA_BLOCK_MAGIC, PBGZ_DATA_BLOCK_MAGIC_LENGTH);
    ok = ok && writeChecked(&dataMetaLength, PBGZ_DATA_BLOCK_META_SIZE_LENGTH);
    ok = ok && writeChecked(blockMetaOut.data(), dataMetaLength);
    ok = ok && writeChecked(&metaChecksum, PBGZ_DATA_BLOCK_META_CHECKSUM_LENGTH);
    ok = ok && writeChecked(&blockDataLength, PBGZ_DATA_BLOCK_DATA_SIZE_LENGTH);
    if (pBlockData && blockDataLength > 0) {
        ok = ok && writeChecked(pBlockData, blockDataLength);
    }
    ok = ok && writeChecked(&dataChecksum, PBGZ_DATA_BLOCK_CHECKSUM_LENGTH);
    if (ok) {
        ++blocksWritten;
    }
    return ok ? 0 : -1;
}
