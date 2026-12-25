/*
 * pbgz_file.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <string>
#include <json/json.h>

#include "pbgz_types.h"

/// @brief PBGZ block type
typedef enum {
    INVALID = 0,  // unknown
    FILE_HEADER =  1, // File header information
    FILE_META = 2,    // File meta information
    FILE_DATA = 3,    // File data
}PbgzBlockType;

const std::string PBGZ_FILE_MAGIC = "PBGZ"; // Magic value for PBGZ file format
const uint32_t PBGZ_FILE_META_MAGIC = 0x000000EB; // Magic value for PBGZ file meta information
const uint32_t PBGZ_DATA_BLOCK_MAGIC = 0x000000DB; // Magic value for PBGZ file meta information
const uint32_t PBGZ_END_FRAME_MAGIC = 0x000000EE; // Magic value for the stream end frame


/// @brief File type in PBGZ file format
typedef enum {
    BINARY_FILE = 0, // Binary file
    FASTQ_FILE = 1,  // FASTQ format file
} FileFormat;

const uint32_t PBGZ_FILE_MAGIC_LENGTH = 4; // Length of PBGZ file magic value
const uint32_t PBGZ_FILE_VERSION_LENGTH = 3; // Length of file version number

const uint32_t PBGZ_FILE_META_MAGIC_LENGTH = 4; // Length of PBGZ file meta magic value
const uint32_t PBGZ_FILE_META_SIZE_LENGTH = 4; // Length of PBGZ file meta information length
const uint32_t PBGZ_FILE_META_CHECKSUM_LENGTH = 8; // Length of PBGZ data block magic value

const uint32_t PBGZ_DATA_BLOCK_MAGIC_LENGTH = 4; // Length of PBGZ data block magic value
const uint32_t PBGZ_DATA_BLOCK_META_SIZE_LENGTH = 4; // Length of PBGZ data block meta information length
const uint32_t PBGZ_DATA_BLOCK_DATA_SIZE_LENGTH = 4;  // Length of PBGZ data block data length
const uint32_t PBGZ_DATA_BLOCK_META_CHECKSUM_LENGTH = 8; // Length of PBGZ data block meta information checksum
const uint32_t PBGZ_DATA_BLOCK_CHECKSUM_LENGTH = 8; // Length of PBGZ data block checksum

class PbgzFileHeaderExt {
public:
    PbgzFileHeaderExt(){
        dynamicMetaOffset = 0;
    }

public:
    uint64_t dynamicMetaOffset;
};

/// @brief PBGZ file header
class PbgzFileHeader {
public:
    /**
     * @brief Get the version string of the file header.
     */
    std::string getVersionStr();

    /**
     * @brief Get the block type of the file header.
     */
    PbgzBlockType getBlockType() const {
        return blockType;
    }

    void setBlockType(PbgzBlockType type) {
        blockType = type;
    }

    uint8_t* getVerion() {
        return version;
    }

    const uint8_t* getVersion() const {
        return version;
    }

    uint8_t getMajorVersion() const { return version[0]; }
    uint8_t getMinorVersion() const { return version[1]; }
    uint8_t getPatchVersion() const { return version[2]; }

    /* PBGZ 2.1 FASTQ archives only carry base metadata and end at plain EOF. */
    bool isLegacyV21() const { return version[0] == 2 && version[1] <= 1; }

    void setVersion(uint8_t* buffer, uint32_t size) {
        if (size != PBGZ_FILE_VERSION_LENGTH) {
            return;
        }
        memcpy(version, buffer, size);
    }

    PbgzFileHeader() : blockType(FILE_HEADER) {
        version[0] = PBGZ_VERSION_MAJOR;
        version[1] = PBGZ_VERSION_MINOR;
        version[2] = PBGZ_VERSION_PATCH;
    }

    uint64_t getDynamicMetaOffset() {
        return pbgzHeaderExt.dynamicMetaOffset;
    }

    void setDynamicMetaOffset(uint64_t offset) {
        pbgzHeaderExt.dynamicMetaOffset = offset;
    }

    PbgzFileHeaderExt& getFileHeaderExt() {
        return pbgzHeaderExt;
    }

private:
    PbgzBlockType blockType;  // Block type
    uint8_t version[3];  // Version number
    PbgzFileHeaderExt pbgzHeaderExt;
};

typedef enum {  
    BASE_FILE_META = 0,     // Base file meta infomatiom
    DYNAMIC_FILE_META = 1,  // Dynamic file meta infomatiom (legacy only)
}FileMetaType;

/* Fixed-size sequential trailer written at the end of every new-format package. */
struct PbgzEndFrame {
    uint32_t magic = PBGZ_END_FRAME_MAGIC;
    uint32_t flags = 0;
    uint64_t packageSize = 0;   /* bytes from package start through this frame */
    uint64_t blockCount = 0;    /* number of data blocks in the package */
    uint64_t reserved = 0;
};
const uint32_t PBGZ_END_FRAME_SIZE = 32;
/* End-frame flags: reference blocks were packed after the data (file output). */
const uint32_t PBGZ_END_FLAG_TAIL_REFE = 0x00000001u;


/// @brief PBGZ file meta information
class PbgzFileMeta {
public:
    /// @brief Get the meta data checksum.
    uint64_t getMetaChecksum() const{
        return metaChecksum;
    }

    void setMetaChecksum(uint64_t checksum) {
        metaChecksum = checksum;
    }

    Json::Value& getMetaData() {
        return metaData;
    }

    Json::Value& getMetaData(const std::string& key) {
        return metaData[key];
    }

    void setMetaData(const std::string &key, const Json::Value& value) {
        metaData[key] = value;
    }

    PbgzBlockType getBlockType() const {
        return blockType;   
    }

    void setBlockType(PbgzBlockType type) {
        blockType = type;
    }
 
    PbgzFileMeta():blockType(FILE_META) {
        metaData.clear();
        metaChecksum = 0;
    }
    
    virtual ~PbgzFileMeta() {
        metaData.clear();
    }

    void setMetaType(FileMetaType type) {
        metaType = type;
    }

    FileMetaType getMetaType() {
        return metaType;
    }

private:
    PbgzBlockType blockType;   // Block type
    FileMetaType metaType;     // File Meta Type
    Json::Value metaData; // Meta information in JSON format
    uint64_t metaChecksum; // Checksum for meta data
};


/// @brief  Pbgz file block data
class PbgzDataBlock {
public:
    PbgzBlockType getBlockType() {
        return blockType;
    }

    void setBlockType(PbgzBlockType type) {
        blockType = type;
    }

    Json::Value& getMetaData() {
        return dataMetaInfo;
    }

    Json::Value& getMetaData(const std::string &key) {
        return dataMetaInfo[key];
    }

    void setMetaData(const Json::Value& value) {
        dataMetaInfo = value;
    }

    void setMetaData(const std::string& key, const Json::Value& value) {
        dataMetaInfo[key] = value;
    }

    uint32_t getDataLength() {
        return blockDataLength;
    }

    void setDataLength(uint32_t length) {
        blockDataLength = length;
    }

    uint8_t* getDataPtr() {
        return pBlockData;
    }

    void setDataPtr(uint8_t* dataPtr) {
        pBlockData = dataPtr;
    }

    int32_t setBlockData(uint8_t* data, uint32_t length);

    PbgzDataBlock():blockType(FILE_DATA), blockDataLength(0), pBlockData(nullptr){
        dataMetaInfo.clear();
        metaChecksum = 0;
        dataBlockChecksum = 0; 
    }

    virtual ~PbgzDataBlock() {
        dataMetaInfo.clear();
        // External address, cannot be freed here
        pBlockData = nullptr;
        
    }

    void calcChecksum();

    void setMetaCheckSum(uint64_t checkSum) {
        metaChecksum = checkSum;
    }

    void setDataCheckSum(uint64_t checkSum) {
        dataBlockChecksum = checkSum;
    }

    uint64_t getMetaCheckSum() {
        return metaChecksum;
    }

    uint64_t getDataCheckSum() {
        return dataBlockChecksum;
    }

    int32_t verifyCheckSum(bool verifyContainer = true);

private:
    PbgzBlockType blockType;       // block type
    Json::Value dataMetaInfo;      // block meta infomation
    uint64_t metaChecksum;         // Checksum for meta data
    uint32_t blockDataLength;      // block Data length
    uint8_t *pBlockData;           // block data 
    uint64_t dataBlockChecksum;    // block data checksum
};
