/*
 * pbgz_file.cpp - cpp file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */


#include "pbgz_file.h"
#include "log/logger.h"
#include "farmhash/src/farmhash.h"

std::string PbgzFileHeader::getVersionStr() {
    // Convert version array [major, minor, patch] to "x.x.x".
    if (version[0] == '\0') {
        return "Unknown Version";
    }
    char buffer[12];
    snprintf(buffer, sizeof(buffer), "%d.%d.%d", version[0], version[1], version[2]);
    return std::string(buffer);
}

int32_t PbgzDataBlock::setBlockData(uint8_t* data, uint32_t length) {
    if (data == nullptr) {
        return -1;
    }
    pBlockData = data;
    blockDataLength = length;
    return 0;
}

void PbgzDataBlock::calcChecksum() {
    /* Fingerprint64 is portable; files written on x86 and ARM agree. */
    dataBlockChecksum = util::Fingerprint64((char*)pBlockData, (size_t)blockDataLength);
    Json::StreamWriterBuilder writer;
    std::string jsonStr = Json::writeString(writer, dataMetaInfo);
    metaChecksum = util::Fingerprint64(jsonStr);
}

int32_t PbgzDataBlock::verifyCheckSum(bool verifyContainer) {
    /*
     * Legacy files carry util::Hash64() container checksums, whose value
     * depends on the CPU-specific FarmHash variant, so they cannot be checked
     * across architectures.  The caller disables this check for such files;
     * their content still goes through the MD5 checksum in the block meta.
     */
    if (!verifyContainer) {
        return 0;
    }

    if (blockDataLength > 0 && dataBlockChecksum != 0) {
        if (dataBlockChecksum !=
            util::Fingerprint64((char*)pBlockData, (size_t)blockDataLength)) {
            LOG_ERROR("Data checksum verify failed.");
            return -1;
        }
    }

    if (metaChecksum != 0) {
        Json::StreamWriterBuilder writer;
        std::string jsonStr = Json::writeString(writer, dataMetaInfo);
        if (metaChecksum != util::Fingerprint64(jsonStr)) {
            LOG_ERROR("Meta checksum verify failed.");
            return -1;
        }
    }

    return 0;
}
