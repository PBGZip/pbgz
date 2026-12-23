/*
 * checksum.h - checksum algorithms and metadata markers for pbgz
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <stddef.h>
#include <stdint.h>

#include <memory>
#include <string>

#include <json/json.h>

/*
 * Checksum algorithm recorded in metadata.  Files written before the marker
 * existed (or files marked "md5") are verified with MD5; new files use
 * FarmHash's portable 128-bit Fingerprint128.
 */
enum class ChecksumType {
    MD5 = 0,
    FarmHash128 = 1,
};

/*
 * The marker sits in every block header, so its key and value are short:
 *   {"hm":"f", ...}  FarmHash128, {"hm":"m", ...}  MD5
 * Files written before the marker existed carry no "hm" (only {"md5":"..."})
 * and are verified with MD5.
 */
constexpr const char* kChecksumMethodKey = "hm";

/* Human-readable name for logs and error messages. */
const char* checksumTypeName(ChecksumType type);

/* Short on-disk tag: "f" for FarmHash128, "m" for MD5. */
const char* checksumTypeTag(ChecksumType type);

/* "f" selects FarmHash128; anything else (including absent) selects MD5. */
ChecksumType checksumTypeFromName(const std::string& name);

/* Hex string: 32 chars for both MD5 and FarmHash128. */
std::string checksumHex(ChecksumType type, const uint8_t* data, size_t len);

inline std::string checksumHex(ChecksumType type, const std::string& data) {
    return checksumHex(type, reinterpret_cast<const uint8_t*>(data.data()), data.size());
}

/*
 * Incremental checksum for streaming inputs.  MD5 uses the existing
 * incremental implementation; FarmHash128 streams FarmHash's Fingerprint128
 * (CityHash128) with a bounded buffer, so large reference files never need to
 * be resident in memory.  Fingerprint128 encodes the total input length in its
 * state, so FarmHash128 callers must pass the exact total length up front.
 */
class ChecksumStream {
public:
    explicit ChecksumStream(ChecksumType type, uint64_t totalLen = 0);
    ~ChecksumStream();

    void update(const uint8_t* data, size_t len);

    std::string finish();

    /* Bytes fed so far (the length mixed into Fingerprint128). */
    uint64_t size() const;

private:
    ChecksumType type;
    struct Impl;
    std::unique_ptr<Impl> impl;
};

/*
 * Block metadata: new files carry {"hm":"f","hash":"..."};
 * old files carry only {"md5":"..."} and no marker, and stay on MD5.
 */
void setChecksumMeta(Json::Value& meta, ChecksumType type, const std::string& value);

/* Returns the expected value; type is set to the algorithm selected by the marker. */
std::string getChecksumMeta(const Json::Value& meta, ChecksumType& type);
