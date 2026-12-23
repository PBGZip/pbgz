/*
 * index_actuator.h - Index actuator header file
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <json/json.h>
#include <memory>
#include <vector>

#include "actuator.h"
#include "coder/coder_io.h"
#include "coder/coder.h"
#include "coder/coder_bwt_cm.h"

class IndexActuator : public Actuator {
public:
    IndexActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr);

    virtual ~IndexActuator();

    /* Block types that carry RNAME/POS and can be indexed. */
    static bool supports(BlockType type) {
        /* BAM block content is SAM text, so it can be indexed too */
        return type == SAM || type == SAM_GZIP || type == BAM;
    }

    virtual int32_t initial() override;

    virtual int32_t process() override;

private:
    int32_t parseHeader(Json::Value& meta);

    int32_t initDecoders(const Json::Value& streams, int32_t& readOffset);

    int32_t skipUnneededFields(const Json::Value& streams, int32_t& readOffset);

    int32_t decodeAndBuildIndex(uint32_t lineNum);

    int32_t decodeBamColumn(const Json::Value& sm, const std::string& name,
                            const uint8_t* payload, uint32_t dst, uint32_t src,
                            std::vector<uint8_t>& raw);
    int32_t decodeBamAndBuildIndex(const Json::Value& bamMeta);
    int32_t decodeBamBinaryAndBuildIndex(const Json::Value& streamsMeta);
    int32_t buildIndexFromArrays(const std::vector<uint16_t>& flags,
                                 const std::vector<uint16_t>& chrs,
                                 const std::vector<uint32_t>& mapPos,
                                 const std::vector<uint32_t>& refSpans,
                                 bool haveCigar);

    int64_t headEndLine;

    // Decoder objects (the coder is taken from each stream's meta)
    std::shared_ptr<coder_io> flagIo, chrIo, posIo, cigarIo;
    std::shared_ptr<coder> flagDecoder;
    std::shared_ptr<coder> chrDecoder;
    std::shared_ptr<coder> posDecoder;
    std::shared_ptr<coder> cigarDecoder;
    uint32_t cigarLineCap = 0;

    /* FLAG/POS are either fixed-width numbers or text lines. */
    bool flagStringMode = false;
    bool posStringMode = false;
    bool posDeltaMode = false;

    /* POS delta baseline, reset when RNAME changes (mirrors compressPosFieldDelta). */
    int64_t posDeltaPrev = 0;
    uint16_t posLastChr = 0xFFFF;

    // For sorting validation
    struct SortKey {
        uint16_t chrIndex;
        uint32_t mapPos;

        bool operator<(const SortKey& other) const {
            if (chrIndex != other.chrIndex) {
                return chrIndex < other.chrIndex;
            }
            return mapPos < other.mapPos;
        }
    };

    std::vector<SortKey> sortKeys;
};
