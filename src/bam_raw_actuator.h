/*
 * bam_raw_actuator.h - BAM raw-record binary fallback codec.
 *
 * The generic BinaryCodecActuator stays format-agnostic.  This actuator is the
 * BAM-specific wrapper used when a structured BAM block falls back to binary:
 * it reorders the raw record stream into homogeneous sections before the
 * generic FC/BWT coder and restores it on decompression.
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include "codec_actuator.h"

class BamRawBinaryCodecActuator : public CodecActuator {
public:
    BamRawBinaryCodecActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr,
                              PbgzEngine* engine = nullptr)
        : CodecActuator(inPtr, outPtr, engine) {}
    virtual ~BamRawBinaryCodecActuator() override {}

    int32_t compress() override;
    int32_t decompress() override;

    /* Helper-thread trials must not mutate the shared input block's type. */
    void setUpdateInputBlockType(bool update) { updateInputBlockType_ = update; }

    /* True when a binary block's codec meta carries the BAM record transform.
       If decoded is non-null it receives the already-decoded block meta. */
    static bool blockHasBamXform(RoughIOBlock* block, Json::Value* decoded = nullptr);

private:
    bool updateInputBlockType_ = true;
};
