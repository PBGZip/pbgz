/*
 * binary_actuator.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include "codec_actuator.h"

class BinaryCodecActuator : public CodecActuator {
public:
    BinaryCodecActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr): CodecActuator(inPtr, outPtr, engine) {}
    virtual ~BinaryCodecActuator() {}
    int32_t decompress() override ;
    int32_t compress() override ;
};
