/*
 * bam_raw_actuator.h - BAM raw-record binary fallback codec.
 *
 * The generic BinaryCodecActuator stays format-agnostic.  This actuator is the
 * BAM-specific wrapper used when a structured BAM block falls back to binary:
 * it reorders the raw record stream into homogeneous sections before the
 * generic FC/BWT coder and restores it on decompression.
 * Copyright (C) 2025 PBGZip
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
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
