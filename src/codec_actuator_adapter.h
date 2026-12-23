/*
 * codec_actuator_adapter.h - Head file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

class PbgzEngine;

#include "actuator.h"
#include "binary_actuator.h"
#include "bam_raw_actuator.h"
#include "fastq_actuator.h"
#include "sam_actuator.h"
#include "bam_actuator.h"
#include "utils/memory_util.h"

class BinaryCompressActuator : public Actuator {
public:
    BinaryCompressActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr) : Actuator(inPtr, outPtr, engine) {
        codecActuator = nullptr;
    }

    virtual ~BinaryCompressActuator() {
        MemoryUtil::safeDeleteClass(codecActuator);
    }

    int32_t process() override {
        if (codecActuator != nullptr) {
            return codecActuator->compress();
        }

        return -1;
    }

    int32_t initial() override {
        codecActuator = MemoryUtil::safeNewClass<BinaryCodecActuator>(inBlockPtr, outBlockPtr, pbgzEngine);
        if (codecActuator == nullptr) {
            return -1;
        }
        return 0;
    }

    BinaryCodecActuator* getCodecActuator() {
        return codecActuator;
    }

    const coder_err_sink& ioError() const override {
        return codecActuator != nullptr ? codecActuator->ioError() : Actuator::ioError();
    }

protected:
    BinaryCodecActuator* codecActuator;
};


class BinaryDecompressActuator : public Actuator {
public:
    BinaryDecompressActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr) : Actuator(inPtr, outPtr, engine) {
        codecActuator = nullptr;
    }

    virtual ~BinaryDecompressActuator() {
        MemoryUtil::safeDeleteClass(codecActuator);
    }

    int32_t process() override {
        if (codecActuator != nullptr) {
            return codecActuator->decompress();
        }

        return -1;
    }

    int32_t initial() override {
        codecActuator = MemoryUtil::safeNewClass<BinaryCodecActuator>(inBlockPtr, outBlockPtr, pbgzEngine);
        if (codecActuator == nullptr) {
            return -1;
        }
        return 0;
    }

    BinaryCodecActuator* getCodecActuator() {
        return codecActuator;
    }

    const coder_err_sink& ioError() const override {
        return codecActuator != nullptr ? codecActuator->ioError() : Actuator::ioError();
    }

protected:
    BinaryCodecActuator* codecActuator;
};

/* BAM-specific wrapper around the generic binary codec.  Keeps BAM record
   knowledge out of BinaryCodecActuator while preserving the BINARY block type
   and archive metadata so older archives decode through the generic path. */
class BamRawBinaryCompressActuator : public Actuator {
public:
    BamRawBinaryCompressActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr) : Actuator(inPtr, outPtr, engine) {
        codecActuator = nullptr;
    }

    virtual ~BamRawBinaryCompressActuator() {
        MemoryUtil::safeDeleteClass(codecActuator);
    }

    int32_t process() override {
        if (codecActuator != nullptr) {
            return codecActuator->compress();
        }

        return -1;
    }

    int32_t initial() override {
        codecActuator = MemoryUtil::safeNewClass<BamRawBinaryCodecActuator>(inBlockPtr, outBlockPtr, pbgzEngine);
        if (codecActuator == nullptr) {
            return -1;
        }
        return 0;
    }

    BamRawBinaryCodecActuator* getCodecActuator() {
        return codecActuator;
    }

    const coder_err_sink& ioError() const override {
        return codecActuator != nullptr ? codecActuator->ioError() : Actuator::ioError();
    }

protected:
    BamRawBinaryCodecActuator* codecActuator;
};

class BamRawBinaryDecompressActuator : public Actuator {
public:
    BamRawBinaryDecompressActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr) : Actuator(inPtr, outPtr, engine) {
        codecActuator = nullptr;
    }

    virtual ~BamRawBinaryDecompressActuator() {
        MemoryUtil::safeDeleteClass(codecActuator);
    }

    int32_t process() override {
        if (codecActuator != nullptr) {
            return codecActuator->decompress();
        }

        return -1;
    }

    int32_t initial() override {
        codecActuator = MemoryUtil::safeNewClass<BamRawBinaryCodecActuator>(inBlockPtr, outBlockPtr, pbgzEngine);
        if (codecActuator == nullptr) {
            return -1;
        }
        return 0;
    }

    BamRawBinaryCodecActuator* getCodecActuator() {
        return codecActuator;
    }

    const coder_err_sink& ioError() const override {
        return codecActuator != nullptr ? codecActuator->ioError() : Actuator::ioError();
    }

protected:
    BamRawBinaryCodecActuator* codecActuator;
};

template <typename T>
class CompressActuator : public Actuator {
public:
    CompressActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine, Reference* pRef) : Actuator(inPtr, outPtr, engine) {
        pReference = pRef;
        codecActuator = nullptr;
    }

    virtual ~CompressActuator() {
        MemoryUtil::safeDeleteClass(codecActuator);
    }

    int32_t process() override {
        if (codecActuator != nullptr) {
            return codecActuator->compress();
        }

        return -1;
    }

    int32_t initial() override {
        codecActuator = MemoryUtil::safeNewClass<T>(inBlockPtr, outBlockPtr, pbgzEngine, pReference);
        if (codecActuator == nullptr) {
            return -1;
        }

        return 0;
    }

    T* getCodecActuator() {
        return codecActuator;
    }

    const coder_err_sink& ioError() const override {
        return codecActuator != nullptr ? codecActuator->ioError() : Actuator::ioError();
    }

protected:
    T* codecActuator;
    Reference* pReference;
};


template <typename T>
class DecompressActuator : public Actuator {
public:
    DecompressActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine, Reference* pRef) : Actuator(inPtr, outPtr, engine) {
        pReference = pRef;
        codecActuator = nullptr;
    }

    virtual ~DecompressActuator() {
        MemoryUtil::safeDeleteClass(codecActuator);
    }

    int32_t process() override {
        if (codecActuator != nullptr) {
            return codecActuator->decompress();
        }

        return -1;
    }

    int32_t initial() override {
        codecActuator = MemoryUtil::safeNewClass<T>(inBlockPtr, outBlockPtr, pbgzEngine, pReference);
        if (codecActuator == nullptr) {
            return -1;
        }
        return 0;
    }

    T* getCodecActuator() {
        return codecActuator;
    }

    const coder_err_sink& ioError() const override {
        return codecActuator != nullptr ? codecActuator->ioError() : Actuator::ioError();
    }

protected:
    T* codecActuator;
    Reference* pReference;
};

using FastqCompressActuator = CompressActuator<FastqCodecActuator>;
using FastqDecompressActuator = DecompressActuator<FastqCodecActuator>;


using SamCompressActuator = CompressActuator<SamCodecActuator>;
using BamCompressActuator = CompressActuator<BamCodecActuator>;
using SamDecompressActuator = DecompressActuator<SamCodecActuator>;
using BamDecompressActuator = DecompressActuator<BamCodecActuator>;
