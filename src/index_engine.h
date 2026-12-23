/*
 * index_engine.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include "pbgz_types.h"
#include "pbgz_engine.h"

class IndexEngine : public PbgzEngine {
public:
    IndexEngine(const PbgzParameter& para) : PbgzEngine(para) {
    }

    virtual ~IndexEngine();

    bool isBamArchive() const { return archiveIsBam; }

protected:
    virtual BlockReader* createBlockReader() override;

    virtual BlockWriter* createBlockWriter() override;

    virtual void releaseBlockReader(BlockReader* &blockReader) override;

    virtual void releaseBlockWriter(BlockWriter* &blockWriter) override;

    virtual Actuator* createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) override;

    virtual void readBlockPreProc(BlockReader* blockReader) override;

    virtual BlockIntake intakeBlock(BlockReader* blockReader, RoughIOBlock* blockPtr) override;

    virtual int32_t startEnginePreProc() override;

    virtual int32_t startEnginePostProc() override;

    virtual void writeOneBlock(BlockWriter* blockWriter, RoughIOBlock* outblockPtr) override;

    /* POS delta streams written by coder_arith need the file-level prior, exactly as the
       decompression path does. */
    AuxPayloadPtr getPosPrior() override { return posPriorBlob; }

private:
    bool archiveIsBam = false;
    bool archiveIsFastq = false;
    bool streamingIndex = false;
    std::map<uint32_t, int64_t> blockFileOffset;

    std::shared_ptr<const std::vector<uint8_t>> posPriorBlob;

    /* Start offset of the current block in the source file; reader-thread only. */
    int64_t pendingBlockOffset = 0;
};
