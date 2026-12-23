/*
 * codec_engine.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 * 
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */
 
#pragma once

#include <stdint.h>

#include "io_block.h"
#include "pbgz_types.h"
#include "reference.h"
#include "block_wrapper.h"
#include "actuator.h"
#include "pbgz_engine.h"
#include "utils/path_util.h"
#include "pbgz_manager.h"

class CodecEngine : public PbgzEngine {
public:
    CodecEngine(const PbgzParameter& para) : PbgzEngine(para) {
        pRefGene = nullptr;
        refeOffsetFLag = false;
        blockCount = 0;
    }

    virtual ~CodecEngine();

protected:

    void updateReferenceOffset(int64_t offset);

    void resetReferenceOffset();

    virtual void setDataBlockPosition(uint32_t) {
        return;
    }

    virtual void printHeadInfo() override {
        PbgzManager::getInstance().printHeadInfo(parameter);
    }

    virtual void fileDecisionProc(RoughIOBlock* firstBlock) override {
        PbgzManager::getInstance().printFileType(firstBlock->getBlockType());
    }

    virtual Actuator* actuatorPreProc(Actuator* actuator, RoughIOBlock*, RoughIOBlock*) {
        return actuator;
    }

    virtual int32_t engineStartAfterProc() {
        if (parameter.isRemoveOriginFile) {
            PathUtil::removeFile(parameter.inputFile);
        }

        return 0;
    }

    virtual void updateInputStatics(RoughIOBlock* inBlockPtr) override {
        /* Raw-record blocks are counted by the render worker instead (see bamRenderRawBlockToText). */
        if (inBlockPtr->isRawBam()) {
            return;
        }
        PbgzManager::getInstance().updateReadDataLen(inBlockPtr);
    }

    virtual void updateOutputStatics(RoughIOBlock* outBlockPtr) override {
        PbgzManager::getInstance().updateWriteDataLen(outBlockPtr);
    }

    virtual void writeFilePostProc(BlockWriter* blockWriter) override;

    virtual void writeOneBlock(BlockWriter* blockWriter, RoughIOBlock* outblockPtr) override;

    virtual void writeBlockPreProc(BlockWriter*, RoughIOBlock* outblockPtr) override;

protected:
    Reference* pRefGene;
    PbgzFileMeta baseFileMeta;
    PbgzFileMeta dynamicFileMeta;
    // Guards dynamicFileMeta: writer and tail threads modify it concurrently.
    std::mutex dynamicFileMetaMutex;
    bool refeOffsetFLag;

    virtual Reference* getReference() override { return pRefGene; }
};
