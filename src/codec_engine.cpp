/*
 * codec_engine.cpp - Cpp file for pbgz project
 * Copyright (C) 2025 PBGZip
 * 
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include "codec_engine.h"
#include "log/logger.h"
#include "utils/memory_util.h"
#include "block_wrapper.h"
#include "binary_actuator.h"
#ifdef __SSE4_2__ 
#endif

CodecEngine::~CodecEngine() {
    MemoryUtil::safeDeleteClass(pRefGene);
}


void CodecEngine::writeFilePostProc(BlockWriter* blockWriter) {
    PbgzBlockWriter* pbgzWriter =  dynamic_cast<PbgzBlockWriter*>(blockWriter);
    if (pbgzWriter != nullptr) {
        {
            std::lock_guard<std::mutex> lock(dynamicFileMetaMutex);
            if (dynamicFileMeta.getMetaData().empty()) {
                return;
            }
            pbgzWriter->updateHeadExt();
            pbgzWriter->setDynamicFileMeta(dynamicFileMeta);
            pbgzWriter->writeDynamicFileMeta();
        }
        resetReferenceOffset();
    }
    return;
}

void CodecEngine::writeOneBlock(BlockWriter* blockWriter, RoughIOBlock* outBlockPtr) {
    setDataBlockPosition(outBlockPtr->getBlockId());
    return PbgzEngine::writeOneBlock(blockWriter, outBlockPtr);
}

void CodecEngine::writeBlockPreProc(BlockWriter*, RoughIOBlock* outBlockPtr) {
    if (outBlockPtr->getBlockType() == REFERENCE) {
        /* Must run on the writer thread after blockId sorting and before writeBlock,
           so refe.offset reflects blocks already on disk. */
        SeekableWriter* fileWriter =  dynamic_cast<SeekableWriter*>(ioWriter);
        if (fileWriter != nullptr) {
            updateReferenceOffset(fileWriter->getCurrentPos());
        }
    }
    return;
}

void CodecEngine::updateReferenceOffset(int64_t offset) {
    std::lock_guard<std::mutex> lock(dynamicFileMetaMutex);
    if (refeOffsetFLag) {
        return;
    }
    LOG_DEBUG("Reference offset is %ld", offset);
    refeOffsetFLag = true;
    dynamicFileMeta.getMetaData("refe")["offset"] = offset;
    return;
}

void CodecEngine::resetReferenceOffset() {
    std::lock_guard<std::mutex> lock(dynamicFileMetaMutex);
    refeOffsetFLag = false;
}
