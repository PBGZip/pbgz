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
    PbgzBlockWriter* pbgzWriter = dynamic_cast<PbgzBlockWriter*>(blockWriter);
    if (pbgzWriter != nullptr) {
        if (pbgzWriter->finish() != 0) {
            LOG_ERROR("Failed to write pbgz stream end frame.");
        }
    }
}

void CodecEngine::writeOneBlock(BlockWriter* blockWriter, RoughIOBlock* outBlockPtr) {
    setDataBlockPosition(outBlockPtr->getBlockId());
    return PbgzEngine::writeOneBlock(blockWriter, outBlockPtr);
}
