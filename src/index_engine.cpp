/*
 * index_engine.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <cstdio>
#include <tuple>

#include "index_engine.h"
#include "index_actuator.h"
#include "block_wrapper.h"
#include "pbgz_index.h"
#include "utils/memory_util.h"
#include "log/logger.h"

IndexEngine::~IndexEngine() {
}

BlockReader* IndexEngine::createBlockReader() {
    PbgzBlockReader* pbgzReader = MemoryUtil::safeNewClass<PbgzBlockReader>(ioReader);
    if (pbgzReader == nullptr) {
        LOG_ERROR("Failed to create block reader.");
        return nullptr;
    }
    if (0 != pbgzReader->init()) {
        LOG_ERROR("Block reader init fail.");
        MemoryUtil::safeDeleteClass(pbgzReader);
        return nullptr;
    }

    const Json::Value& baseMeta = pbgzReader->getBaseFileMeta().getMetaData();
    auto isBamMeta = [](const Json::Value& v) {
        return v.isMember("srcFileType") &&
               v["srcFileType"].asUInt() == (uint32_t)BAM;
    };
    auto isFastqMeta = [](const Json::Value& v) {
        return v.isMember("srcFileType") &&
               BlockUtil::isFastqBlock((BlockType)v["srcFileType"].asUInt());
    };
    archiveIsBam = isBamMeta(baseMeta);
    archiveIsFastq = isFastqMeta(baseMeta);
    if (archiveIsFastq) {
        fprintf(stderr, "The index command is only valid for SAM/BAM pbgz files.\n");
        MemoryUtil::safeDeleteClass(pbgzReader);
        return nullptr;
    }

    /* coder_arith POS delta streams start from the prior stored in base file meta. */
    if (baseMeta.isMember("pos_prior")) {
        const std::string& hex = baseMeta["pos_prior"].asString();
        auto nib = [](char ch) -> int {
            if (ch >= '0' && ch <= '9') return ch - '0';
            if (ch >= 'a' && ch <= 'f') return ch - 'a' + 10;
            if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10;
            return -1;
        };
        std::vector<uint8_t> prior;
        prior.reserve(hex.size() / 2);
        bool ok = (hex.size() % 2 == 0);
        for (size_t i = 0; ok && i + 1 < hex.size(); i += 2) {
            const int hi = nib(hex[i]);
            const int lo = nib(hex[i + 1]);
            if (hi < 0 || lo < 0) {
                ok = false;
                break;
            }
            prior.push_back((uint8_t)((hi << 4) | lo));
        }
        if (ok && !prior.empty()) {
            posPriorBlob = std::make_shared<const std::vector<uint8_t>>(std::move(prior));
        }
    }
    return pbgzReader;
}

BlockWriter* IndexEngine::createBlockWriter() {
    BlockWriter* blockWriter = BlockFactory::createBlockWriter(ioWriter);
    if (blockWriter == nullptr) {
        LOG_ERROR("Failed to create block writer.");
        return nullptr;
    }
    return blockWriter;
}

void IndexEngine::releaseBlockReader(BlockReader* &blockReader) {
    MemoryUtil::safeDeleteClass(blockReader);
}

void IndexEngine::releaseBlockWriter(BlockWriter* &blockWriter) {
    MemoryUtil::safeDeleteClass(blockWriter);
    if (streamingIndex) {
        SamIndex::getInstance().clear();
        streamingIndex = false;
    }
}

Actuator* IndexEngine::createActuator(RoughIOBlock* inBlockPtr, RoughIOBlock* outBlockPtr) {
    IndexActuator* indexActuator = MemoryUtil::safeNewClass<IndexActuator>(inBlockPtr, outBlockPtr, this);
    if (indexActuator == nullptr) {
        LOG_ERROR("Failed to create IndexActuator.");
        return nullptr;
    }
    if (indexActuator->initial() != 0) {
        LOG_ERROR("IndexActuator initial failed.");
        MemoryUtil::safeDeleteClass(indexActuator);
        return nullptr;
    }
    return indexActuator;
}


void IndexEngine::readBlockPreProc(BlockReader* /*blockReader*/) {
    SeekableReader* fileReader = dynamic_cast<SeekableReader*>(ioReader);
    pendingBlockOffset = (fileReader != nullptr) ? fileReader->getCurrentPos() : 0;
}

PbgzEngine::BlockIntake IndexEngine::intakeBlock(BlockReader* /*blockReader*/, RoughIOBlock* blockPtr) {
    const BlockType type = blockPtr->getBlockType();
    if (archiveIsFastq || BlockUtil::isFastqBlock(type)) {
        fprintf(stderr, "The index command is only valid for SAM/BAM pbgz files.\n");
        return BlockIntake::ABORT;
    }
    if (!IndexActuator::supports(type) && !(archiveIsBam && type == BINARY)) {
        fprintf(stderr, "The index command is only valid for SAM/BAM pbgz files.\n");
        return BlockIntake::ABORT;
    }

    if (pendingBlockOffset != 0) {
        BlockPosition::getInstance().setBlockPosition(blockPtr->getBlockId(), pendingBlockOffset);
    }

    return BlockIntake::DISPATCH;
}

int32_t IndexEngine::startEnginePreProc() {
    SamIndex::getInstance().clearStats();
    streamingIndex = true;
    SamIndex::getInstance().beginBuild();
    return 0;
}

void IndexEngine::writeOneBlock(BlockWriter* blockWriter, RoughIOBlock* outblockPtr) {
    if (streamingIndex && outblockPtr != nullptr) {
        const uint32_t blockId = (uint32_t)outblockPtr->getBlockId();
        const std::vector<BlockIndexRow> rows =
            SamIndex::getInstance().takeBlockIndex(blockId);
        std::string text;
        text.reserve(rows.size() * 48);
        char line[256];
        for (const auto& row : rows) {
            const int len = formatSamIndexRow(line, sizeof(line), row.chrIndex, row.item);
            if (len > 0) {
                text.append(line, (size_t)len);
            }
        }
        outblockPtr->setDataLen(0);
        outblockPtr->setMetaLen(0);
        if (!text.empty()) {
            if (outblockPtr->ensureCapacity(text.size()) == 0) {
                memcpy(outblockPtr->getBuffer(), text.data(), text.size());
                outblockPtr->setDataLen((int64_t)text.size());
            } else {
                LOG_ERROR("Index output buffer grow failed for block %u", blockId);
                taskFailed.store(true);
            }
        }
    }
    PbgzEngine::writeOneBlock(blockWriter, outblockPtr);
}

int32_t IndexEngine::startEnginePostProc() {
    if (streamingIndex) {
        /* Index statistics live in a sidecar so idxstats can be answered without a
           full scan. Old indexes simply have no .stats file and fall back. */
        std::string indexFileName = parameter.outputFile;
        if (!indexFileName.empty()) {
            SamIndex::getInstance().dumpStatsToFile(indexFileName + ".stats");
        }
        SamIndex::getInstance().clearStats();
        return 0;
    }
    SeekableReader* fileReader = dynamic_cast<SeekableReader*>(ioReader);
    if (fileReader == nullptr) {
        return 0;
    }

    SamIndex::getInstance().updateFileOffsetsFromBlockPosition();
    const auto& samIndexList = SamIndex::getInstance().getSamIndexList();

    // Collect all SamIndexItems and sort by blockId
    std::vector<std::tuple<uint16_t, SamIndexItem>> sortedByBlockId;
    for (const auto& chrIndexPair : samIndexList) {
        uint16_t chrIndex = chrIndexPair.first;
        const auto& items = chrIndexPair.second;
        for (const auto& item : items) {
            sortedByBlockId.emplace_back(chrIndex, item);
        }
    }

    std::sort(sortedByBlockId.begin(), sortedByBlockId.end(),
        [](const auto& a, const auto& b) {
            const auto& itemA = std::get<1>(a);
            const auto& itemB = std::get<1>(b);
            uint16_t chrA = std::get<0>(a);
            uint16_t chrB = std::get<0>(b);

            if (itemA.blockId != itemB.blockId) {
                return itemA.blockId < itemB.blockId;
            }
            if (chrA != chrB) {
                return chrA < chrB;
            }
            return itemA.referenceMapPos < itemB.referenceMapPos;
        });

    // Get output block and format output
    RoughIOBlock* outputPtr = freeOutputPool->get();
    if (outputPtr == nullptr) {
        LOG_ERROR("Failed to get free output block for index output");
        return -1;
    }
    outputPtr->reset();
    outputPtr->setBlockId(blockCount);

    uint8_t* current = outputPtr->getCurrent();
    uint32_t written = 0;
    uint32_t remain = outputPtr->getRemain();

    for (const auto& entry : sortedByBlockId) {
        uint16_t chrIndex = std::get<0>(entry);
        const SamIndexItem& item = std::get<1>(entry);

        int len = formatSamIndexRow((char*)current, remain, chrIndex, item);

        if (len <= 0 || len >= (int)remain) {
            LOG_ERROR("Index output buffer overflow");
            freeOutputPool->push(outputPtr);
            return -1;
        }

        current += len;
        written += len;
        remain -= len;
    }

    outputPtr->setDataLen(written);
    outputDataPool->push(outputPtr);

    SamIndex::getInstance().clear();

    /* Index statistics live in a sidecar so idxstats can be answered without a
       full scan. Old indexes simply have no .stats file and fall back. */
    std::string indexFileName = parameter.outputFile;
    if (!indexFileName.empty()) {
        SamIndex::getInstance().dumpStatsToFile(indexFileName + ".stats");
    }
    SamIndex::getInstance().clearStats();

    return 0;
}
