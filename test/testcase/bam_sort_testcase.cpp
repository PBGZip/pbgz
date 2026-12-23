/*
 * bam_sort_testcase.cpp - Test cases for structured BAM sorting
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <gtest/gtest.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <vector>

#include "bam_columns.h"
#include "bam_record.h"
#include "bam_sort_actuator.h"
#include "coder/coder.h"
#include "config_manager.h"
#include "io_block.h"
#include "sam_info.h"
#include "sam_sort_actuator.h"
#include "sort_engine.h"
#include "utils/memory_util.h"

namespace {

typedef std::map<std::string, int32_t> RefIndex;

RefIndex makeRefs()
{
    RefIndex refs;
    refs["chr1"] = 0;
    refs["chr2"] = 1;
    return refs;
}

std::string samLine(const std::string& name, uint16_t flag, const std::string& rname,
                    int32_t pos)
{
    return name + "\t" + std::to_string(flag) + "\t" + rname + "\t" +
           std::to_string(pos) + "\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0";
}

/* Return one BAM record payload (without the leading uint32 block_size). */
std::vector<uint8_t> makePayload(const std::string& line, const RefIndex& refs)
{
    bamrec::BamRecordScratch scratch;
    EXPECT_EQ(1, bamrec::buildBamRecordFromSamLine(
                     (const uint8_t*)line.data(), line.size(), refs, scratch));
    if (scratch.rec.size() < 4) {
        return std::vector<uint8_t>();
    }
    return std::vector<uint8_t>(scratch.rec.begin() + 4, scratch.rec.end());
}

std::string payloadName(const std::vector<uint8_t>& payload)
{
    if (payload.size() < 33) {
        return std::string();
    }
    const uint8_t lReadName = payload[8];
    if (lReadName <= 1 || (size_t)lReadName > payload.size() - 32) {
        return std::string();
    }
    return std::string((const char*)payload.data() + 32, (size_t)lReadName - 1);
}

uint32_t readU32(const uint8_t* p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

int64_t readI64(const uint8_t* p)
{
    uint64_t v = 0;
    for (int i = 0; i < 8; ++i) {
        v |= (uint64_t)p[i] << (8 * i);
    }
    return (int64_t)v;
}

void appendU32(std::vector<uint8_t>& out, uint32_t v)
{
    out.push_back((uint8_t)(v & 0xff));
    out.push_back((uint8_t)((v >> 8) & 0xff));
    out.push_back((uint8_t)((v >> 16) & 0xff));
    out.push_back((uint8_t)((v >> 24) & 0xff));
}

/* Build a structured BAM block with optional SAM header text followed by raw records. */
void buildBamBlock(RoughIOBlock& block, const std::string& header,
                   const std::vector<std::vector<uint8_t>>& records, int64_t blockId = 0)
{
    block.reset();
    block.setBlockId(blockId);
    block.setBlockType(BAM);
    std::vector<uint8_t> data(header.begin(), header.end());
    for (const auto& rec : records) {
        appendU32(data, (uint32_t)rec.size());
        data.insert(data.end(), rec.begin(), rec.end());
    }
    ASSERT_LE(data.size(), block.getBufferSize());
    if (!data.empty()) {
        memcpy(block.getBuffer(), data.data(), data.size());
    }
    block.setDataLen((int64_t)data.size());
    std::shared_ptr<BamColumns> cols = std::make_shared<BamColumns>();
    cols->recordStreamOffset = (uint32_t)header.size();
    cols->nRecords = (uint32_t)records.size();
    block.setBamColumns(cols);
}

struct TempEntry {
    int64_t key;
    std::vector<uint8_t> payload;
};

bool readTempEntries(const std::string& path, std::vector<TempEntry>& out)
{
    std::ifstream in(path, std::ios::binary);
    if (!in.is_open()) {
        return false;
    }
    while (true) {
        uint8_t header[12];
        in.read((char*)header, sizeof(header));
        if (in.gcount() == 0) {
            break;
        }
        if (in.gcount() != (std::streamsize)sizeof(header)) {
            return false;
        }
        TempEntry e;
        e.key = readI64(header);
        const uint32_t size = readU32(header + 8);
        e.payload.resize(size);
        if (size > 0) {
            in.read((char*)e.payload.data(), (std::streamsize)size);
            if (in.gcount() != (std::streamsize)size) {
                return false;
            }
        }
        out.push_back(std::move(e));
    }
    return true;
}

void writeTempFile(const std::string& path, const std::vector<TempEntry>& entries)
{
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    for (const TempEntry& e : entries) {
        uint8_t header[12];
        uint64_t u = (uint64_t)e.key;
        for (int i = 0; i < 8; ++i) {
            header[i] = (uint8_t)((u >> (8 * i)) & 0xff);
        }
        const uint32_t size = (uint32_t)e.payload.size();
        header[8] = (uint8_t)(size & 0xff);
        header[9] = (uint8_t)((size >> 8) & 0xff);
        header[10] = (uint8_t)((size >> 16) & 0xff);
        header[11] = (uint8_t)((size >> 24) & 0xff);
        out.write((const char*)header, sizeof(header));
        if (size > 0) {
            out.write((const char*)e.payload.data(), (std::streamsize)size);
        }
    }
}

class TestSortEngine : public SortEngine {
public:
    explicit TestSortEngine(const PbgzParameter& para) : SortEngine(para) {}

    using SortEngine::combineBamFile;
};

class BAMSortTest : public ::testing::Test {
protected:
    void SetUp() override
    {
        coder_ns::register_alloc_proc(MemoryUtil::safeAlloc<uint8_t>);
        coder_ns::register_realloc_proc(MemoryUtil::safeRealloc<uint8_t>);
        coder_ns::register_free_func(MemoryUtil::safeFree<void>);
        coder_ns::initFcCoder();
        SamInfo::getInstance().clearChromosomeInfo();
        SamInfo::getInstance().resetChrIdCounter();
        cleanup();
    }

    void TearDown() override
    {
        SamInfo::getInstance().clearChromosomeInfo();
        SamInfo::getInstance().resetChrIdCounter();
        cleanup();
    }

    void cleanup()
    {
        std::remove("sorted_head.sam");
        std::remove("sorted_bam_0_0.bamtmp");
        std::remove("bam_combine_out.bamtmp");
        std::remove("bam_combine_in_0.bamtmp");
        std::remove("bam_combine_in_1.bamtmp");
    }
};

TEST_F(BAMSortTest, InitialParsesHeaderAndKeys)
{
    const std::string header =
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@SQ\tSN:chr1\tLN:1000\n"
        "@SQ\tSN:chr2\tLN:1000\n";
    const RefIndex refs = makeRefs();
    std::vector<std::vector<uint8_t>> recs;
    recs.push_back(makePayload(samLine("r1", 0, "chr1", 100), refs));
    recs.push_back(makePayload(samLine("r2", 16, "chr1", 100), refs));
    recs.push_back(makePayload(samLine("r3", 0, "chr2", 50), refs));
    recs.push_back(makePayload(samLine("r4", 4, "*", 0), refs));
    recs.push_back(makePayload(samLine("r5", 20, "*", 0), refs));

    RoughIOBlock inBlock(8 << 20);
    RoughIOBlock outBlock(8 << 20);
    buildBamBlock(inBlock, header, recs, 0);

    BAMSortActuator actuator(&inBlock, &outBlock);
    ASSERT_EQ(0, actuator.initial());
    EXPECT_EQ(5u, actuator.getSortItems().size());
    EXPECT_TRUE(SamInfo::getInstance().hasChrName("chr1"));
    EXPECT_TRUE(SamInfo::getInstance().hasChrName("chr2"));
    EXPECT_EQ(0, SamInfo::getInstance().getPositionByIndex(0));
    EXPECT_EQ(1000, SamInfo::getInstance().getPositionByIndex(1));

    std::ifstream hdr("sorted_head.sam");
    ASSERT_TRUE(hdr.good());
    std::string line;
    std::getline(hdr, line);
    EXPECT_EQ("@HD\tVN:1.6\tSO:coordinate", line);
    hdr.close();
}

TEST_F(BAMSortTest, ProcessWritesSamtoolsCoordinateOrder)
{
    const std::string header =
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@SQ\tSN:chr1\tLN:1000\n"
        "@SQ\tSN:chr2\tLN:1000\n";
    const RefIndex refs = makeRefs();
    std::vector<std::vector<uint8_t>> recs;
    recs.push_back(makePayload(samLine("late", 0, "chr2", 50), refs));
    recs.push_back(makePayload(samLine("u_rev", 20, "*", 0), refs));
    recs.push_back(makePayload(samLine("pos100_fwd", 0, "chr1", 100), refs));
    recs.push_back(makePayload(samLine("u_fwd", 4, "*", 0), refs));
    recs.push_back(makePayload(samLine("pos100_rev", 16, "chr1", 100), refs));
    recs.push_back(makePayload(samLine("pos99_fwd", 0, "chr1", 99), refs));
    recs.push_back(makePayload(samLine("flag4_placed", 4, "chr1", 100), refs));
    recs.push_back(makePayload(samLine("pos100_fwd2", 0, "chr1", 100), refs));

    RoughIOBlock inBlock(8 << 20);
    RoughIOBlock outBlock(8 << 20);
    buildBamBlock(inBlock, header, recs, 0);

    BAMSortActuator actuator(&inBlock, &outBlock);
    ASSERT_EQ(0, actuator.initial());
    ASSERT_EQ(0, actuator.process());

    std::vector<TempEntry> entries;
    ASSERT_TRUE(readTempEntries(getSortedBamFileName(0, 0), entries));
    ASSERT_EQ(recs.size(), entries.size());
    for (size_t i = 1; i < entries.size(); ++i) {
        EXPECT_LE(entries[i - 1].key, entries[i].key);
    }

    const std::vector<std::string> expected = {
        "pos99_fwd",
        "pos100_fwd",
        "flag4_placed",
        "pos100_fwd2",
        "pos100_rev",
        "late",
        "u_fwd",
        "u_rev",
    };
    for (size_t i = 0; i < expected.size(); ++i) {
        EXPECT_EQ(expected[i], payloadName(entries[i].payload)) << "entry " << i;
    }
    /* Unplaced forward must sort before unplaced reverse. */
    EXPECT_EQ((int64_t)1 << 60, entries[6].key);
    EXPECT_EQ(((int64_t)1 << 60) | 1, entries[7].key);
}

TEST_F(BAMSortTest, RejectsMissingStructuredColumns)
{
    RoughIOBlock inBlock(1 << 20);
    RoughIOBlock outBlock(1 << 20);
    inBlock.setDataLen(0);
    BAMSortActuator actuator(&inBlock, &outBlock);
    EXPECT_EQ(-1, actuator.initial());
}

TEST_F(BAMSortTest, CombineTempFilesMatchesCoordinateOrder)
{
    const RefIndex refs = makeRefs();
    auto make = [&](const std::string& name, int64_t key) {
        TempEntry e;
        e.key = key;
        e.payload = makePayload(samLine(name, 0, "chr1", 100), refs);
        return e;
    };
    const int64_t unplaced = (int64_t)1 << 60;
    writeTempFile("bam_combine_in_0.bamtmp", {
        make("f0_a", 100),
        make("f0_b", 200),
        make("f0_u_fwd", unplaced),
    });
    writeTempFile("bam_combine_in_1.bamtmp", {
        make("f1_a", 100),
        make("f1_mid", 150),
        make("f1_u_rev", unplaced | 1),
    });

    PbgzParameter para;
    TestSortEngine engine(para);
    BamCombineOutputFileWriter writer("bam_combine_out.bamtmp");
    std::vector<std::string> files = {
        "bam_combine_in_0.bamtmp",
        "bam_combine_in_1.bamtmp",
    };
    ASSERT_EQ(0, engine.combineBamFile(files, &writer));
    writer.close();

    std::vector<TempEntry> entries;
    ASSERT_TRUE(readTempEntries("bam_combine_out.bamtmp", entries));
    ASSERT_EQ(6u, entries.size());
    const std::vector<std::string> expected = {
        "f0_a", "f1_a", "f1_mid", "f0_b", "f0_u_fwd", "f1_u_rev",
    };
    for (size_t i = 0; i < expected.size(); ++i) {
        EXPECT_EQ(expected[i], payloadName(entries[i].payload)) << "entry " << i;
    }
    for (size_t i = 1; i < entries.size(); ++i) {
        EXPECT_LE(entries[i - 1].key, entries[i].key);
    }
}

TEST_F(BAMSortTest, OutputBlockWriterEmitsHeaderThenPrebuiltRecords)
{
    BlockingQueueType freePool;
    BlockingQueueType outputPool;
    freePool.setCapility(4);
    outputPool.setCapility(4);
    for (int i = 0; i < 4; ++i) {
        freePool.push(new RoughIOBlock(4096));
    }
    BamCombineOutputBlockWriter writer(&freePool, &outputPool);
    ASSERT_EQ(0, writer.initial(7));
    const std::string header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
    ASSERT_EQ(0, writer.writerHeader((const uint8_t*)header.data(), header.size()));
    const RefIndex refs = makeRefs();
    const std::vector<uint8_t> payload = makePayload(samLine("rec", 0, "chr1", 100), refs);
    ASSERT_FALSE(payload.empty());
    ASSERT_EQ(0, writer.writerRecord(0, payload.data(), (uint32_t)payload.size()));
    writer.close();

    RoughIOBlock* hdrBlock = outputPool.get();
    ASSERT_NE(nullptr, hdrBlock);
    EXPECT_EQ(7, hdrBlock->getBlockId());
    EXPECT_EQ((int)SAM, (int)hdrBlock->getBlockType());
    EXPECT_EQ(header.size(), (size_t)hdrBlock->getDataLen());
    EXPECT_EQ(0, memcmp(header.data(), hdrBlock->getBuffer(), header.size()));

    RoughIOBlock* recBlock = outputPool.get();
    ASSERT_NE(nullptr, recBlock);
    EXPECT_EQ(8, recBlock->getBlockId());
    EXPECT_TRUE(recBlock->isBamPrebuilt());
    ASSERT_EQ((int64_t)payload.size() + 4, recBlock->getDataLen());
    EXPECT_EQ((uint32_t)payload.size(), readU32(recBlock->getBuffer()));
    EXPECT_EQ(0, memcmp(payload.data(), recBlock->getBuffer() + 4, payload.size()));

    delete hdrBlock;
    delete recBlock;
    while (!freePool.empty()) {
        delete freePool.get();
    }
}

}  // namespace
