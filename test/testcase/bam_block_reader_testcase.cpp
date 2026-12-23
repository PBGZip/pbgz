/*
 * bam_block_reader_testcase.cpp - Tests for BAM block reading (BAM -> SAM conversion)
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <cstring>
#include <fstream>
#include <iterator>
#include <vector>
#include <gtest/gtest.h>
#include <htslib/bgzf.h>

#include "block_wrapper.h"
#include "io_wrapper.h"

namespace {

    const std::string kBamHeader = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n";
    const uint32_t kBlockSize = 8 << 20;

    const std::string kSeq76 = [] {
        std::string s;
        for (int i = 0; i < 19; ++i) s += "ACGT";
        return s;
    }();
    const std::string kQual76 = [] {
        std::string s;
        for (int i = 0; i < 76; ++i) s += 'I';
        return s;
    }();

    void putI32(std::string& s, int32_t v) { s.append(reinterpret_cast<char*>(&v), 4); }
    void putU16(std::string& s, uint16_t v) { s.append(reinterpret_cast<char*>(&v), 2); }
    void putU8(std::string& s, uint8_t v) { s.push_back(static_cast<char>(v)); }

    int nibble(char c) {
        switch (c) {
            case 'A': return 1;
            case 'C': return 2;
            case 'G': return 4;
            case 'T': return 8;
            case 'N': return 15;
            default:  return 0;
        }
    }

    /* Build one BAM record: a single CIGAR op (M), aux NM:i:0 / AS:i:70, QUAL stored as phred (ascii-33). */
    std::string buildRecord(const std::string& qname, int32_t flag, int32_t refID, int32_t pos,
                            uint8_t mapq, const std::string& seq, const std::string& qual) {
        std::string rec;
        putI32(rec, 0);                      // block_size placeholder
        putI32(rec, refID);
        putI32(rec, pos);                    // 0-based
        putU8(rec, static_cast<uint8_t>(qname.size() + 1));
        putU8(rec, mapq);
        putU16(rec, 0);                      // bin
        putU16(rec, 1);                      // n_cigar_op
        putU16(rec, static_cast<uint16_t>(flag));
        putI32(rec, static_cast<int32_t>(seq.size()));
        putI32(rec, -1);                     // next_refID
        putI32(rec, -1);                     // next_pos
        putI32(rec, 0);                      // tlen
        rec += qname;
        rec.push_back('\0');
        uint32_t cigar = (static_cast<uint32_t>(seq.size()) << 4) | 0;   // L<<4 | M
        rec.append(reinterpret_cast<char*>(&cigar), 4);
        for (size_t i = 0; i < seq.size(); i += 2) {
            const uint8_t hi = static_cast<uint8_t>(nibble(seq[i]) & 0xF);
            const uint8_t lo = (i + 1 < seq.size()) ? static_cast<uint8_t>(nibble(seq[i + 1]) & 0xF) : 0;
            rec.push_back(static_cast<char>((hi << 4) | lo));
        }
        for (char c : qual) {
            rec.push_back(static_cast<char>(c - 33));
        }
        rec += "NM";
        rec.push_back('i');
        putI32(rec, 0);
        rec += "AS";
        rec.push_back('i');
        putI32(rec, 70);
        int32_t bs = static_cast<int32_t>(rec.size() - 4);
        memcpy(&rec[0], &bs, 4);
        return rec;
    }

    /* Build a raw BAM byte stream (uncompressed). */
    std::string buildBam(int numReads, const std::string& headerText) {
        std::string bam = "BAM\x1";
        putI32(bam, static_cast<int32_t>(headerText.size()));
        bam += headerText;
        putI32(bam, 1);                      // n_ref
        putI32(bam, 5);                      // "chr1\0"
        bam += "chr1"; bam.push_back('\0');
        putI32(bam, 100000);
        for (int i = 0; i < numReads; ++i) {
            bam += buildRecord("r" + std::to_string(i), 0, 0, i * 2, 60, kSeq76, kQual76);
        }
        return bam;
    }

    void writeFile(const std::string& path, const std::string& data) {
        std::ofstream f(path, std::ios::binary);
        f.write(data.data(), static_cast<std::streamsize>(data.size()));
        f.close();
    }

    void writeBgzfFile(const std::string& path, const std::string& data) {
        BGZF* f = bgzf_open(path.c_str(), "w");
        ASSERT_NE(f, nullptr);
        ASSERT_GT(bgzf_write(f, data.data(), data.size()), 0);
        bgzf_close(f);
    }

    std::string blockText(RoughIOBlock& block) {
        return std::string(reinterpret_cast<char*>(block.getBuffer()),
                           static_cast<size_t>(block.getDataLen()));
    }

}  // namespace

/* The BAM header forms its own block; the data region is decompressed into SAM lines forming SAM blocks. */
TEST(BamBlockReaderTest, HeaderIndependentBlockAndSamConversion) {
    const std::string bam = buildBam(5, kBamHeader);
    writeFile("ut_bam.bam", bam);

    IOReader* io = new FileReader("ut_bam.bam");
    ASSERT_EQ(io->openIO(), 0);
    BlockReader* reader = BlockFactory::createBlockReader(io, 5);
    ASSERT_NE(reader, nullptr);
    EXPECT_NE(dynamic_cast<BamBlockReader*>(reader), nullptr);
    EXPECT_EQ(dynamic_cast<BamGzBlockReader*>(reader), nullptr);

    RoughIOBlock block(kBlockSize);

    // block 0: SAM header block (contains only @ lines, carries no data)
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getBlockType(), BAM);
    EXPECT_FALSE(reader->blockHasData(&block));
    EXPECT_EQ(blockText(block), kBamHeader);
    EXPECT_EQ(block.getNpos().size(), 2);   // two lines: @HD / @SQ

    // block 1: data block (5 reads converted to SAM lines)
    block.reset();
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getBlockType(), BAM);
    EXPECT_TRUE(reader->blockHasData(&block));
    EXPECT_EQ(block.getNpos().size(), 5);

    // Verify the first converted SAM line
    const std::string line = std::string(
        reinterpret_cast<char*>(block.getBuffer()), block.getNpos()[0]);
    const std::string expected =
        "r0\t0\tchr1\t1\t60\t76M\t*\t0\t0\t" + kSeq76 + "\t" + kQual76 + "\tNM:i:0\tAS:i:70";
    EXPECT_EQ(line, expected);

    // EOF
    block.reset();
    EXPECT_EQ(reader->readBlock(&block, TYPE_UNKNOW), 0);

    delete reader;
    delete io;
    std::remove("ut_bam.bam");
}

/* When the BAM header text lacks @SQ, generate the @SQ lines from the reference sequence table. */
TEST(BamBlockReaderTest, GenerateSqFromRefs) {
    const std::string headerOnly = "@HD\tVN:1.6\n";
    const std::string bam = buildBam(2, headerOnly);
    writeFile("ut_bam.bam", bam);

    IOReader* io = new FileReader("ut_bam.bam");
    ASSERT_EQ(io->openIO(), 0);
    BlockReader* reader = BlockFactory::createBlockReader(io, 5);
    ASSERT_NE(reader, nullptr);

    RoughIOBlock block(kBlockSize);
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(blockText(block), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n");

    delete reader;
    delete io;
    std::remove("ut_bam.bam");
}

/* The data region is split into blocks of readsPerBlock reads each. */
TEST(BamBlockReaderTest, ReadCountSplit) {
    const std::string bam = buildBam(7, kBamHeader);
    writeFile("ut_bam.bam", bam);

    IOReader* io = new FileReader("ut_bam.bam");
    ASSERT_EQ(io->openIO(), 0);
    /* Construct on the heap: BlockReader carries a 256 MB cache member and would overflow the stack. */
    BamBlockReader* reader = new BamBlockReader(io, nullptr, 0, 3);   // readsPerBlock=3, splitHeader=true

    RoughIOBlock block(kBlockSize);
    // block 0: header block
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getNpos().size(), 2);
    EXPECT_FALSE(reader->blockHasData(&block));

    // three data blocks of 3 / 3 / 1 reads
    block.reset();
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getNpos().size(), 3);
    EXPECT_TRUE(reader->blockHasData(&block));

    block.reset();
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getNpos().size(), 3);

    block.reset();
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getNpos().size(), 1);

    block.reset();
    EXPECT_EQ(reader->readBlock(&block, TYPE_UNKNOW), 0);   // EOF

    delete reader;
    delete io;
    std::remove("ut_bam.bam");
}

/* With splitHeader=false, the header is merged into the first data block so downstream steps such as sorting can be self-contained with @SQ. */
TEST(BamBlockReaderTest, HeaderMergedMode) {
    const std::string bam = buildBam(5, kBamHeader);
    writeFile("ut_bam.bam", bam);

    IOReader* io = new FileReader("ut_bam.bam");
    ASSERT_EQ(io->openIO(), 0);
    /* Construct on the heap: BlockReader carries a 256 MB cache member and would overflow the stack. */
    BamBlockReader* reader = new BamBlockReader(io, nullptr, 0, 3, false);   // splitHeader=false

    RoughIOBlock block(kBlockSize);
    // block 0: header (2 lines) + 3 reads
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getNpos().size(), 5);
    EXPECT_TRUE(reader->blockHasData(&block));

    // block 1: remaining 2 reads
    block.reset();
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getNpos().size(), 2);

    delete reader;
    delete io;
    std::remove("ut_bam.bam");
}

/* BGZF-compressed BAM (.bam.gz): BamGzBlockReader first inflates, then converts to SAM. */
TEST(BamBlockReaderTest, GzBamInflate) {
    const std::string bam = buildBam(4, kBamHeader);
    writeBgzfFile("ut_bam.bam.gz", bam);

    IOReader* io = new FileReader("ut_bam.bam.gz");
    ASSERT_EQ(io->openIO(), 0);
    BlockReader* reader = BlockFactory::createBlockReader(io, 5);
    ASSERT_NE(reader, nullptr);
    EXPECT_NE(dynamic_cast<BamGzBlockReader*>(reader), nullptr);

    RoughIOBlock block(kBlockSize);
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getBlockType(), BAM);
    EXPECT_EQ(block.getNpos().size(), 2);     // header block

    block.reset();
    ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    EXPECT_EQ(block.getBlockType(), BAM);
    EXPECT_EQ(block.getNpos().size(), 4);     // data block

    const std::string line = std::string(
        reinterpret_cast<char*>(block.getBuffer()), block.getNpos()[0]);
    EXPECT_EQ(line,
              "r0\t0\tchr1\t1\t60\t76M\t*\t0\t0\t" + kSeq76 + "\t" + kQual76 + "\tNM:i:0\tAS:i:70");

    delete reader;
    delete io;
    std::remove("ut_bam.bam.gz");
}

namespace {

std::string readWholeFile(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

/* Offsets of the complete BGZF members in a buffer (stop at the first partial/corrupt one). */
std::vector<size_t> bgzfMemberOffsets(const std::string& data) {
    std::vector<size_t> offsets;
    size_t off = 0;
    while (off + 18 <= data.size()) {
        const uint8_t* p = reinterpret_cast<const uint8_t*>(data.data() + off);
        if (p[0] != 0x1f || p[1] != 0x8b || p[2] != 0x08 || !(p[3] & 0x04)) {
            break;
        }
        const size_t total = (size_t)p[16] | ((size_t)p[17] << 8);
        if (total == 0 || off + total + 1 > data.size()) {
            break;
        }
        offsets.push_back(off);
        off += total + 1;
    }
    return offsets;
}

/* Drain the reader; a corrupt stream must end in -1 and flag the read error, never in a
   clean 0 (which the engine would treat as a successful, if short, archive). */
void expectCorruptReadFails(const char* path) {
    IOReader* io = new FileReader(path);
    ASSERT_EQ(io->openIO(), 0);
    BlockReader* reader = BlockFactory::createBlockReader(io, 5);
    ASSERT_NE(reader, nullptr);
    EXPECT_NE(dynamic_cast<BamGzBlockReader*>(reader), nullptr);

    RoughIOBlock block(kBlockSize);
    int64_t rc = 0;
    for (int i = 0; i < 1000; ++i) {
        block.reset();
        rc = reader->readBlock(&block, TYPE_UNKNOW);
        if (rc <= 0) {
            break;
        }
    }
    EXPECT_LT(rc, 0);
    EXPECT_TRUE(reader->hasReadError());

    delete reader;
    delete io;
}

}  // namespace

/* A BGZF member whose deflate payload is damaged must abort the read with an error, not
   silently drop the block and report EOF (that used to compress corrupt BAMs as success). */
TEST(BamBlockReaderTest, CorruptBgzfPayloadFailsRead) {
    const std::string path = "ut_bam_bad_payload.bam.gz";
    writeBgzfFile(path, buildBam(30000, kBamHeader));

    std::string data = readWholeFile(path);
    const std::vector<size_t> offsets = bgzfMemberOffsets(data);
    ASSERT_GT(offsets.size(), 10u);

    const size_t off = offsets[offsets.size() / 2];
    for (size_t i = off + 40; i < off + 80; ++i) {
        data[i] = static_cast<char>(0xFF);
    }
    writeFile(path, data);

    expectCorruptReadFails(path.c_str());
    std::remove(path.c_str());
}

/* A member that no longer starts with a BGZF header (cut/overwritten bytes) is corruption
   too; the reader must report it instead of returning the bytes read so far as a clean EOF. */
TEST(BamBlockReaderTest, CorruptBgzfHeaderFailsRead) {
    const std::string path = "ut_bam_bad_header.bam.gz";
    writeBgzfFile(path, buildBam(30000, kBamHeader));

    std::string data = readWholeFile(path);
    const std::vector<size_t> offsets = bgzfMemberOffsets(data);
    ASSERT_GT(offsets.size(), 10u);

    const size_t off = offsets[offsets.size() / 2];
    data[off + 0] = '\0';
    data[off + 1] = '\0';
    data[off + 2] = '\0';
    writeFile(path, data);

    expectCorruptReadFails(path.c_str());
    std::remove(path.c_str());
}

/* A malformed record size is corruption, not a clean EOF; the reader must reject it. */
TEST(BamBlockReaderTest, InvalidRecordSizeFailsRead)
{
    const std::string raw = buildBam(2, kBamHeader);
    const size_t dataOff = 4 + 4 + kBamHeader.size() + 4 + 4 + 5 + 4;
    for (int32_t badSize : {0, -5}) {
        std::string bam = raw;
        memcpy(&bam[dataOff], &badSize, 4);
        writeFile("ut_bam_bad_size.bam", bam);

        IOReader* io = new FileReader("ut_bam_bad_size.bam");
        ASSERT_EQ(io->openIO(), 0);
        BamBlockReader* reader = new BamBlockReader(io, nullptr, 0, 3);
        RoughIOBlock block(kBlockSize);
        ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);   /* header block */
        block.reset();
        EXPECT_LT(reader->readBlock(&block, TYPE_UNKNOW), 0);
        delete reader;
        delete io;
        std::remove("ut_bam_bad_size.bam");
    }

    /* Trailing bytes that are not a complete record size are corruption too. */
    for (const std::string& tail : {std::string(1, 'X'), std::string(2, 'X'), std::string(4, 'X')}) {
        writeFile("ut_bam_bad_tail.bam", raw + tail);
        IOReader* io = new FileReader("ut_bam_bad_tail.bam");
        ASSERT_EQ(io->openIO(), 0);
        BamBlockReader* reader = new BamBlockReader(io, nullptr, 0, 3);
        RoughIOBlock block(kBlockSize);
        ASSERT_GT(reader->readBlock(&block, TYPE_UNKNOW), 0);
        block.reset();
        EXPECT_LT(reader->readBlock(&block, TYPE_UNKNOW), 0);
        delete reader;
        delete io;
        std::remove("ut_bam_bad_tail.bam");
    }
}

/* Negative reference lengths in the BAM header are rejected. */
TEST(BamBlockReaderTest, NegativeRefLengthFailsHeader)
{
    std::string bam = buildBam(1, kBamHeader);
    /* refLen is the last 4 bytes of the header (n_ref=1 + one ref entry). */
    const size_t refLenOff = 4 + 4 + kBamHeader.size() + 4 + 4 + 5;
    const int32_t badLen = -5;
    memcpy(&bam[refLenOff], &badLen, 4);
    writeFile("ut_bam_bad_reflen.bam", bam);

    IOReader* io = new FileReader("ut_bam_bad_reflen.bam");
    ASSERT_EQ(io->openIO(), 0);
    BamBlockReader* reader = new BamBlockReader(io, nullptr, 0, 3);
    RoughIOBlock block(kBlockSize);
    EXPECT_LT(reader->readBlock(&block, TYPE_UNKNOW), 0);
    delete reader;
    delete io;
    std::remove("ut_bam_bad_reflen.bam");
}
