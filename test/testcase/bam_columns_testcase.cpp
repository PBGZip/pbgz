/*
 * bam_columns_testcase.cpp - Tests for structured BAM column parsing and field formatting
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
#include <cstring>
#include <string>
#include <vector>

#include "bam_columns.h"
#include "bam_field_format.h"

namespace {

void putI32(std::vector<uint8_t>& buf, size_t off, int32_t v)
{
    std::memcpy(buf.data() + off, &v, sizeof(v));
}

void putU16(std::vector<uint8_t>& buf, size_t off, uint16_t v)
{
    std::memcpy(buf.data() + off, &v, sizeof(v));
}

/* A minimal valid BAM record: unmapped, no CIGAR, no SEQ/QUAL, one-char QNAME. */
std::vector<uint8_t> minimalRecord()
{
    std::vector<uint8_t> rec(32, 0);
    putI32(rec, 0, -1);    /* refID */
    putI32(rec, 4, -1);    /* pos */
    rec[8] = 2;            /* l_read_name, including NUL */
    rec[9] = 60;           /* mapq */
    putU16(rec, 10, 0);    /* bin */
    putU16(rec, 12, 0);    /* n_cigar_op */
    putU16(rec, 14, 0);    /* flag */
    putI32(rec, 16, 0);    /* l_seq */
    putI32(rec, 20, -1);   /* next_refID */
    putI32(rec, 24, -1);   /* next_pos */
    putI32(rec, 28, 0);    /* tlen */
    rec.push_back('r');
    rec.push_back('\0');
    return rec;
}

}  // namespace

TEST(BamColumnsTest, ParseRecordReadsMinimalRecord)
{
    const std::vector<uint8_t> rec = minimalRecord();
    BamColumns cols;
    ASSERT_EQ(0, bamcol::parseRecord(rec.data(), (int32_t)rec.size(), cols));
    ASSERT_EQ(1u, cols.qnameLen.size());
    EXPECT_EQ(1u, cols.qnameLen[0]);
    EXPECT_EQ('r', cols.qname[0]);
    EXPECT_EQ(60, cols.mapq[0]);
    EXPECT_EQ(0, cols.lSeq[0]);
    ASSERT_EQ(1u, cols.tagsLen.size());
    EXPECT_EQ(0u, cols.tagsLen[0]);
}

TEST(BamColumnsTest, ParseRecordRejectsTruncatedInputWithoutMutatingColumns)
{
    const std::vector<uint8_t> full = minimalRecord();
    for (size_t len = 0; len < full.size(); ++len) {
        BamColumns cols;
        EXPECT_EQ(-1, bamcol::parseRecord(full.data(), (int32_t)len, cols)) << "len=" << len;
        EXPECT_TRUE(cols.flag.empty());
        EXPECT_TRUE(cols.qname.empty());
        EXPECT_TRUE(cols.cigar.empty());
        EXPECT_TRUE(cols.seq.empty());
        EXPECT_TRUE(cols.tags.empty());
    }
    /* A shorter than 32-byte header must be rejected before reading fixed fields. */
    BamColumns cols;
    EXPECT_EQ(-1, bamcol::parseRecord(nullptr, 32, cols));
    EXPECT_EQ(-1, bamcol::parseRecord(full.data(), 31, cols));
}

TEST(BamColumnsTest, ParseRecordRejectsNegativeSequenceLength)
{
    std::vector<uint8_t> rec = minimalRecord();
    putI32(rec, 16, -5);
    BamColumns cols;
    EXPECT_EQ(-1, bamcol::parseRecord(rec.data(), (int32_t)rec.size(), cols));
    EXPECT_TRUE(cols.flag.empty());
}

TEST(BamFormatTest, RenderTagsMatchesSamRepresentation)
{
    const uint8_t tags[] = {
        'N', 'M', 'C', 5,
        'X', 'A', 'A', 'z',
        'X', 'Z', 'Z', 'h', 'i', 0,
    };
    std::string out;
    bamfmt::renderTags(tags, tags + sizeof(tags), out);
    EXPECT_EQ("\tNM:i:5\tXA:A:z\tXZ:Z:hi", out);
}

TEST(BamFormatTest, RenderTagsStopsSafelyOnTruncatedInput)
{
    const uint8_t truncatedZ[] = {'X', 'Z', 'Z', 'a', 'b'};
    std::string out;
    bamfmt::renderTags(truncatedZ, truncatedZ + sizeof(truncatedZ), out);
    EXPECT_EQ("\tXZ:Z:ab", out);

    out.clear();
    const uint8_t truncatedInt[] = {'X', 'C', 'i', 1, 2};
    bamfmt::renderTags(truncatedInt, truncatedInt + sizeof(truncatedInt), out);
    EXPECT_EQ("\tXC:i:", out);
}

namespace {

/* A valid one-record BAM: QNAME r1, 4M CIGAR, ACGT SEQ, four Phred-40 QUAL bytes. */
std::vector<uint8_t> recordWithData()
{
    std::vector<uint8_t> rec(32, 0);
    putI32(rec, 0, -1);    /* refID */
    putI32(rec, 4, -1);    /* pos */
    rec[8] = 3;            /* l_read_name ("r1" + NUL) */
    rec[9] = 60;           /* mapq */
    putU16(rec, 12, 1);    /* n_cigar_op */
    putU16(rec, 14, 0);    /* flag */
    putI32(rec, 16, 4);    /* l_seq */
    putI32(rec, 20, -1);   /* next_refID */
    putI32(rec, 24, -1);   /* next_pos */
    putI32(rec, 28, 0);    /* tlen */
    rec.push_back('r');
    rec.push_back('1');
    rec.push_back(0);
    /* 4M = (4 << 4) | 0 */
    rec.push_back((uint8_t)0x40);
    rec.push_back(0); rec.push_back(0); rec.push_back(0);
    /* packed ACGT: 0x12, 0x48 */
    rec.push_back((uint8_t)0x12);
    rec.push_back((uint8_t)0x48);
    rec.insert(rec.end(), {40, 40, 40, 40});
    return rec;
}

}  // namespace

TEST(BamColumnsTest, ParseRecordValidatesMalformedFields)
{
    const size_t qnameOff = 32;
    const size_t cigarOff = 35;
    const size_t qualOff = 41;

    BamColumns okCols;
    okCols.refCount = 1;
    const std::vector<uint8_t> ok = recordWithData();
    ASSERT_EQ(0, bamcol::parseRecord(ok.data(), (int32_t)ok.size(), okCols));
    ASSERT_EQ(1u, okCols.qualMissing.size());
    EXPECT_EQ(0u, okCols.qualMissing[0]);
    EXPECT_EQ((uint8_t)(40 + 33), okCols.qual[0]);

    auto expectReject = [&](const std::vector<uint8_t>& rec) {
        BamColumns cols;
        cols.refCount = 1;
        EXPECT_EQ(-1, bamcol::parseRecord(rec.data(), (int32_t)rec.size(), cols));
        EXPECT_TRUE(cols.flag.empty());
        EXPECT_TRUE(cols.qname.empty());
        EXPECT_TRUE(cols.cigar.empty());
        EXPECT_TRUE(cols.qual.empty());
    };

    auto rec = recordWithData(); rec[qualOff] = 0xFE; expectReject(rec);
    rec = recordWithData(); rec[qualOff] = 0x80; expectReject(rec);
    rec = recordWithData(); rec[qualOff] = 0xFF; rec[qualOff + 1] = 40; expectReject(rec);
    rec = recordWithData(); rec[qnameOff + 1] = '\n'; expectReject(rec);
    rec = recordWithData(); rec[qnameOff + 1] = '\t'; expectReject(rec);
    rec = recordWithData(); rec[qnameOff + 2] = 'X'; expectReject(rec);
    rec = recordWithData(); putI32(rec, cigarOff, (4u << 4) | 15u); expectReject(rec);
    rec = recordWithData(); putI32(rec, cigarOff, 0u); expectReject(rec);
    rec = recordWithData(); putI32(rec, cigarOff, (3u << 4) | 0u); expectReject(rec);
    rec = recordWithData(); putI32(rec, 0, 1); expectReject(rec);
    rec = recordWithData(); putI32(rec, 4, -2); expectReject(rec);

    rec = recordWithData();
    rec[qualOff] = 0xFF; rec[qualOff + 1] = 0xFF;
    rec[qualOff + 2] = 0xFF; rec[qualOff + 3] = 0xFF;
    BamColumns missingCols;
    missingCols.refCount = 1;
    ASSERT_EQ(0, bamcol::parseRecord(rec.data(), (int32_t)rec.size(), missingCols));
    ASSERT_EQ(1u, missingCols.qualMissing.size());
    EXPECT_EQ(1u, missingCols.qualMissing[0]);
    EXPECT_EQ((uint8_t)'*', missingCols.qual[0]);
}

TEST(BamColumnsTest, ParseRecordStreamClearsPartialColumnsOnFailure)
{
    const std::vector<uint8_t> rec = minimalRecord();
    std::vector<uint8_t> stream;
    auto append = [&](const std::vector<uint8_t>& r) {
        const int32_t sz = (int32_t)r.size();
        stream.insert(stream.end(), (const uint8_t*)&sz, (const uint8_t*)&sz + 4);
        stream.insert(stream.end(), r.begin(), r.end());
    };
    append(rec);
    std::vector<uint8_t> bad = rec;
    bad[8] = 0;   /* l_read_name = 0 */
    append(bad);
    BamColumns cols;
    EXPECT_EQ(-1, bamcol::parseRecordStream(stream.data(), stream.size(), cols));
    EXPECT_TRUE(cols.flag.empty());
    EXPECT_TRUE(cols.qname.empty());
}
