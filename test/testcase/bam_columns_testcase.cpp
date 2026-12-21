/*
 * bam_columns_testcase.cpp - Tests for structured BAM column parsing and field formatting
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
