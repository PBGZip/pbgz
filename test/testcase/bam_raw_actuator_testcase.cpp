/*
 * bam_raw_actuator_testcase.cpp - Tests for the BAM raw-record binary fallback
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

#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "bam_raw_actuator.h"
#include "binary_actuator.h"

namespace {

void appendU8(std::string& out, uint8_t v)
{
    out.push_back((char)v);
}

void appendU16(std::string& out, uint16_t v)
{
    out.append(reinterpret_cast<const char*>(&v), sizeof(v));
}

void appendU32(std::string& out, uint32_t v)
{
    out.append(reinterpret_cast<const char*>(&v), sizeof(v));
}

/* Build a stream of valid BAM records big enough to trigger the transform. */
std::string buildRecordStream(size_t recordCount)
{
    std::string stream;
    const char* qname = "read000001";
    const uint8_t qLen = (uint8_t)(std::strlen(qname) + 1); /* includes NUL */
    const uint32_t lSeq = 76;
    const uint16_t cigarLen = 1;
    const uint32_t seqLen = (lSeq + 1) / 2;
    const char aux[] = {'N', 'M', 'C', 0};

    for (size_t r = 0; r < recordCount; ++r) {
        std::string rec;
        appendU32(rec, (uint32_t)r);              /* refID */
        appendU32(rec, (uint32_t)(r * 10));       /* pos */
        appendU8(rec, qLen);                       /* l_read_name */
        appendU8(rec, 60);                         /* mapq */
        appendU16(rec, 0);                         /* bin */
        appendU16(rec, cigarLen);                  /* n_cigar_op */
        appendU16(rec, 0);                         /* flag */
        appendU32(rec, lSeq);                      /* l_seq */
        appendU32(rec, 0xffffffffu);               /* next_refID */
        appendU32(rec, 0xffffffffu);               /* next_pos */
        appendU32(rec, 0);                         /* tlen */
        rec.append(qname, qLen);

        /* 76M */
        appendU32(rec, (76u << 4) | 0u);

        for (uint32_t i = 0; i < seqLen; ++i) {
            /* packed ACGT pattern, plus an unknown nibble in the high half */
            appendU8(rec, (uint8_t)((i & 1) ? 0x12 : 0x48));
        }
        for (uint32_t i = 0; i < lSeq; ++i) {
            /* include 0xFF so byte preservation is checked too */
            appendU8(rec, (uint8_t)((i == 5) ? 0xff : (i % 70)));
        }
        rec.append(aux, sizeof(aux));

        appendU32(stream, (uint32_t)rec.size());
        stream.append(rec);
    }
    return stream;
}

void putInput(RoughIOBlock& block, const std::string& stream, bool structured)
{
    ASSERT_LE(stream.size(), block.getBufferSize());
    std::memcpy(block.getBuffer(), stream.data(), stream.size());
    block.setDataLen((int64_t)stream.size());
    block.setBlockType(BAM);
    if (structured) {
        auto cols = std::make_shared<BamColumns>();
        cols->recordStreamOffset = 0;
        block.setBamColumns(cols);
    }
}

}  // namespace

TEST(BamRawActuatorTest, TransformRoundTripAndLegacyMeta)
{
    const std::string stream = buildRecordStream(500);
    ASSERT_GT(stream.size(), 64u << 10);

    RoughIOBlock in(2 << 20);
    RoughIOBlock compressed(2 << 20);
    RoughIOBlock decoded(2 << 20);
    putInput(in, stream, true);

    BamRawBinaryCodecActuator encoder(&in, &compressed);
    ASSERT_EQ(encoder.compress(), 0);
    EXPECT_EQ(in.getBlockType(), BINARY);

    Json::Value meta;
    EXPECT_TRUE(BamRawBinaryCodecActuator::blockHasBamXform(&compressed, &meta));

    BamRawBinaryCodecActuator decoder(&compressed, &decoded);
    ASSERT_EQ(decoder.decompress(), 0);
    ASSERT_EQ((size_t)decoded.getDataLen(), stream.size());
    EXPECT_EQ(std::memcmp(decoded.getBuffer(), stream.data(), stream.size()), 0);

    /* A legacy BINARY block has no transform marker and still decodes through
       the generic BinaryCodecActuator unchanged. */
    RoughIOBlock legacyIn(2 << 20);
    RoughIOBlock legacyComp(2 << 20);
    RoughIOBlock legacyDec(2 << 20);
    putInput(legacyIn, stream, false);

    BinaryCodecActuator legacyEncoder(&legacyIn, &legacyComp);
    ASSERT_EQ(legacyEncoder.compress(), 0);
    EXPECT_FALSE(BamRawBinaryCodecActuator::blockHasBamXform(&legacyComp));

    BinaryCodecActuator legacyDecoder(&legacyComp, &legacyDec);
    ASSERT_EQ(legacyDecoder.decompress(), 0);
    ASSERT_EQ((size_t)legacyDec.getDataLen(), stream.size());
    EXPECT_EQ(std::memcmp(legacyDec.getBuffer(), stream.data(), stream.size()), 0);
}
