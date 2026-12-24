/*
 * fc_coder_testcase.cpp - Test cases for FC coder
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <gtest/gtest.h>
#include <fstream>
#include <string>
#include <vector>

#include "coder_fc.h"
#include "seq_coder_probe.h"
#include "utils/memory_util.h"

class FcCoderTest : public ::testing::Test {
public:
    void SetUp() override {
        coder_ns::register_alloc_proc(MemoryUtil::safeAlloc<uint8_t>);
        coder_ns::register_realloc_proc(MemoryUtil::safeRealloc<uint8_t>);
        coder_ns::register_free_func(MemoryUtil::safeFree<void>);
     }

    void TearDown() override { 

    }
};

TEST_F(FcCoderTest, FcDecodeText) {
    uint32_t length = 2 << 20; 
    uint8_t* pOut =static_cast<uint8_t*>(malloc(length));
    coder_io*  fcIo = new coder_io(pOut, length);
    coder_fc*  fcCoder = new coder_fc(fcIo);
    const char* text = "1212121212112121212112121212121221212121212121211212121";
    fcCoder->encode_line((uint8_t*)text, strlen(text));
    EXPECT_EQ(19, fcIo->data_len);
    delete fcCoder;
    delete fcIo;
    free(pOut);
}

TEST_F(FcCoderTest, FcDecodeRandom) {
    uint32_t length = 10 << 20; 
    uint8_t* pOut =static_cast<uint8_t*>(malloc(length));
    coder_io*  fcIo = new coder_io(pOut, length);
    coder_fc*  fcCoder = new coder_fc(fcIo);
    std::ifstream urandom("/dev/urandom", std::ios::binary);
    uint32_t count = 1024;
    std::vector<unsigned char> buffer(count);
    urandom.read(reinterpret_cast<char*>(buffer.data()), count);
    if (!urandom) {
        throw std::runtime_error("Read data from /dev/urandom failed.");
    }
    fcCoder->encode_line(buffer.data(), count);
    EXPECT_LT(1024, fcIo->data_len);
    delete fcCoder;
    delete fcIo;
    free(pOut);
}

TEST_F(FcCoderTest, FcDnaProfileRoundTrip) {
    coder_ns::initFcCoder();
    const size_t n = 65536;
    std::vector<uint8_t> in(n);
    uint32_t x = 0x12345678u;
    for (size_t i = 0; i < n; ++i) {
        x = x * 1664525u + 1013904223u;
        in[i] = (uint8_t)"ACGT"[(x >> 30) & 3u];
    }
    const size_t cap = n * 2 + 65536;
    std::vector<uint8_t> packed(cap);
    coder_err_sink sink;
    coder_io encIo(packed.data(), (int32_t)cap, &sink, "dna-fc-enc");
    encIo.meta["fcdna"] = 1;
    coder_fc encoder(&encIo);
    encoder.encode_line(in.data(), (uint32_t)n);
    encoder.encode_flush();
    ASSERT_TRUE(sink.ok());
    ASSERT_GT(encIo.data_len, 0);
    EXPECT_EQ(packed[0], 6);   /* ACGT profile with packed MTF header */

    coder_err_sink decSink;
    coder_io decIo(packed.data(), encIo.data_len, &decSink, "dna-fc-dec");
    decIo.meta["coder"] = encIo.meta;
    decIo.meta["dstlen"] = encIo.data_len;
    std::vector<uint8_t> out(n);
    coder_fc decoder(&decIo);
    EXPECT_EQ(decoder.decode_line(out.data(), (uint32_t)n), (int32_t)n);
    EXPECT_TRUE(decSink.ok());
    EXPECT_EQ(out, in);
}

TEST_F(FcCoderTest, FcDnaCodesProfileRoundTrip) {
    coder_ns::initFcCoder();
    const size_t n = 32768;
    std::vector<uint8_t> in(n);
    uint32_t x = 0x9e3779b9u;
    for (size_t i = 0; i < n; ++i) {
        x ^= x << 13; x ^= x >> 17; x ^= x << 5;
        in[i] = (uint8_t)(x & 3u);
    }
    const size_t cap = n * 2 + 65536;
    std::vector<uint8_t> packed(cap);
    coder_err_sink sink;
    coder_io encIo(packed.data(), (int32_t)cap, &sink, "dna-fc-codes-enc");
    encIo.meta["fcdna"] = 1;
    coder_fc encoder(&encIo);
    encoder.encode_line(in.data(), (uint32_t)n);
    encoder.encode_flush();
    ASSERT_TRUE(sink.ok());
    ASSERT_GT(encIo.data_len, 0);
    EXPECT_EQ(packed[0], 5);   /* 0..3 profile with packed MTF header */

    coder_err_sink decSink;
    coder_io decIo(packed.data(), encIo.data_len, &decSink, "dna-fc-codes-dec");
    decIo.meta["coder"] = encIo.meta;
    decIo.meta["dstlen"] = encIo.data_len;
    std::vector<uint8_t> out(n);
    coder_fc decoder(&decIo);
    EXPECT_EQ(decoder.decode_line(out.data(), (uint32_t)n), (int32_t)n);
    EXPECT_TRUE(decSink.ok());
    EXPECT_EQ(out, in);
}

TEST_F(FcCoderTest, SeqDecideCoderTiers) {
    const uint64_t large = 8ull << 30;
    /* Small/medium files: FC gate 3%, ctx gate 5%. */
    EXPECT_EQ(seqDecideCoder(9500, 9000, 10000, 1), CoderType::FC);
    EXPECT_EQ(seqDecideCoder(9800, 9450, 10000, 1), CoderType::ARITH_CTX);
    EXPECT_EQ(seqDecideCoder(9800, 9550, 10000, 1), CoderType::ARITH_K);
    /* Large files: FC gate 6%, ctx gate 4%. */
    EXPECT_EQ(seqDecideCoder(9500, 9000, 10000, large), CoderType::ARITH_CTX);
    EXPECT_EQ(seqDecideCoder(9350, 9500, 10000, large), CoderType::FC);
    EXPECT_EQ(seqDecideCoder(9500, 9650, 10000, large), CoderType::ARITH_K);
    EXPECT_EQ(seqDecideCoder(9600, 9500, 10000, large), CoderType::ARITH_CTX);
}