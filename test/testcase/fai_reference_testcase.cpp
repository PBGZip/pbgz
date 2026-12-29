/*
 * fai_reference_testcase.cpp - CRAM-style FAI/GZI reference index tests
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 */

#include <gtest/gtest.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <thread>
#include <vector>
#include <htslib/bgzf.h>

#include "reference.h"
#include "utils/path_util.h"

namespace {

std::string wrapLines(const std::string& bases, size_t width)
{
    std::string out;
    for (size_t i = 0; i < bases.size(); i += width) {
        out += bases.substr(i, width);
        out += '\n';
    }
    return out;
}

} // namespace

class FaiReferenceTest : public ::testing::Test {
protected:
    void SetUp() override {
        dir_ = "fai_reference_test_dir";
        std::filesystem::remove_all(dir_);
        std::filesystem::create_directories(dir_);

        s1_ = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA";  // 45 bases
        s2_ = "TTTTCCCCAAAAGGGGNNNNACGTAC";                     // 25 bases

        fastaText_ = ">chr1 description\n" + wrapLines(s1_, 10) +
                     ">chr2\n" + wrapLines(s2_, 10);
        fastaPath_ = dir_ + "/ref.fa";
        {
            std::ofstream out(fastaPath_, std::ios::binary);
            out << fastaText_;
        }

        const std::string header1 = ">chr1 description\n";
        const std::string header2 = ">chr2\n";
        const std::string body1 = wrapLines(s1_, 10);
        const size_t off1 = header1.size();
        const size_t off2 = header1.size() + body1.size() + header2.size();
        faiText_ = "chr1\t" + std::to_string(s1_.size()) + "\t" + std::to_string(off1) +
                   "\t10\t11\n" +
                   "chr2\t" + std::to_string(s2_.size()) + "\t" + std::to_string(off2) +
                   "\t10\t11\n";
        faiPath_ = fastaPath_ + ".fai";
        {
            std::ofstream out(faiPath_, std::ios::binary);
            out << faiText_;
        }

        bgzfPath_ = dir_ + "/ref.fa.gz";
        gziPath_ = bgzfPath_ + ".gzi";
        {
            BGZF* fp = bgzf_open(bgzfPath_.c_str(), "w");
            ASSERT_NE(fp, nullptr);
            ASSERT_EQ((ssize_t)fastaText_.size(),
                      bgzf_write(fp, fastaText_.data(), fastaText_.size()));
            ASSERT_EQ(0, bgzf_close(fp));
            // A single BGZF block needs no non-initial GZI entries.
            FILE* gzi = fopen(gziPath_.c_str(), "wb");
            ASSERT_NE(gzi, nullptr);
            const uint64_t zero = 0;
            ASSERT_EQ(1u, fwrite(&zero, sizeof(zero), 1, gzi));
            fclose(gzi);
        }
        bgzfFaiPath_ = bgzfPath_ + ".fai";
        {
            std::ofstream out(bgzfFaiPath_, std::ios::binary);
            out << faiText_;
        }
    }

    void TearDown() override {
        std::filesystem::remove_all(dir_);
    }

    std::string dir_;
    std::string s1_;
    std::string s2_;
    std::string fastaText_;
    std::string faiText_;
    std::string fastaPath_;
    std::string faiPath_;
    std::string bgzfPath_;
    std::string bgzfFaiPath_;
    std::string gziPath_;
};

TEST_F(FaiReferenceTest, PlainFaiDemandMatchesFullReference) {
    Reference full(fastaPath_, 1);
    ASSERT_TRUE(full.makeIndex());

    Reference demand(fastaPath_, 1);
    demand.setFaiFile(faiPath_);
    demand.setDemandMode(true);
    ASSERT_TRUE(demand.makeSquashIndex());
    EXPECT_TRUE(demand.loadedFromFaiFile());
    EXPECT_EQ(demand.getSquash(), nullptr);
    ASSERT_TRUE(Reference::isFaiFile(faiPath_));
    EXPECT_FALSE(Reference::isFaiFile(fastaPath_));
    EXPECT_EQ(demand.getSquashLength(), full.getSquashLength());
    ASSERT_EQ(demand.getSequences().size(), full.getSequences().size());
    for (size_t i = 0; i < full.getSequences().size(); ++i) {
        EXPECT_EQ(demand.getSequences()[i].name, full.getSequences()[i].name);
        EXPECT_EQ(demand.getSequences()[i].offset, full.getSequences()[i].offset);
        EXPECT_EQ(demand.getSequences()[i].length, full.getSequences()[i].length);
    }

    const uint64_t total = s1_.size() + s2_.size();
    uint8_t fullActg[64], demandActg[64];
    uint8_t fullBits[64], demandBits[64];
    for (uint64_t pos = 0; pos < total; pos += 7) {
        const uint32_t len = (uint32_t)std::min<uint64_t>(19, total - pos);
        full.getStretchActg(fullActg, len, pos);
        demand.getStretchActg(demandActg, len, pos);
        EXPECT_EQ(0, memcmp(fullActg, demandActg, len)) << "actg pos=" << pos;
        full.getStretch2Bits1Char(fullBits, len, pos);
        demand.getStretch2Bits1Char(demandBits, len, pos);
        EXPECT_EQ(0, memcmp(fullBits, demandBits, len)) << "2bit pos=" << pos;
    }
    // Explicitly cover a range crossing the chr1/chr2 boundary.
    full.getStretchActg(fullActg, 15, s1_.size() - 5);
    demand.getStretchActg(demandActg, 15, s1_.size() - 5);
    EXPECT_EQ(0, memcmp(fullActg, demandActg, 15));
}

TEST_F(FaiReferenceTest, BgzfFaiDemandMatchesFullReference) {
    ASSERT_TRUE(PathUtil::isBgzfFile(bgzfPath_));
    EXPECT_FALSE(PathUtil::isBgzfFile(fastaPath_));

    Reference full(bgzfPath_, 1);
    ASSERT_TRUE(full.makeIndex());

    Reference demand(bgzfPath_, 1);
    demand.setFaiFile(bgzfFaiPath_);
    demand.setGziFile(gziPath_);
    demand.setDemandMode(true);
    ASSERT_TRUE(demand.makeSquashIndex());
    EXPECT_TRUE(demand.loadedFromFaiFile());
    EXPECT_EQ(demand.getSquash(), nullptr);
    EXPECT_EQ(demand.getSquashLength(), full.getSquashLength());

    const uint64_t total = s1_.size() + s2_.size();
    uint8_t expected[64], got[64];
    for (uint64_t pos = 0; pos < total; pos += 5) {
        const uint32_t len = (uint32_t)std::min<uint64_t>(17, total - pos);
        full.getStretchActg(expected, len, pos);
        demand.getStretchActg(got, len, pos);
        EXPECT_EQ(0, memcmp(expected, got, len)) << "actg pos=" << pos;
        full.getStretch2Bits1Char(expected, len, pos);
        demand.getStretch2Bits1Char(got, len, pos);
        EXPECT_EQ(0, memcmp(expected, got, len)) << "2bit pos=" << pos;
    }
}

TEST_F(FaiReferenceTest, FaiNonDemandLoadsFullSquash) {
    Reference full(fastaPath_, 1);
    ASSERT_TRUE(full.makeIndex());

    Reference indexed(fastaPath_, 1);
    indexed.setFaiFile(faiPath_);
    ASSERT_TRUE(indexed.makeSquashIndex());
    EXPECT_TRUE(indexed.loadedFromFaiFile());
    ASSERT_NE(indexed.getSquash(), nullptr);
    ASSERT_EQ(indexed.getSquashLength(), full.getSquashLength());
    EXPECT_EQ(0, memcmp(indexed.getSquash(), full.getSquash(), full.getSquashLength()));
    EXPECT_EQ(indexed.getFastaChecksum(), full.getFastaChecksum());
}

TEST_F(FaiReferenceTest, ConcurrentDemandReadsMatchFullReference) {
    Reference full(fastaPath_, 1);
    ASSERT_TRUE(full.makeIndex());
    Reference demand(fastaPath_, 4);
    demand.setFaiFile(faiPath_);
    demand.setDemandMode(true);
    ASSERT_TRUE(demand.makeSquashIndex());

    const uint64_t total = s1_.size() + s2_.size();
    std::atomic<bool> failed(false);
    std::vector<std::thread> readers;
    for (uint32_t tid = 0; tid < 8; ++tid) {
        readers.emplace_back([&, tid]() {
            uint8_t expected[32], got[32];
            for (uint64_t step = 0; step < 200 && !failed.load(); ++step) {
                const uint64_t pos = (tid * 37 + step * 11) % total;
                const uint32_t len = (uint32_t)std::min<uint64_t>(17, total - pos);
                full.getStretchActg(expected, len, pos);
                demand.getStretchActg(got, len, pos);
                if (memcmp(expected, got, len) != 0) {
                    failed.store(true);
                    break;
                }
                full.getStretch2Bits1Char(expected, len, pos);
                demand.getStretch2Bits1Char(got, len, pos);
                if (memcmp(expected, got, len) != 0) {
                    failed.store(true);
                    break;
                }
            }
        });
    }
    for (auto& reader : readers) {
        reader.join();
    }
    EXPECT_FALSE(failed.load());
}

TEST_F(FaiReferenceTest, ConcurrentDemandReadsAcrossBlocksMatchFullReference) {
    /* Exceed one 4 MB squash block (16,777,216 bases) so readers touch two
       independent demand blocks at the same time. */
    const size_t basesCount = (4u << 20) * 4 + 4096;
    const std::string path = dir_ + "/two_blocks.fa";
    const std::string faiPath = path + ".fai";
    static const char pattern[] = "ACGTNACGTN";
    {
        std::ofstream out(path, std::ios::binary);
        out << ">chr1\n";
        char line[81];
        for (size_t i = 0; i < basesCount; i += 80) {
            const size_t n = std::min<size_t>(80, basesCount - i);
            for (size_t j = 0; j < n; ++j) {
                line[j] = pattern[(i + j) % 10];
            }
            out.write(line, (std::streamsize)n);
            out.put('\n');
        }
    }
    {
        std::ofstream out(faiPath, std::ios::binary);
        out << "chr1\t" << basesCount << "\t6\t80\t81\n";
    }

    Reference full(path, 1);
    ASSERT_TRUE(full.makeSquashIndex());
    Reference demand(path, 4);
    demand.setFaiFile(faiPath);
    demand.setDemandMode(true);
    ASSERT_TRUE(demand.makeSquashIndex());
    ASSERT_EQ(demand.getSquashLength(), full.getSquashLength());
    EXPECT_EQ(demand.getSquash(), nullptr);
    EXPECT_GT(demand.getSquashLength(), (int64_t)(4u << 20));

    const uint64_t blockBases = (uint64_t)(4u << 20) * 4;
    const uint64_t positions[] = {
        0, blockBases - 7, blockBases - 1, blockBases, blockBases + 1,
        blockBases + 17, (uint64_t)basesCount - 19, (uint64_t)basesCount - 1
    };
    std::atomic<bool> failed(false);
    std::vector<std::thread> readers;
    for (size_t tid = 0; tid < 8; ++tid) {
        readers.emplace_back([&, tid]() {
            uint8_t expected[32], got[32];
            for (size_t step = 0; step < 64 && !failed.load(); ++step) {
                const uint64_t pos = positions[(step + tid) % 8];
                const uint32_t len = (uint32_t)std::min<uint64_t>(
                    (step % 4 == 0) ? 24 : 7, (uint64_t)basesCount - pos);
                if (len == 0) continue;
                full.getStretchActg(expected, len, pos);
                demand.getStretchActg(got, len, pos);
                if (memcmp(expected, got, len) != 0) {
                    failed.store(true);
                    break;
                }
                full.getStretch2Bits1Char(expected, len, pos);
                demand.getStretch2Bits1Char(got, len, pos);
                if (memcmp(expected, got, len) != 0) {
                    failed.store(true);
                    break;
                }
            }
        });
    }
    for (auto& reader : readers) {
        reader.join();
    }
    EXPECT_FALSE(failed.load());
}

TEST_F(FaiReferenceTest, DemandMaterializeMatchesFullAndSanitizesMatchedRanges) {
    Reference full(fastaPath_, 4);
    ASSERT_TRUE(full.makeSquashIndex());

    Reference demand(fastaPath_, 4);
    demand.setFaiFile(faiPath_);
    demand.setDemandMode(true);
    demand.setDemandTrackMatched(true);
    ASSERT_TRUE(demand.makeSquashIndex());
    EXPECT_EQ(demand.getSquash(), nullptr);

    uint8_t got[8];
    demand.getStretch2Bits1Char(got, 8, 0);
    demand.updateMatchedGene(0, 8);  /* first 8 bases = first 2 squash bytes */

    ASSERT_TRUE(demand.materializeDemandSquash());
    ASSERT_NE(demand.getSquash(), nullptr);
    ASSERT_EQ(demand.getSquashLength(), full.getSquashLength());
    EXPECT_EQ(0, memcmp(full.getSquash(), demand.getSquash(), full.getSquashLength()));

    const int64_t len = full.getSquashLength();
    demand.sanitizeRefSquash(0, len);
    ASSERT_GE(len, 3);
    EXPECT_EQ(0, memcmp(full.getSquash(), demand.getSquash(), 2));
    for (int64_t i = 2; i < len; ++i) {
        EXPECT_EQ(0, demand.getSquash()[i]) << "byte " << i;
    }
    /* Repeated materialization is a no-op. */
    EXPECT_TRUE(demand.materializeDemandSquash());
}

TEST_F(FaiReferenceTest, TailSanitizeZeroesUnloadedLazyBlockWithoutMaterializing) {
    const size_t basesCount = (4u << 20) * 4 + 4096;  /* > 1 squash block */
    const std::string path = dir_ + "/tail_zero.fa";
    const std::string faiPath = path + ".fai";
    static const char pattern[] = "ACGTNACGTN";
    {
        std::ofstream out(path, std::ios::binary);
        out << ">chr1\n";
        char line[81];
        for (size_t i = 0; i < basesCount; i += 80) {
            const size_t n = std::min<size_t>(80, basesCount - i);
            for (size_t j = 0; j < n; ++j) line[j] = pattern[(i + j) % 10];
            out.write(line, (std::streamsize)n);
            out.put('\n');
        }
    }
    {
        std::ofstream out(faiPath, std::ios::binary);
        out << "chr1\t" << basesCount << "\t6\t80\t81\n";
    }

    Reference full(path, 1);
    ASSERT_TRUE(full.makeSquashIndex());
    Reference demand(path, 4);
    demand.setFaiFile(faiPath);
    demand.setDemandMode(true);
    demand.setDemandTrackMatched(true);
    ASSERT_TRUE(demand.makeSquashIndex());

    uint8_t got[8];
    demand.getStretch2Bits1Char(got, 8, 0);
    demand.updateMatchedGene(0, 8);

    /* Only the first lazy block was loaded; the second block must be zeroed
       by sanitize without being read or materialized. */
    EXPECT_EQ(demand.getSquash(), nullptr);
    const uint8_t* packed = demand.getPackingSquash();
    ASSERT_NE(packed, nullptr);
    ASSERT_EQ(demand.getSquashLength(), full.getSquashLength());
    demand.sanitizeRefSquash(0, demand.getSquashLength());
    EXPECT_EQ(0, memcmp(full.getSquash(), packed, 2));
    for (int64_t i = 2; i < demand.getSquashLength(); ++i) {
        EXPECT_EQ(0, packed[i]) << "byte " << i;
    }
    EXPECT_EQ(demand.getSquash(), nullptr);
}
