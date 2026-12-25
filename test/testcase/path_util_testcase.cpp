/*
 * path_util_testcase.cpp - Test cases for path utility functionality
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include "gtest/gtest.h"
#include "utils/path_util.h"
#include <unistd.h>
#include <limits.h>
#include <htslib/bgzf.h>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

// Get the directory where the current binary is located
std::string getBinaryDir() {
    char path[PATH_MAX];
    ssize_t len = readlink("/proc/self/exe", path, sizeof(path) - 1);
    if (len != -1) {
        path[len] = '\0';
        std::string binaryPath(path);
        return binaryPath.substr(0, binaryPath.find_last_of('/'));
    }
    return "";
}

TEST(PathUtil, GetFileName0) {
    EXPECT_EQ(PathUtil::getFileName("io_writer.txt"), "io_writer.txt");
}

// TEST(PathUtil, GetAbsPath0) {
//     std::string binaryDir = getBinaryDir();
//     std::string expectedPath = binaryDir + "/io_writer.txt";
//     EXPECT_EQ(PathUtil::getAbsPath("./io_writer.txt", expectedPath), expectedPath);
// }

TEST(PathUtil, GetAbsPath1) {
    std::string binaryDir = getBinaryDir();
    std::string expectedPath = binaryDir + "/io_writer.txt";
    EXPECT_EQ(PathUtil::getAbsPath(expectedPath), expectedPath);
}

TEST(PathUtil, GetAbsPathWithBaseDir) {
    std::string binaryDir = getBinaryDir();
    std::string expectedPath = binaryDir + "/io_writer.txt";
    EXPECT_EQ(PathUtil::getAbsPath("./io_writer.txt", binaryDir), expectedPath);
}

// TEST(PathUtil, GetFileNameFromGz) {
//     EXPECT_EQ(PathUtil::getFileNameFromGz("../../data/GCA_000001405.29_GRCh38.p14_genomic.fna.gz"), "GCA_000001405.29_GRCh38.p14_genomic.fna");
// }

namespace {

std::string tempPath(const char* tag)
{
    char tmpl[PATH_MAX];
    std::snprintf(tmpl, sizeof(tmpl), "/tmp/pbgz-path-%s-XXXXXX", tag);
    const int fd = mkstemp(tmpl);
    if (fd >= 0) {
        close(fd);
    }
    return tmpl;
}

/* Deterministic, compressible payload: BAM-like text records. */
std::string samplePayload(size_t bytes)
{
    std::string out;
    out.reserve(bytes + 128);
    const std::string line = "r00000001\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n";
    while (out.size() < bytes) {
        out += line;
    }
    return out;
}

}  // namespace

TEST(PathUtil, EstimatesBgzfUncompressedSize)
{
    const std::string path = tempPath("bgzf");
    ASSERT_FALSE(path.empty());
    const std::string payload = samplePayload(1u << 20);
    {
        BGZF* f = bgzf_open(path.c_str(), "w");
        ASSERT_NE(nullptr, f);
        ASSERT_GT(bgzf_write(f, payload.data(), payload.size()), 0);
        ASSERT_EQ(0, bgzf_close(f));
    }

    const int64_t estimated = PathUtil::estimateGzUncompressedSize(path);
    /* The head sample extrapolates; allow a small ratio variance. */
    EXPECT_GT(estimated, 0);
    EXPECT_NEAR((double)payload.size(), (double)estimated, (double)payload.size() * 0.02);
    unlink(path.c_str());
}

TEST(PathUtil, BgzfEstimateRejectsPlainAndMissingFiles)
{
    const std::string path = tempPath("plain");
    ASSERT_FALSE(path.empty());
    {
        std::FILE* f = std::fopen(path.c_str(), "wb");
        ASSERT_NE(nullptr, f);
        const std::string payload = samplePayload(1u << 16);
        ASSERT_EQ(payload.size(), std::fwrite(payload.data(), 1, payload.size(), f));
        std::fclose(f);
    }
    EXPECT_EQ(0, PathUtil::estimateGzUncompressedSize(path));
    /* The gzip trailer reader must not treat the last four text bytes as ISIZE. */
    EXPECT_EQ(0, PathUtil::getGzUncompressedSize(path));
    EXPECT_EQ(0, PathUtil::estimateGzUncompressedSize("/no/such/file.bam"));
    EXPECT_EQ(0, PathUtil::getGzUncompressedSize("/no/such/file.bam"));
    unlink(path.c_str());
}
