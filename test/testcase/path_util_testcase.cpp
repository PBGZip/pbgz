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