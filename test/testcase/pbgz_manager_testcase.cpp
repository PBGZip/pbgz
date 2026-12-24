/*
 * pbgz_manager_testcase.cpp - unit tests for PbgzManager helpers.
 */
#include <gtest/gtest.h>

#include <string>

#include "coder/coder.h"
#include "io_block.h"
#include "pbgz_manager.h"

TEST(PbgzManagerTest, VersionAndProgressState)
{
    PbgzManager &m = PbgzManager::getInstance();
    EXPECT_EQ("2.2.0", m.getVersion());
    const std::vector<char> ver = m.getVersionAsArray();
    ASSERT_EQ(3u, ver.size());
    EXPECT_EQ(2, ver[0]);
    EXPECT_EQ(2, ver[1]);
    EXPECT_EQ(0, ver[2]);

    m.setCurrentInputFile("input.pbgz");
    EXPECT_EQ("input.pbgz", m.getCurrentInputFile());

    m.setProgressEnabled(true);
    EXPECT_TRUE(m.isProgressEnabled());
    m.setProgressEnabled(false);
    EXPECT_FALSE(m.isProgressEnabled());
}

TEST(PbgzManagerTest, DataCountersAndFileTypeAreSilentWhenProgressOff)
{
    PbgzManager &m = PbgzManager::getInstance();
    m.setProgressEnabled(false);

    RoughIOBlock block(1024);
    block.setDataLen(100);
    block.setMetaLen(25);
    const uint64_t readBefore = m.getTotalReadLen();
    const uint64_t writeBefore = m.getTotalWriteLen();
    m.updateReadDataLen(&block);
    m.updateWriteDataLen(&block);
    EXPECT_EQ(readBefore + 100, m.getTotalReadLen());
    EXPECT_EQ(writeBefore + 125, m.getTotalWriteLen());
    m.printFileType(SAM);
}

TEST(PbgzManagerTest, HelperFunctions)
{
    EXPECT_EQ(0, powerof2Proximal(0));
    EXPECT_EQ(1, powerof2Proximal(1));
    EXPECT_EQ(2, powerof2Proximal(3));
    EXPECT_EQ(512, powerof2Proximal(1000));

    coderLog(coder_ns::DEBUGGING, "debug");
    coderLog(coder_ns::INFO, "info");
    coderLog(coder_ns::WARNING, "warning");
    coderLog(coder_ns::ERROR, "error");
    coderLog(coder_ns::FATAL, "fatal");
    coderLog(9999, "unknown");

    PbgzManager::getInstance().addOutputFile("/tmp/pbgz_manager_test_output");
}
