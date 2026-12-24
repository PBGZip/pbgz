/*
 * pbgz_index_testcase.cpp - direct unit tests for SamIndex/BlockPosition.
 */
#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <set>
#include <string>

#include "pbgz_index.h"

namespace {

std::string readAll(const std::string &path)
{
    std::ifstream in(path);
    return std::string(std::istreambuf_iterator<char>(in),
                       std::istreambuf_iterator<char>());
}

}  // namespace

TEST(PbgzIndexTest, BlockPositionSetAndMissing)
{
    BlockPosition &bp = BlockPosition::getInstance();
    bp.setBlockPosition(7, 1234);
    EXPECT_EQ(1234, bp.getBlockPosition(7));
    EXPECT_EQ(-1, bp.getBlockPosition(8));
    EXPECT_EQ(1u, bp.getBlockPosition().count(7));
}

TEST(PbgzIndexTest, AddLookupAndEmptyChromosome)
{
    SamIndex idx;
    idx.addSamIndex(0, 1, 10, 1, 100);
    idx.addSamIndex(0, 50, 20, 2, 200);
    idx.addSamIndex(0, 100, 30, 3, 300);
    idx.addSamIndex(1, 1, 5, 4, 400);

    std::set<std::pair<uint32_t, int64_t>> blocks;
    EXPECT_EQ(3, idx.getSamBlockByRef(0, 0, 0, blocks));
    EXPECT_EQ(3u, blocks.size());

    /* Legacy rows without an end position are conservative, so the row at 1 is
       included along with the rows at 50 and 100. */
    EXPECT_EQ(3, idx.getSamBlockByRef(0, 50, 100, blocks));
    ASSERT_EQ(3u, blocks.size());
    EXPECT_EQ(1u, blocks.begin()->first);
    EXPECT_EQ(300, blocks.rbegin()->second);

    EXPECT_EQ(0, idx.getSamBlockByRef(2, 1, 10, blocks));
    EXPECT_TRUE(blocks.empty());

    EXPECT_EQ(3, idx.getSamBlockByRef(0, 40, 110, blocks));
}

TEST(PbgzIndexTest, DumpLoadAndOffsetUpdate)
{
    const std::string path = "/tmp/pbgz_index_direct.pbgzi";
    std::remove(path.c_str());

    SamIndex idx;
    idx.addSamIndex(0, 10, 2, 5, 0);
    idx.addSamIndex(1, 20, 3, 6, 0);
    idx.dumpToFile(const_cast<std::string &>(path));
    EXPECT_NE(std::string::npos, readAll(path).find("0\t10\t2\t5"));

    BlockPosition::getInstance().setBlockPosition(5, 1111);
    BlockPosition::getInstance().setBlockPosition(6, 2222);
    idx.updateFileOffsetsFromBlockPosition();
    EXPECT_EQ(1111, idx.getSamIndexList().at(0).at(0).fileOffset);
    EXPECT_EQ(2222, idx.getSamIndexList().at(1).at(0).fileOffset);

    SamIndex loaded;
    std::string mutablePath = path;
    loaded.loadFromFile(mutablePath);
    ASSERT_EQ(2u, loaded.getSamIndexList().size());
    EXPECT_EQ(10, loaded.getSamIndexList().at(0).at(0).referenceMapPos);
    EXPECT_EQ(20, loaded.getSamIndexList().at(1).at(0).referenceMapPos);

    loaded.clear();
    EXPECT_TRUE(loaded.getSamIndexList().empty());
    std::remove(path.c_str());
}

TEST(PbgzIndexTest, StatsDumpLoadClearAndStaleRemoval)
{
    const std::string path = "/tmp/pbgz_index_stats_direct.stats";
    std::remove(path.c_str());

    SamIndex idx;
    idx.addStat(0, true);
    idx.addStat(0, true);
    idx.addStat(0, false);
    idx.addStat(1, false);
    idx.addNoCoord();
    idx.dumpStatsToFile(path);

    const std::string dumped = readAll(path);
    EXPECT_NE(std::string::npos, dumped.find("0\t2\t1"));
    EXPECT_NE(std::string::npos, dumped.find("1\t0\t1"));
    EXPECT_NE(std::string::npos, dumped.find("*\t1"));

    SamIndex loaded;
    ASSERT_TRUE(loaded.loadStatsFromFile(path));
    loaded.dumpStatsToFile(path + ".again");
    EXPECT_EQ(readAll(path), readAll(path + ".again"));
    loaded.clearStats();
    loaded.dumpStatsToFile(path + ".again");
    EXPECT_FALSE(std::ifstream(path + ".again").good());
    EXPECT_FALSE(loaded.loadStatsFromFile("/no/such/stats/file"));

    EXPECT_FALSE(idx.loadStatsFromFile("/no/such/stats/file"));
    std::remove(path.c_str());
}

TEST(PbgzIndexTest, LoadIgnoresMalformedLines)
{
    const std::string path = "/tmp/pbgz_index_malformed.pbgzi";
    {
        std::ofstream out(path);
        out << "0\t1\t2\t3\t4\n";
        out << "bad line\n";
        out << "1\t2\t3\n";
        out << "\n";
        out << "1\t10\t3\t7\t8\n";
    }
    SamIndex idx;
    std::string mutablePath = path;
    idx.loadFromFile(mutablePath);
    EXPECT_EQ(2u, idx.getSamIndexList().size());
    std::remove(path.c_str());
}
