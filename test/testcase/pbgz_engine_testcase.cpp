/*
 * pbgz_engine_testcase.cpp - engine setup tests that do not run a full job.
 */
#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <string>

#include "compress_engine.h"
#include "pbgz/pbgz.h"
#include "pbgz_types.h"

TEST(PbgzEngineTest, StdoutCompressUsesStreamingWriterAndDisablesIndex)
{
    const std::string input = "/tmp/pbgz_engine_stdout.sam";
    {
        std::ofstream out(input);
        out << "@HD\tVN:1.6\tSO:coordinate\n"
            << "@SQ\tSN:chr1\tLN:1000\n"
            << "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n";
    }

    PbgzParameter para;
    para.inputFile = input;
    para.outputFile = STDOUT;
    para.libraryMode = true;
    para.quiet = true;
    para.threadNum = 1;
    para.srcFileType = PBGZ_SRC_SAM;
    para.isMakeIndex = true;

    {
        CompressEngine engine(para);
        EXPECT_TRUE(engine.writesPbgzContainer());
        ASSERT_EQ(0, engine.init());
        EXPECT_FALSE(engine.getParameter().isMakeIndex);
    }

    std::remove(input.c_str());
}
