
/*
 * sam_actuator_testcase.cpp - Test cases for SAM actuator functionality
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
#include <cstdint>
#include <cstdio>
#include <cctype>
#include <map>
#include <random>
#include <utility>

#define private public
#include "sam_actuator.h"
#include "coder/coder_json.h"
#include "codec_selector.h"
#include "sam_info.h"
#include <io_wrapper.h>
#include <block_wrapper.h>
#include "config_manager.h"
#include <compress_engine.h>
#undef private

namespace SamTestData {
    const std::string testSamFile = "test.sam";
    const std::string testFastqFile = "test.fa";
    const uint32_t MAX_BLOCK_SIZE = 8 << 20;
};

class SamActuatorTest : public ::testing::Test {
public:
    // Prepare data objects for testing
	void SetUp() override {
        coder_ns::register_alloc_proc(MemoryUtil::safeAlloc<uint8_t>);
        coder_ns::register_realloc_proc(MemoryUtil::safeRealloc<uint8_t>);
        coder_ns::register_free_func(MemoryUtil::safeFree<void>);
        coder_ns::initFcCoder();

        // Ensure SamInfo state is clean
        SamInfo::getInstance().clearChromosomeInfo();
        SamInfo::getInstance().resetChrIdCounter();

		pInBlock = new RoughIOBlock(SamTestData::MAX_BLOCK_SIZE);
        pOutBlock = new RoughIOBlock(SamTestData::MAX_BLOCK_SIZE);

        generateSamFile(SamTestData::testSamFile);

        ConfigManager::getInstance().logLevel = LogLevel::WARNING;
	}

	// Clean up resources
	void TearDown() override {
		if (pInBlock != nullptr) {
			delete pInBlock;
            pInBlock = nullptr;
        }
        if (pOutBlock != nullptr) {
            delete pOutBlock;
            pOutBlock = nullptr;
        }
        // Clean up all potentially generated test files
        std::remove(SamTestData::testSamFile.c_str());
        std::remove("./test/test.sam");
        std::remove("../test/test.sam");
        std::remove("test_reference.fa");
        std::remove("./test/test_reference.fa");
        std::remove("../test/test_reference.fa");
	}

    void loadSamData(const std::string& filename) {
        pInBlock->reset();
        pOutBlock->reset();

        // Try multiple possible paths, starting with current directory and test directory
        std::vector<std::string> paths = {
            filename,           // current directory
            "./test/" + filename, // test directory
            "../test/" + filename // test directory above build directory
        };

        IOReader* pIoReader = nullptr;
        for (const auto& path : paths) {
            pIoReader = new FileReader(path);
            if (pIoReader->openIO() == 0) {
                break;
            }
            delete pIoReader;
            pIoReader = nullptr;
        }

        if (pIoReader == nullptr) {
            // If all paths fail, use test_data/test.sam as final fallback
            pIoReader = new FileReader("test_data/test.sam");
            if (pIoReader->openIO() != 0) {
                delete pIoReader;
                return; // Cannot open file
            }
        }

        /*
         * Load the whole block directly from the raw content (including the @SQ header) and
         * record newline positions. Since the reader separates the header into its own block,
         * the actuator tests need a complete, self-contained block with the header included.
         */
        const size_t blockSize = pInBlock->getBlockSize();
        const size_t readLen = pIoReader->readIO(pInBlock->getBuffer(), blockSize);
        pInBlock->setDataLen((int64_t)readLen);
        pInBlock->setBlockType(SAM);
        std::vector<size_t>& npos = pInBlock->getNpos();
        const char* buf = reinterpret_cast<const char*>(pInBlock->getBuffer());
        for (size_t i = 0; i < readLen; ++i) {
            if (buf[i] == '\n') {
                npos.push_back(i);
            }
        }

        delete pIoReader;
    }

    void generateSamFile(const std::string& filename) {
        // Directly write real SAM data from test_data, not reading from file
        std::ofstream file(filename);
        if (!file.is_open()) {
            // If cannot open in current directory, try to create in test directory
            std::string testPath = "./test/" + filename;
            file.open(testPath);
            if (!file.is_open()) {
                // If still fails, try to create in build directory
                testPath = "../test/" + filename;
                file.open(testPath);
            }
        }

        if (!file.is_open()) {
            return; // Cannot create file
        }

        // Generate standard SAM file content, all records are 76bp length
        file << "@HD\tVN:1.6\tSO:coordinate\n";
        file << "@SQ\tSN:chr1\tLN:340\n";
        file << "@SQ\tSN:chr2\tLN:338\n";
        file << "@SQ\tSN:chr3\tLN:339\n";
        file << "@SQ\tSN:chr4\tLN:339\n";
        file << "@SQ\tSN:chrX\tLN:340\n";
        file << "@SQ\tSN:chrY\tLN:339\n";
        file << "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188\tCL:bwa mem test_data/reference.fa test_data/test_reads.fastq\n";

        // All records are 76M, sequence length and quality values are both 76
        file << "read1_11.1\t0\tchr1\t1\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:1\tMD:Z:75A0\tAS:i:75\tXS:i:0\n";
        file << "read3_11.2\t0\tchr1\t153\t60\t74M\t*\t0\t0\tGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCCGCAAG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!T!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:3\tMD:Z:37C37C0\tAS:i:72\tXS:i:0\n";
        file << "read4_11.3\t0\tchr2\t1\t60\t76M\t*\t0\t0\tAATTAAATTTAAATTTCCGGAAATTAAATTTAAATTTCCGGAAATTAAATTTAAATTTCCGGACAATCGCCGGAAT\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!F!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";
        file << "read5_11.4\t0\tchr2\t77\t60\t76M\t*\t0\t0\tATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAACGCAATCGATCGA\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!K!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:1\tMD:Z:75A0\tAS:i:75\tXS:i:0\n";
        file << "read6_11.5\t16\tchr3\t1\t60\t76M\t*\t0\t0\tCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCACAATCGGCGGCCGAATC\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";
        file << "read7_11.6\t0\tchr3\t77\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATACGCAATCGGCGGCCGAT\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:1\tMD:Z:74A0\tAS:i:75\tXS:i:0\n";
        file << "read8_11.7\t16\tchr4\t1\t60\t76M\t*\t0\t0\tTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGGCAACAATCGGCGGCC\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";
        file << "read9_11.8\t0\tchrX\t1\t60\t76M\t*\t0\t0\tGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGACGCAATCGCCGGCCTAAT\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";
        file << "read10_11.9\t16\tchrY\t1\t60\t75M\t*\t0\t0\tAATTAAATTTAAATTTCCGGAAATTAAATTTAAATTTCCGGAAATTAAATTTAAACGCAATCGCCGGCCTTGTTC\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";
        file << "read10_11.10\t16\tchrY\t1\t60\t75M\t*\t0\t0\tAATTAAATTTAAATTTCCGGAAATTAAATTTAAATTTCCGGAAATTAAATTTAAACGCAATCGCCGGCCTTGTTC\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";

        file.close();
    }

    void generateFasta(const std::string& filename) {
        std::ifstream srcFile("test_data/reference.fa");
        if (!srcFile.is_open()) {
            // If cannot open test_data/reference.fa, generate reference genome with real ATCG sequences
            std::ofstream file(filename);
            if (!file.is_open()) {
                std::string testPath = "./test/" + filename;
                file.open(testPath);
                if (!file.is_open()) {
                    testPath = "../test/" + filename;
                    file.open(testPath);
                }
            }

            if (!file.is_open()) {
                return; // Cannot create file
            }

            // Generate reference genome with real ATCG sequences
            file << ">chr1\n";
            for (int i = 0; i < 17; i++) {
                file << "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\n";
            }
            file << "ATCGATCGATCGATCGATCG\n";  // Pad to appropriate length

            file << ">chr2\n";
            for (int i = 0; i < 16; i++) {
                file << "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCT\n";
            }
            file << "GCTAGCTAGCTAGCTAGC\n";

            file << ">chr3\n";
            for (int i = 0; i < 17; i++) {
                file << "TACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n";
            }
            file << "TACGTACGTACGTACGTACGT\n";

            file << ">chr4\n";
            for (int i = 0; i < 17; i++) {
                file << "CATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC\n";
            }
            file << "CATGCATGCATGCATGCATGC\n";

            file << ">chrX\n";
            for (int i = 0; i < 17; i++) {
                file << "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC\n";
            }
            file << "ATGCATGCATGCATGCATGC\n";

            file << ">chrY\n";
            for (int i = 0; i < 17; i++) {
                file << "GCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATG\n";
            }
            file << "GCATGCATGCATGCATGCATG\n";

            file.close();
            return;
        }

            // If can open test_data/reference.fa, copy its content
        std::string content((std::istreambuf_iterator<char>(srcFile)),
                           std::istreambuf_iterator<char>());
        srcFile.close();

        std::ofstream file(filename);
        if (!file.is_open()) {
            std::string testPath = "./test/" + filename;
            file.open(testPath);
            if (!file.is_open()) {
                testPath = "../test/" + filename;
                file.open(testPath);
            }
        }

        if (!file.is_open()) {
            return; // Cannot create file
        }

        file << content;
        file.close();
    }

    // Create Reference object for testing
    Reference createTestReference() {
        std::string tempFastaFile = "test_reference.fa";
        generateFasta(tempFastaFile);
        Reference ref(tempFastaFile, 1);
        ref.makeIndex();
        return ref;
    }

protected:
    RoughIOBlock* pInBlock;
    RoughIOBlock* pOutBlock;

    // Mapping data for testing
    std::map<uint32_t, uint16_t> mappedFlag;
    std::map<uint32_t, uint64_t> mappedPos;
};

TEST_F(SamActuatorTest, testPreAnalysis) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);
    EXPECT_EQ(actuator.headEndLine, 8);  // Header has 8 lines (@HD, 6@SQ, 1@PG, may have other header lines)
    EXPECT_EQ(actuator.contentPos.size(), 10);  // Has 10 alignment records
}

TEST_F(SamActuatorTest, testPreAnalysisIdInvalid) {
    // Generate large SAM file for performance testing
    std::ofstream file("idinvlid_pre_analysis.sam");
    if (!file.is_open()) {
        return;
    }

    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:248956422\n";
    file << "@SQ\tSN:chr2\tLN:242193529\n";
    file << "@SQ\tSN:chr3\tLN:198295559\n";
    file << "@SQ\tSN:chr4\tLN:190214555\n";
    file << "@SQ\tSN:chr5\tLN:181538259\n";
    file << "read1_11.SRR001.1\t0\tchr1\t1\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:1\tMD:Z:75A0\tAS:i:75\tXS:i:0\n";
    file << "read3_11.SRR001.2\t0\tchr1\t153\t60\t74M\t*\t0\t0\tGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCGGCCCGCAAG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!T!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:3\tMD:Z:37C37C0\tAS:i:72\tXS:i:0\n";
    file << "read4_11.SRR001.3\t0\tchr2\t1\t60\t76M\t*\t0\t0\tAATTAAATTTAAATTTCCGGAAATTAAATTTAAATTTCCGGAAATTAAATTTAAATTTCCGGACAATCGCCGGAAT\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!F!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";
    file << "read5_11.SRR001.4\t0\tchr2\t77\t60\t76M\t*\t0\t0\tATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAAATTGCAACGCAATCGATCGA\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!K!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:1\tMD:Z:75A0\tAS:i:75\tXS:i:0\n";
    file << "read6_11.5\t16\tchr3\t1\t60\t76M\t*\t0\t0\tCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCGTTAGGCCACAATCGGCGGCCGAATC\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\tNM:i:2\tMD:Z:74A0\tAS:i:74\tXS:i:0\n";

    file.close();

    loadSamData("idinvlid_pre_analysis.sam");
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);
    int32_t result = actuator.preAnalysis();
    std::remove("idinvlid_pre_analysis.sam");
    EXPECT_EQ(result, 0);
    EXPECT_TRUE(actuator.idAnalysis.unavailable);
}

TEST_F(SamActuatorTest, testCompressQuality) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressQuality method with field index 10 (QUAL field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressQuality(10, fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

TEST_F(SamActuatorTest, testCompressChrName) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressChrName method with field index 2 (RNAME field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressChrName(2, fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

TEST_F(SamActuatorTest, testCompressWithoutRef) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressWithoutRef
    result = actuator.compress();
    EXPECT_EQ(result, 0);
}

TEST_F(SamActuatorTest, testCompressWithRef) {
    loadSamData(SamTestData::testSamFile);
    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &refGene);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressWithRef
    result = actuator.compress();
    EXPECT_EQ(result, 0);
}

TEST_F(SamActuatorTest, testCompressBaseWithoutRef) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressBaseWithoutRef method with field index 9 (SEQ field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressBaseWithoutRef(9, fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

TEST_F(SamActuatorTest, testCompressBaseWithRef) {
    loadSamData(SamTestData::testSamFile);
    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &refGene);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressBaseWithRef method with field index 9 (SEQ field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressBaseWithRef(9, fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

/*
 * The SEQ exception streams hold one sub-stream per character the 2-bit path cannot carry,
 * so each character keeps its own statistics and a character that never occurs costs
 * nothing at all - no stream and no meta entry. The tests below pin that layout through the
 * field meta compressBaseWithRef returns, and check that every character, case included,
 * survives a round trip.
 */

namespace {

/* A SAM whose every line is a mapped read on chr1 with the given SEQ. A reference is always
   handed to the actuator, because SEQ is coded against it only when one is present - and
   that is the path whose 2-bit layout needs exception streams. */
void writeSeqSamFile(const std::vector<std::string>& seqs)
{
    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    for (size_t i = 0; i < seqs.size(); ++i) {
        file << "read" << i << "\t0\tchr1\t" << (i * 20 + 1) << "\t60\t" << seqs[i].size()
             << "M\t*\t0\t0\t" << seqs[i] << "\t" << std::string(seqs[i].size(), 'I') << "\n";
    }
    file.close();
}

/* The exception streams of a compressed SEQ field, keyed by the character each carries
   ("ch"). The run-length and value sub-streams of the 2-bit layout are not among them. */
std::map<char, Json::Value> seqExceptionStreams(const Json::Value& fieldMeta)
{
    std::map<char, Json::Value> streams;
    const Json::Value& all = fieldMeta["streams"];
    for (Json::Value::ArrayIndex i = 0; i < all.size(); ++i) {
        const std::string name = all[i]["sname"].asString();
        if (name == "nposd" || name == "npos" || name == "nposr") {
            streams[(char)all[i]["ch"].asUInt()] = all[i];
        }
    }
    return streams;
}

/* A read of one repeated base, which the 2-bit path carries on its own. */
std::string plainBases(size_t len = 76)
{
    return std::string(len, 'A');
}

}  // namespace

/*
 * The field steps the pipeline runs before SEQ, in that order. They are what fills the tracking
 * maps SEQ reads to decide whether a record takes its bases from the reference: FLAG says whether
 * the record is mapped, RNAME gives its chromosome index, POS its position and CIGAR the op list to
 * walk - and a record missing any of them is one SEQ cannot code against the reference, so it puts
 * its characters in the payload instead of writing exception streams (see the encoder's fallback).
 * Compressing them here is what puts the reads below on the reference-coded path.
 */
void compressFieldsBeforeSeq(SamCodecActuator& actuator)
{
    uint32_t stepSrcLen = 0;
    Json::Value stepMeta;
    ASSERT_GT(actuator.compressRegularField(1, stepSrcLen, stepMeta), 0);   /* FLAG */
    ASSERT_GT(actuator.compressChrName(2, stepSrcLen, stepMeta), 0);        /* RNAME */
    ASSERT_GT(actuator.compressRegularField(3, stepSrcLen, stepMeta), 0);   /* POS */
    ASSERT_GT(actuator.compressCigar(5, stepSrcLen, stepMeta), 0);          /* CIGAR */
}

TEST_F(SamActuatorTest, testSeqExceptionStreamsPerCharacter) {
    std::string upperN = plainBases();
    upperN[5] = 'N';
    upperN[40] = 'N';
    std::string iupacR = plainBases();
    iupacR[1] = 'R';
    std::string iupacY = plainBases();
    iupacY[70] = 'Y';
    iupacY[71] = 'Y';
    std::string lowerN = plainBases();
    lowerN[3] = 'n';
    lowerN[60] = 'n';
    writeSeqSamFile({upperN, iupacR, iupacY, lowerN, plainBases()});

    loadSamData(SamTestData::testSamFile);
    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(actuator.preAnalysis(), 0);

    compressFieldsBeforeSeq(actuator);

    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    ASSERT_GT(actuator.compressBaseWithRef(9, fieldSrcLen, fieldMeta), 0);

    const std::map<char, Json::Value> streams = seqExceptionStreams(fieldMeta);

    /* Exactly the characters that occur, each once, in ascending character order - the
       layout follows the set of characters, not the order they first appear in. */
    std::vector<char> order;
    for (const auto& entry : streams) {
        order.push_back(entry.first);
    }
    EXPECT_EQ(order, std::vector<char>({'N', 'R', 'Y', 'n'}));

    const std::vector<std::pair<char, uint32_t>> expected = {{'N', 2}, {'R', 1}, {'Y', 2}, {'n', 2}};
    for (const auto& pair : expected) {
        const auto it = streams.find(pair.first);
        ASSERT_NE(it, streams.end()) << "no exception stream for '" << pair.first << "'";
        EXPECT_EQ(it->second["count"].asUInt(), pair.second) << "on '" << pair.first << "'";
        EXPECT_GT(it->second["dstlen"].asUInt(), 0u);
        EXPECT_EQ(it->second["coder"]["magic"].asString(), "coder_bwt_cm");
        if (pair.first == 'N') {
            /* The only character whose forms are measured against each other. */
            const std::string name = it->second["sname"].asString();
            EXPECT_TRUE(name == "nposd" || name == "npos" || name == "nposr") << name;
        } else {
            EXPECT_EQ(it->second["sname"].asString(), "nposd");
        }
    }

    /* Characters that never occur write neither a stream nor a meta entry, and the 'N'
       count is also what the field-level "ncount" carries. */
    EXPECT_EQ(streams.count('K'), 0u);
    EXPECT_EQ(streams.count('a'), 0u);
    EXPECT_EQ(fieldMeta["ncount"].asUInt(), 2u);
}

TEST_F(SamActuatorTest, testSeqExceptionRoundTripKeepsCharacters) {
    /* Upper and lower case N, lower case bases, IUPAC codes and the '=' of a full-length
       match. The first layout folded all of these into one list and wrote an 'N' back, so a
       byte-exact trip is what tells the per-character layout apart. */
    std::string mixed = plainBases();
    mixed[0] = 'N';
    mixed[30] = 'n';
    mixed[50] = 'R';
    mixed[75] = 'Y';
    std::string lower = plainBases();
    lower[10] = 'a';
    lower[20] = 'c';
    lower[40] = 'g';
    lower[60] = 't';
    std::string rare = plainBases();
    rare[5] = '=';
    rare[6] = '.';
    rare[7] = 'K';
    rare[8] = 'N';
    writeSeqSamFile({mixed, lower, rare, plainBases()});

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(),
           pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(decompressor.decompress(), 0);

    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);
}

TEST_F(SamActuatorTest, testSeqExceptionNoneForPlainBases) {
    writeSeqSamFile({plainBases(), plainBases(50)});

    loadSamData(SamTestData::testSamFile);
    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(actuator.preAnalysis(), 0);

    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    ASSERT_GT(actuator.compressBaseWithRef(9, fieldSrcLen, fieldMeta), 0);

    EXPECT_TRUE(seqExceptionStreams(fieldMeta).empty());
    EXPECT_EQ(fieldMeta["ncount"].asUInt(), 0u);
}

TEST_F(SamActuatorTest, testSeqExceptionAbsoluteFormStream) {
    std::string upperN = plainBases();
    upperN[5] = 'N';
    upperN[40] = 'N';
    writeSeqSamFile({upperN, plainBases()});

    loadSamData(SamTestData::testSamFile);
    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    /* Pin the per-file form trial (see PreprocessInfo::nposForm) to the absolute form, which
       is what the first layout always wrote. */
    ASSERT_NE(engine.getPreprocessInfoMut(), nullptr);
    engine.getPreprocessInfoMut()->nposForm.store(0);

    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(actuator.preAnalysis(), 0);

    compressFieldsBeforeSeq(actuator);

    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    ASSERT_GT(actuator.compressBaseWithRef(9, fieldSrcLen, fieldMeta), 0);

    const std::map<char, Json::Value> streams = seqExceptionStreams(fieldMeta);
    ASSERT_EQ(streams.size(), 1u);
    const std::pair<const char, Json::Value>& only = *streams.begin();
    EXPECT_EQ(only.first, 'N');
    EXPECT_EQ(only.second["sname"].asString(), "npos");
    EXPECT_EQ(only.second["count"].asUInt(), 2u);
    /* Absolute offsets: four bytes per position, which is what "npos" has always held. */
    EXPECT_EQ(only.second["srclen"].asUInt(), 4u * only.second["count"].asUInt());
}

TEST_F(SamActuatorTest, testSeqExceptionAbsoluteFormRoundTrip) {
    std::string upperN = plainBases();
    upperN[2] = 'N';
    upperN[70] = 'N';
    std::string lowerN = plainBases();
    lowerN[9] = 'n';
    writeSeqSamFile({upperN, lowerN, plainBases()});

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    engine.getPreprocessInfoMut()->nposForm.store(0);   /* the absolute form, as above */

    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(),
           pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(decompressor.decompress(), 0);

    /* 'N' comes back from the absolute list and 'n' from its own stream. */
    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);
}

/*
 * A read that cannot consult the reference puts its bases into the payload as themselves, so N,
 * lower case and IUPAC codes survive there with no stream per character - while in the same block a
 * read that does consult the reference still writes the exception streams its 2-bit payload needs.
 * The two encodings share the payload without overlapping (a 2-bit code is 0..3, a SEQ character is
 * at least '='), and each side decides per record by the same test, so a disagreement here would
 * decode to garbage rather than fail loudly: this round trip is what checks that they agree.
 */
void writeMixedMappingSamFile()
{
    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";

    std::string mapped = plainBases();
    mapped[5] = 'N';              /* reference-coded: an exception, as before */
    std::string unmapped = plainBases();
    unmapped[3] = 'N';            /* not reference-coded: the character itself rides in the payload */
    unmapped[9] = 'n';
    unmapped[71] = 'R';
    std::string noOps = plainBases();
    noOps[20] = 'Y';              /* FLAG says mapped but the CIGAR is "*": the same fallback */

    file << "mapped0\t0\tchr1\t1\t60\t76M\t*\t0\t0\t" << mapped << "\t"
         << std::string(mapped.size(), 'I') << "\n";
    file << "unmapped0\t4\t*\t0\t0\t*\t*\t0\t0\t" << unmapped << "\t*\n";
    file << "star0\t0\tchr1\t200\t60\t*\t*\t0\t0\t" << noOps << "\t*\n";
    file.close();
}

TEST_F(SamActuatorTest, testSeqCharactersInPayloadRoundTrip) {
    writeMixedMappingSamFile();

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(),
           pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(decompressor.decompress(), 0);

    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);
}

/* Every character SAMv1 allows in SEQ (its [A-Za-z=.]+), padded to the 76 bases the records
   below use. */
std::string everyLegalSeqCharacter()
{
    static const char kLegal[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz=.";
    std::string seq(kLegal);
    seq.append(76 - seq.size(), 'A');
    return seq;
}

/* One mapped and one unmapped record, both carrying every character SAMv1 allows in SEQ. */
void writeLegalCharacterSamFile()
{
    const std::string seq = everyLegalSeqCharacter();
    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    file << "mapped0\t0\tchr1\t1\t60\t76M\t*\t0\t0\t" << seq << "\t"
         << std::string(seq.size(), 'I') << "\n";
    file << "unmapped0\t4\t*\t0\t0\t*\t*\t0\t0\t" << seq << "\t*\n";
    file.close();
}

/*
 * Every legal SEQ character has to come back unchanged, through both representations a block can
 * hold at once: the payload as written (the unmapped record, whose characters ride in it because
 * it cannot consult the reference) and the exception streams (the mapped record, whose 2-bit
 * payload carries only A/C/G/T).
 *
 * Which characters the payload itself carries is a property of the coder it is handed, not a
 * constant of the format: the encoder keeps A/C/G/T/N there and records everything else, because
 * the match stream is a DNA-oriented coder that does not hand back every byte it is given. That is
 * what makes this test the place the property is pinned - the same block goes through both
 * candidates the trial chooses between, so a coder that starts folding a character, or an encoder
 * change that stops moving it to the exception streams, fails here rather than inside an archive.
 */
TEST_F(SamActuatorTest, testSeqKeepsEveryLegalCharacter) {
    for (int coder = 0; coder < 2; ++coder) {
        writeLegalCharacterSamFile();

        loadSamData(SamTestData::testSamFile);
        std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

        Reference refGene = createTestReference();
        PbgzParameter para;
        CompressEngine engine(para);
        /* Pin the per-file coder trial (see PreprocessInfo::seqMatchCoder) to one candidate, so
           both halves of the trial are exercised rather than whichever one wins on this data. */
        ASSERT_NE(engine.getPreprocessInfoMut(), nullptr);
        engine.getPreprocessInfoMut()->seqMatchCoder.store(
            coder == 0 ? (int32_t)CoderType::BWT_CM : (int32_t)CoderType::FC);

        SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &refGene);
        ASSERT_EQ(compressor.preAnalysis(), 0);
        ASSERT_EQ(compressor.compress(), 0);

        pInBlock->reset();
        memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(),
               pOutBlock->getDataLen() + pOutBlock->getMetaLen());
        pInBlock->setDataLen(pOutBlock->getDataLen());
        pInBlock->setMetaLen(pOutBlock->getMetaLen());
        pInBlock->setBlockType(pOutBlock->getBlockType());
        pOutBlock->reset();

        SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &refGene);
        ASSERT_EQ(decompressor.decompress(), 0);

        std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
        EXPECT_EQ(roundtrip, original) << "match-stream coder " << (coder == 0 ? "BWT_CM" : "FC");
        pOutBlock->reset();
    }
}

/* Unmapped reads of differing lengths: with no CIGAR there is nothing to imply a length
   from, so every read's length has to be written out - the case the read-length table (the
   "baselen" sub-stream) exists for. */
const size_t kUnmappedReadCount = 6;

void writeUnmappedReadsSamFile()
{
    static const size_t lens[kUnmappedReadCount] = {40, 52, 61, 40, 75, 33};
    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    for (size_t i = 0; i < kUnmappedReadCount; ++i) {
        file << "read" << i << "\t4\t*\t0\t0\t*\t*\t0\t0\t" << std::string(lens[i], 'A')
             << "\t" << std::string(lens[i], 'I') << "\n";
    }
    file.close();
}

/*
 * The read-length table is written as (ordinal, length) pairs in forward-delta+varint form,
 * the ordinals as one run ahead of the lengths. With every read unmapped the whole ordinal
 * run collapses into the same repeated delta, which is what makes this shape cheap; the
 * stream is asserted through the field meta, and the round trip below checks the decode.
 */
TEST_F(SamActuatorTest, testSeqReadLengthTableDeltaForm) {
    writeUnmappedReadsSamFile();

    loadSamData(SamTestData::testSamFile);
    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(actuator.preAnalysis(), 0);

    /* CIGAR comes first in the field order because it is what fills the read-length table's
       source: every read whose CIGAR is '*' is left at length 0 there, and those are exactly
       the reads SEQ then has to write a length for. */
    uint32_t cigarSrcLen = 0;
    Json::Value cigarMeta;
    ASSERT_GT(actuator.compressCigar(5, cigarSrcLen, cigarMeta), 0);

    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    ASSERT_GT(actuator.compressBaseWithRef(9, fieldSrcLen, fieldMeta), 0);

    const Json::Value& streams = fieldMeta["streams"];
    const Json::Value* lenStream = nullptr;
    for (Json::Value::ArrayIndex i = 0; i < streams.size(); ++i) {
        if (streams[i]["sname"].asString() == "baselen") {
            lenStream = &streams[i];
        }
    }
    ASSERT_NE(lenStream, nullptr) << "no read-length stream";
    EXPECT_TRUE((*lenStream)["delta"].isUInt());
    EXPECT_EQ((*lenStream)["count"].asUInt(), kUnmappedReadCount);
    /* Two runs of varints, so the source stays far below the 8 B/read pairs it replaced. */
    EXPECT_LT((*lenStream)["srclen"].asUInt(), kUnmappedReadCount * 8u);
}

TEST_F(SamActuatorTest, testSeqReadLengthTableRoundTrip) {
    writeUnmappedReadsSamFile();

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(),
           pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(decompressor.decompress(), 0);

    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);
}

/* A read with two runs of Ns, the shape the run form is for (see SeqExceptionClass). */
std::string basesWithNRuns()
{
    std::string seq = plainBases();
    for (size_t i = 0; i < 35; ++i) {
        seq[10 + i] = 'N';
    }
    for (size_t i = 0; i < 20; ++i) {
        seq[50 + i] = 'N';
    }
    return seq;
}

/*
 * Runs of consecutive positions: the run form writes one gap and one length per run instead of
 * one varint per position, so a stream that arrives in long runs is a fraction of the size
 * before the coder sees it. 'N' is the character the per-file trial measures, so a block whose
 * Ns come in runs is written that way.
 */
TEST_F(SamActuatorTest, testSeqExceptionRunFormStream) {
    const std::string runs = basesWithNRuns();
    writeSeqSamFile({runs, runs, runs, plainBases()});

    loadSamData(SamTestData::testSamFile);
    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    /*
     * The form is a file-level verdict the codec pre-selection takes before any block is written,
     * so take it here the way the engine does (CompressEngine::fileDecisionProc) - the actuator
     * only reads it, and writing a block is not where coders get compared.
     */
    ASSERT_NE(engine.getPreprocessInfoMut(), nullptr);
    ASSERT_EQ(CodecSelector::analyze(pInBlock, 0, *engine.getPreprocessInfoMut(),
                                     para.compressLevel, PBGZ_MODE_ARCHIVE, &refGene), 0);
    ASSERT_EQ(engine.getPreprocessInfoMut()->nposForm.load(), 2);

    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(actuator.preAnalysis(), 0);

    compressFieldsBeforeSeq(actuator);

    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    ASSERT_GT(actuator.compressBaseWithRef(9, fieldSrcLen, fieldMeta), 0);

    const std::map<char, Json::Value> streams = seqExceptionStreams(fieldMeta);
    const auto it = streams.find('N');
    ASSERT_NE(it, streams.end());
    EXPECT_EQ(it->second["sname"].asString(), "nposr");
    EXPECT_EQ(it->second["count"].asUInt(), 3u * 55u);   /* positions */
    EXPECT_EQ(it->second["runs"].asUInt(), 3u * 2u);     /* runs */
    /* The gap and length columns stay far below one byte per position. */
    EXPECT_LT(it->second["srclen"].asUInt(), it->second["count"].asUInt());
}

TEST_F(SamActuatorTest, testSeqExceptionRunFormRoundTrip) {
    const std::string runs = basesWithNRuns();
    writeSeqSamFile({runs, runs, plainBases(), runs});

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    Reference refGene = createTestReference();
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(),
           pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &refGene);
    ASSERT_EQ(decompressor.decompress(), 0);

    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);
}

/*
 * The 2-bit match stream is split into run lengths ("m") and values ("mval") only when the block
 * really is mostly taken from the reference: with nothing to match, the zeros are just the 'A's and
 * come in short runs, and the split then costs 3-19% of the SEQ column (measured; the crossover is
 * at 98% zeros, see compressBaseWithRef). A block of unmapped reads is written whole instead - the
 * layout from before the split existed - and the reading side tells the two apart by the "rle"
 * member of the run-length sub-stream, which is what this pins.
 *
 * Only the whole-stream half is asserted here: making a record actually map needs the engine's
 * reference and chromosome setup (SamInfo's chromosome table is filled while the engine loads the
 * reference), which a unit test that constructs a Reference itself does not reproduce - every record
 * then looks unmapped and the block would take this same branch. The matching half is verified
 * end-to-end instead, on a real all-mapped file (con_sorted: 10 of its 11 blocks are 98.7%-99.5%
 * zeros and keep the split, the small eleventh is 96.7% and switches to the whole stream, which the
 * crossover measurement says is the better of the two for it).
 */
namespace {

/* A one-chromosome reference. Its sequence is only needed to give the block something to be coded
   against; the bases are fixed so the file is reproducible. */
void writeKnownReference(const std::string& path, const std::string& chr1)
{
    std::ofstream file(path);
    ASSERT_TRUE(file.is_open());
    file << ">chr1\n";
    for (size_t i = 0; i < chr1.size(); i += 60) {
        file << chr1.substr(i, 60) << "\n";
    }
    file.close();
}

/* A reference sequence with no long runs and no long-range pattern, from a fixed generator. */
std::string knownChr1(size_t len = 1000)
{
    std::string s;
    uint32_t x = 12345u;
    for (size_t i = 0; i < len; ++i) {
        x = x * 1103515245u + 12345u;
        s.push_back("ACGT"[(x >> 16) & 3u]);
    }
    return s;
}

/* A SAM whose every line is unmapped - FLAG 0x4, no RNAME, POS or CIGAR - so that no record can
   consult the reference, with the given SEQ and a matching QUAL. */
void writeUnmappedSeqSamFile(const std::vector<std::string>& seqs)
{
    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    for (size_t i = 0; i < seqs.size(); ++i) {
        file << "read" << i << "\t4\t*\t0\t0\t*\t*\t0\t0\t" << seqs[i] << "\t"
             << std::string(seqs[i].size(), 'I') << "\n";
    }
    file.close();
}

/* Whether a compressed SEQ field was written with the split layout. */
struct SeqSplitLayout {
    bool hasStreams = false;
    bool runLengths = false;   /* "m" holds run lengths, i.e. the split is on */
    bool values = false;       /* "mval" present, the split's second half */
};

SeqSplitLayout seqSplitLayoutOf(const Json::Value& fieldMeta)
{
    SeqSplitLayout out;
    const Json::Value& all = fieldMeta["streams"];
    if (!all.isArray()) {
        return out;
    }
    out.hasStreams = true;
    for (Json::Value::ArrayIndex i = 0; i < all.size(); ++i) {
        const std::string name = all[i]["sname"].asString();
        if (name == "m") {
            out.runLengths = all[i].isMember("rle") && all[i]["rle"].asUInt() != 0;
        } else if (name == "mval") {
            out.values = true;
        }
    }
    return out;
}

}  // namespace

TEST_F(SamActuatorTest, testSeqMatchStreamWrittenWholeWhenNothingIsMapped) {
    const std::string refPath = "seq_split_reference.fa";
    writeKnownReference(refPath, knownChr1());

    /* Reads with no mapping at all, and bases that are not all 'A', so the zeros of the match stream
       stay in short runs - the situation the whole-stream layout exists for. */
    std::vector<std::string> seqs;
    for (int r = 0; r < 8; ++r) {
        std::string s;
        for (int i = 0; i < 76; ++i) {
            s.push_back("ACGT"[(i + r) % 4]);
        }
        seqs.push_back(s);
    }
    writeUnmappedSeqSamFile(seqs);

    Reference ref(refPath, 1);
    ref.makeIndex();
    PbgzParameter para;
    CompressEngine engine(para);

    loadSamData(SamTestData::testSamFile);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine, &ref);
    ASSERT_EQ(actuator.preAnalysis(), 0);
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    ASSERT_GT(actuator.compressBaseWithRef(9, fieldSrcLen, fieldMeta), 0);
    const SeqSplitLayout layout = seqSplitLayoutOf(fieldMeta);
    ASSERT_TRUE(layout.hasStreams);
    EXPECT_FALSE(layout.runLengths) << "a block with no mapped read must be written whole";
    EXPECT_FALSE(layout.values);

    /* And that form has to survive a round trip. */
    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &ref);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);
    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(),
           pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();
    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &ref);
    ASSERT_EQ(decompressor.decompress(), 0);
    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);

    std::remove(refPath.c_str());
}

TEST_F(SamActuatorTest, testCompressIdFieldSplit) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressIdFieldSplit method with field index 0 (QNAME field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressIdFieldSplit(fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

TEST_F(SamActuatorTest, testCompressIdFieldQname) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressIdFieldQname method with field index 0 (QNAME field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressIdFieldQname(fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

TEST_F(SamActuatorTest, testCompressIdFieldInAll) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressIdFieldInAll method with field index 0 (QNAME field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressIdFieldInAll(fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

TEST_F(SamActuatorTest, testCompressRegularField) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compressRegularField method with field index 6 (PNEXT field)
    uint32_t fieldSrcLen = 0;
    Json::Value fieldMeta;
    result = actuator.compressRegularField(6, fieldSrcLen, fieldMeta);
    EXPECT_GT(result, 0);
}

TEST_F(SamActuatorTest, testSetReference) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    Reference refGene = createTestReference();

    // Test setReference
    actuator.setReference(&refGene);

    // Verify reference is set by trying to compress
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    result = actuator.compress();
    EXPECT_EQ(result, 0);
}

TEST_F(SamActuatorTest, testDecompress) {
    loadSamData(SamTestData::testSamFile);

    // Create SamActuator object for compression
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine);

    // Pre-analysis for compression
    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compress
    result = compressor.compress();
    EXPECT_EQ(result, 0);

    pInBlock->reset();

    // Copy compressed output Block content to new input Block
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    // Reset output Block
    pOutBlock->reset();

    // Create SamActuator object for decompression
    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine);

    // Decompression doesn't need preAnalysis, directly call decompress
    result = decompressor.decompress();
    EXPECT_EQ(result, 0);

    // Basic check: ensure decompression produced data
    EXPECT_GT(pOutBlock->getDataLen(), 0);
}

/*
 * Byte-exact round trip for paired reads: PNEXT uses delta encoding and TLEN is inferred
 * (exceptions stored separately). The decompressed result is compared byte by byte against the
 * original data to verify that delta restoration, mate-index inference, and exception refill
 * remain lossless when combined.
 */
TEST_F(SamActuatorTest, testPNextDeltaTlenRoundTripByteExact) {
    /* Overwrite the fixture file with a SAM containing paired reads to exercise the TLEN inference path. */
    std::string seq = std::string(76, 'A');
    std::string qual = std::string(76, '!');
    std::string seq2 = std::string(50, 'G');
    std::string qual2 = std::string(50, 'I');
    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000000\n";
    file << "@SQ\tSN:chr2\tLN:1000000\n";
    /* Normal pair (99/147), RNEXT uses = for the same reference, TLEN matches the formula. */
    file << "read1\t99\tchr1\t100\t60\t76M\t=\t300\t276\t" << seq << "\t" << qual << "\tNM:i:0\n";
    file << "read2\t147\tchr1\t300\t60\t76M\t=\t100\t-276\t" << seq << "\t" << qual << "\tNM:i:0\n";
    /* Paired 50M short reads; the CIGAR reference span is 50. */
    file << "read3\t99\tchr1\t1000\t60\t50M\t=\t1200\t250\t" << seq2 << "\t" << qual2 << "\tNM:i:0\n";
    file << "read4\t147\tchr1\t1200\t60\t50M\t=\t1000\t-250\t" << seq2 << "\t" << qual2 << "\tNM:i:0\n";
    /* Unpaired (FLAG=0) with non-zero TLEN: inference yields 0, so this line must be stored as an exception. */
    file << "read5\t0\tchr1\t2000\t60\t76M\t*\t0\t123\t" << seq << "\t" << qual << "\tNM:i:0\n";
    file.close();

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine);
    ASSERT_EQ(decompressor.decompress(), 0);

    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);
}

namespace {

/*
 * A SAM of one normal pair - both TLEN values follow from POS and PNEXT - plus, when asked for,
 * one unpaired line whose TLEN is not 0. Inference cannot produce that value, so it is the one
 * that has to be stored as an exception.
 */
void writePairedTlenSamFile(bool withTlenException)
{
    const std::string seq = std::string(76, 'A');
    const std::string qual = std::string(76, '!');
    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000000\n";
    file << "read1\t99\tchr1\t100\t60\t76M\t=\t300\t276\t" << seq << "\t" << qual << "\n";
    file << "read2\t147\tchr1\t300\t60\t76M\t=\t100\t-276\t" << seq << "\t" << qual << "\n";
    if (withTlenException) {
        file << "read3\t0\tchr1\t2000\t60\t76M\t*\t0\t123\t" << seq << "\t" << qual << "\n";
    }
    file.close();
}

/*
 * Compresses the fixture and hands back the block meta, decoded the way the decoder decodes it
 * (see initMetaInfo). The field metas live under "sam"/"streams", indexed by field number.
 */
Json::Value compressSamBlockMeta(SamCodecActuator& compressor, RoughIOBlock* outBlock)
{
    EXPECT_EQ(compressor.compress(), 0);
    coder_json metaCoder;
    Json::Value meta;
    metaCoder.decoder(outBlock->getMetaBuffer(), outBlock->getMetaLen(), meta);
    return meta;
}

bool hasExceptionStream(const Json::Value& fieldMeta, const std::string& sname)
{
    for (Json::Value::ArrayIndex i = 0; i < fieldMeta["streams"].size(); ++i) {
        if (fieldMeta["streams"][i]["sname"].asString() == sname) {
            return true;
        }
    }
    return false;
}

}  // namespace

/*
 * The TLEN exception stream is written in the varint layout and says so in its field meta, under
 * the short key "exc" (see tlenDecodeVarints): that marker is what a reader trusts, while an
 * archive without it holds the fixed int32 layout of the revisions up to 2026-08-19. So the key
 * has to be there exactly when a stream is, and has to name the varint layout.
 */
TEST_F(SamActuatorTest, testTlenExceptionStreamLayout) {
    writePairedTlenSamFile(true);

    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    const Json::Value meta = compressSamBlockMeta(compressor, pOutBlock);

    const Json::Value& pnextMeta = meta["sam"]["streams"][7];
    const Json::Value& tlenMeta = meta["sam"]["streams"][8];

    /* The unpaired line is the one exception, and it travels as a stream. */
    ASSERT_EQ(tlenMeta["exceptions"].asUInt(), 1u);
    EXPECT_TRUE(hasExceptionStream(tlenMeta, "tlenexc"));

    /* Marker beside the stream, naming the varint layout (1 = TLEN_EXC_LAYOUT_VARINT). */
    ASSERT_TRUE(tlenMeta.isMember("exc"));
    EXPECT_EQ(tlenMeta["exc"].asUInt(), 1u);
    /* The key PNEXT uses for the same purpose is not written for TLEN. */
    EXPECT_FALSE(tlenMeta.isMember("exc_enc"));

    /* PNEXT's own marker has to agree with whether it wrote an exception stream. */
    ASSERT_TRUE(pnextMeta.isMember("exc_enc"));
    EXPECT_EQ(pnextMeta["exc_enc"].asString(),
              hasExceptionStream(pnextMeta, "pnextexc") ? "varint2" : "none");
}

/*
 * The other half of the rule: when every TLEN follows from POS and PNEXT, no exception stream is
 * written, and then the marker for it must not be written either - a key describing a stream that
 * is not there would cost bytes in every such block and could only mislead a reader.
 */
TEST_F(SamActuatorTest, testTlenExceptionStreamAbsentWhenInferred) {
    writePairedTlenSamFile(false);

    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    const Json::Value meta = compressSamBlockMeta(compressor, pOutBlock);

    const Json::Value& tlenMeta = meta["sam"]["streams"][8];

    EXPECT_EQ(tlenMeta["exceptions"].asUInt(), 0u);
    EXPECT_FALSE(hasExceptionStream(tlenMeta, "tlenexc"));
    EXPECT_FALSE(tlenMeta.isMember("exc"));
}

TEST_F(SamActuatorTest, testDecompressWithRef) {
    loadSamData(SamTestData::testSamFile);

    Reference reference = createTestReference();

    // Create SamActuator object for compression
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    // Pre-analysis for compression
    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test compress
    result = compressor.compress();
    EXPECT_EQ(result, 0);

    pInBlock->reset();

    // Copy compressed output Block content to new input Block
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    // Reset output Block
    pOutBlock->reset();

    // Create SamActuator object for decompression
    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);

    // Decompression doesn't need preAnalysis, directly call decompress
    result = decompressor.decompress();
    EXPECT_EQ(result, 0);

    // Basic check: ensure decompression produced data
    EXPECT_GT(pOutBlock->getDataLen(), 0);
}


TEST_F(SamActuatorTest, testCigarParse) {
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // The read span of a CIGAR string, straight from the shared parse (see sam_seq_payload.h): the
    // actuator no longer has a parser of its own, so the helper takes no actuator.
    auto testParse = [](SamCodecActuator&, const std::string& cigar) -> uint32_t {
        return cigarSeqConsumed(reinterpret_cast<const uint8_t*>(cigar.c_str()), (uint32_t)cigar.length());
    };

    // Test basic M operations
    EXPECT_EQ(testParse(actuator, "100M"), 100);
    EXPECT_EQ(testParse(actuator, "76M"), 76);
    EXPECT_EQ(testParse(actuator, "1M"), 1);

    // Test I operations
    EXPECT_EQ(testParse(actuator, "10I"), 10);
    EXPECT_EQ(testParse(actuator, "5I"), 5);

    // Test S operations
    EXPECT_EQ(testParse(actuator, "15S"), 15);
    EXPECT_EQ(testParse(actuator, "3S"), 3);

    // Test = operations
    EXPECT_EQ(testParse(actuator, "50="), 50);
    EXPECT_EQ(testParse(actuator, "25="), 25);

    // Test X operations
    EXPECT_EQ(testParse(actuator, "30X"), 30);
    EXPECT_EQ(testParse(actuator, "12X"), 12);

    // Test composite operations - only accumulate M、I、S、=、X
    EXPECT_EQ(testParse(actuator, "10M5I3S2="), 20);  // 10+5+3+2 = 20
    EXPECT_EQ(testParse(actuator, "5M10I15S5X10="), 45);  // 5+10+15+5+10 = 45
    EXPECT_EQ(testParse(actuator, "1M1I1S1=1X"), 5);  // 1+1+1+1+1 = 5

    // Test composite CIGAR with other operations - other operations should be ignored
    EXPECT_EQ(testParse(actuator, "10M5D3I2H10N"), 13);  // Only count 10M+3I = 13, ignore 5D, 2H, 10N
    EXPECT_EQ(testParse(actuator, "5M10D5I10P5N5S"), 15);  // Only count 5M+5I+5S = 15
    EXPECT_EQ(testParse(actuator, "100M50D50N"), 100);  // Only count 100M, ignore 50D and 50N

    // Test real-world CIGAR strings
    EXPECT_EQ(testParse(actuator, "76M"), 76);  // Complete match
    EXPECT_EQ(testParse(actuator, "3S73M"), 76);  // 3 soft clipping + 73 matches
    EXPECT_EQ(testParse(actuator, "10M5I60M5D"), 75);  // 10+5+60 = 75, ignore 5D
    EXPECT_EQ(testParse(actuator, "1S20M1I30M1D10M1S"), 63);  // 1+20+1+30+10+1 = 63, ignore 1D

    // Test edge cases
    EXPECT_EQ(testParse(actuator, ""), 0);  // Empty string

    // Test CIGAR with only non-counting operations
    EXPECT_EQ(testParse(actuator, "100D"), 0);  // Only deletions, should not accumulate
    EXPECT_EQ(testParse(actuator, "50N"), 0);   // Only reference skips, should not accumulate
    EXPECT_EQ(testParse(actuator, "10H5P"), 0);  // Only hard clipping and padding, should not accumulate

    // Test complex real-world CIGAR scenarios
    EXPECT_EQ(testParse(actuator, "1S10M1I10M1D10M1I10M1D10M1D10M1I10M1S1H"), 75);  // Complex alignment scenario
    EXPECT_EQ(testParse(actuator, "35M1I39M"), 75);  // Alignment with insertion in middle
    EXPECT_EQ(testParse(actuator, "2S50M2I20M1D5M3S"), 82);  // Soft clipping on both ends

    // Test large numbers
    EXPECT_EQ(testParse(actuator, "1000M"), 1000);
    EXPECT_EQ(testParse(actuator, "10000M500I200S100="), 10800);

    // Test mixed case (although SAM specification usually uses uppercase)
    EXPECT_EQ(testParse(actuator, "10m5i3s2="), 20);  // Lowercase should also work
    EXPECT_EQ(testParse(actuator, "10M5i3S2x"), 20);  // Mixed case

    // Test invalid CIGAR formats
    EXPECT_EQ(testParse(actuator, "M"), 0);  // Missing number
    EXPECT_EQ(testParse(actuator, "invalid"), 0);  // Completely invalid
    EXPECT_EQ(testParse(actuator, "10M5"), 10);  // Missing operator at end
    EXPECT_EQ(testParse(actuator, "M10I"), 10);  // Missing number at start
}

TEST_F(SamActuatorTest, testBuildSamIndexDisabled) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    para.isMakeIndex = false;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test buildSamIndex when disabled
    result = actuator.buildSamIndex();
    EXPECT_EQ(result, 0);
}

TEST_F(SamActuatorTest, testBuildSamIndexSuccess) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    para.isMakeIndex = true;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Test buildSamIndex with valid sorted SAM data
    result = actuator.buildSamIndex();
    EXPECT_EQ(result, 0);
}

TEST_F(SamActuatorTest, testBuildSamIndexUnsorted) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    para.isMakeIndex = true;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Manually set up mapping data to simulate unsorted order
    // First read maps to chr2 position 100
    actuator.mappedFlag[8] = 0;
    actuator.mappedChr[8] = 1;  // chr2
    actuator.mappedPos[8] = 100;
    actuator.mappedFlag[9] = 0;
    actuator.mappedChr[9] = 0;  // chr1
    actuator.mappedPos[9] = 1;

    // Test buildSamIndex with unsorted data should fail
    result = actuator.buildSamIndex();
    EXPECT_EQ(result, -1);
}

TEST_F(SamActuatorTest, testBuildSamIndexSkipUnmapped) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    para.isMakeIndex = true;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Set up mapping data - some reads are unmapped (flag & 0x04)
    actuator.mappedFlag[8] = 0x04;  // Unmapped
    actuator.mappedChr[8] = 0;
    actuator.mappedPos[8] = 0;
    actuator.mappedFlag[9] = 0;
    actuator.mappedChr[9] = 1;  // chr2
    actuator.mappedPos[9] = 100;

    // Test buildSamIndex should skip unmapped reads
    result = actuator.buildSamIndex();
    EXPECT_EQ(result, 0);
}

TEST_F(SamActuatorTest, testBuildSamIndexSkipInvalidChr) {
    loadSamData(SamTestData::testSamFile);
    PbgzParameter para;
    para.isMakeIndex = true;
    CompressEngine engine(para);
    SamCodecActuator actuator(pInBlock, pOutBlock, &engine);

    // Pre-analysis
    int32_t result = actuator.preAnalysis();
    EXPECT_EQ(result, 0);

    // Set up mapping data with invalid chromosome indices
    actuator.mappedFlag[8] = 0;
    actuator.mappedChr[8] = 0xFFFF;  // Unmapped
    actuator.mappedPos[8] = 0;
    actuator.mappedFlag[9] = 0;
    actuator.mappedChr[9] = 0xFFFE;  // '=' marker
    actuator.mappedPos[9] = 100;

    // Test buildSamIndex should skip reads with invalid chr indices
    result = actuator.buildSamIndex();
    EXPECT_EQ(result, 0);
}

TEST_F(SamActuatorTest, testDecompressHeaderWithOutputBlock) {
    loadSamData(SamTestData::testSamFile);

    Reference reference = createTestReference();

    // Create SamActuator object for compression
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    // Pre-analysis for compression
    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    // Compress
    result = compressor.compress();
    EXPECT_EQ(result, 0);

    // Create a new block for decompressing header
    RoughIOBlock* headerBlock = new RoughIOBlock(SamTestData::MAX_BLOCK_SIZE);
    ASSERT_NE(headerBlock, nullptr);

    // Reset and copy compressed data to new input block
    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    // Create decompressor and init metadata
    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    decompressor.initMetaInfo();

    // Test decompressHeader with custom output block
    result = decompressor.decompressHeader(headerBlock);
    EXPECT_EQ(result, 0);

    // Verify header was decompressed to headerBlock
    EXPECT_GT(headerBlock->getDataLen(), 0);

    // Verify header contains @HD
    std::string headerContent((char*)headerBlock->getBuffer(), headerBlock->getDataLen());
    EXPECT_TRUE(headerContent.find("@HD") != std::string::npos);

    // Verify header contains @SQ lines
    EXPECT_TRUE(headerContent.find("@SQ") != std::string::npos);

    delete headerBlock;
}

TEST_F(SamActuatorTest, testDecompressSamByFieldsWithOutputBlock) {
    loadSamData(SamTestData::testSamFile);

    Reference reference = createTestReference();

    // Create SamActuator object for compression
    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    // Pre-analysis for compression
    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    // Compress
    result = compressor.compress();
    EXPECT_EQ(result, 0);

    // Create a new block for decompressing SAM fields
    RoughIOBlock* samBlock = new RoughIOBlock(SamTestData::MAX_BLOCK_SIZE);
    ASSERT_NE(samBlock, nullptr);

    // Reset and copy compressed data to new input block
    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    // Create decompressor
    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    decompressor.initMetaInfo();

    // Decompress header first
    result = decompressor.decompressHeader(samBlock);
    EXPECT_EQ(result, 0);

    // Test decompressSamByFields with custom output block
    result = decompressor.decompressSamByFields(samBlock);
    EXPECT_EQ(result, 0);

    // Verify SAM data was decompressed to samBlock
    EXPECT_GT(samBlock->getDataLen(), 0);

    // Verify decompressed data contains SAM records
    std::string samContent((char*)samBlock->getBuffer(), samBlock->getDataLen());
    EXPECT_TRUE(samContent.find("read") != std::string::npos || samContent.find("\t0\t") != std::string::npos);

    // Verify SAM records have proper tabs (field separators)
    EXPECT_TRUE(samContent.find("\t") != std::string::npos);

    delete samBlock;
}

TEST_F(SamActuatorTest, testDecompressWithRefGenePosScenario) {
    loadSamData(SamTestData::testSamFile);

    Reference reference = createTestReference();

    // Initialize SamIndex with some test data for refGenePos scenario
    SamInfo::getInstance().clearChromosomeInfo();
    SamInfo::getInstance().resetChrIdCounter();

    // Create SamActuator object for compression
    PbgzParameter para;
    para.isMakeIndex = true;  // Enable index creation
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    // Pre-analysis for compression
    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    // Compress
    result = compressor.compress();
    EXPECT_EQ(result, 0);

    // Build index (simulating what happens during compression)
    result = compressor.buildSamIndex();
    EXPECT_EQ(result, 0);

    pInBlock->reset();

    // Copy compressed output Block content to new input Block
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    // Create separate blocks for header and data (simulating refGenePos scenario)
    RoughIOBlock* headerBlock = new RoughIOBlock(SamTestData::MAX_BLOCK_SIZE);
    RoughIOBlock* dataBlock = new RoughIOBlock(SamTestData::MAX_BLOCK_SIZE);
    ASSERT_NE(headerBlock, nullptr);
    ASSERT_NE(dataBlock, nullptr);

    pOutBlock->reset();

    // Create SamActuator object for decompression
    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    decompressor.initMetaInfo();

    // Simulate refGenePos scenario: decompress header to separate block
    result = decompressor.decompressHeader(headerBlock);
    EXPECT_EQ(result, 0);
    EXPECT_GT(headerBlock->getDataLen(), 0);

    // Verify header content
    std::string headerContent((char*)headerBlock->getBuffer(), headerBlock->getDataLen());
    EXPECT_TRUE(headerContent.find("@HD") != std::string::npos);
    EXPECT_TRUE(headerContent.find("@SQ") != std::string::npos);

    // Simulate refGenePos scenario: decompress SAM fields to separate data block
    result = decompressor.decompressSamByFields(dataBlock);
    EXPECT_EQ(result, 0);
    EXPECT_GT(dataBlock->getDataLen(), 0);

    // Verify data content
    std::string dataContent((char*)dataBlock->getBuffer(), dataBlock->getDataLen());
    EXPECT_TRUE(dataContent.find("\t0\t") != std::string::npos);
    EXPECT_TRUE(dataContent.find("\t60\t") != std::string::npos);

    delete headerBlock;
    delete dataBlock;
}

TEST_F(SamActuatorTest, testDecompressWithRefGenePosFiltering) {
    // Generate SAM file with specific positions for testing filtering
    std::ofstream file("filter_test.sam");
    if (!file.is_open()) {
        std::string testPath = "./test/filter_test.sam";
        file.open(testPath);
        if (!file.is_open()) {
            testPath = "../test/filter_test.sam";
            file.open(testPath);
        }
    }

    if (!file.is_open()) {
        return;
    }

    // Generate SAM file with reads at different positions
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    file << "@SQ\tSN:chr2\tLN:1000\n";
    file << "@PG\tID:bwa\tPN:bwa\tVN:0.7.17\n";

    // Read at position 1 (will be included if range is 1-100)
    file << "read_at_pos1\t0\tchr1\t1\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\ttRG:Z:test\n";
    // Read at position 50 (will be included if range is 1-100)
    file << "read_at_pos50\t0\tchr1\t50\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\ttRG:Z:test\n";
    // Read at position 100 (will be included if range is 1-100)
    file << "read_at_pos100\t0\tchr1\t100\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\ttRG:Z:test\n";
    // Read at position 150 (will NOT be included if range is 1-100)
    file << "read_at_pos150\t0\tchr1\t150\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\ttRG:Z:test\n";
    // Read at position 200 (will NOT be included if range is 1-100)
    file << "read_at_pos200\t0\tchr1\t200\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\ttRG:Z:test\n";
    // Read on different chromosome (will NOT be included)
    file << "read_on_chr2\t0\tchr2\t50\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\ttRG:Z:test\n";
    // Unmapped read (will NOT be included)
    file << "read_unmapped\t4\t*\t0\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\ttRG:Z:test\n";

    file.close();

    // Load the test file
    loadSamData("filter_test.sam");

    Reference reference = createTestReference();

    // Create SamActuator object for compression with filtering range
    PbgzParameter para;
    para.isMakeIndex = true;
    para.refeGenePos = "chr1:1-100";  // Set filter before compression
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    // Pre-analysis for compression
    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    // Compress
    result = compressor.compress();
    EXPECT_EQ(result, 0);

    // Build index
    result = compressor.buildSamIndex();
    EXPECT_EQ(result, 0);

    pInBlock->reset();

    // Copy compressed output Block content to new input Block
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    pOutBlock->reset();

    // Create SamActuator object for decompression
    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);

    // Decompress with filtering
    result = decompressor.decompress();
    EXPECT_EQ(result, 0);

    // Verify filtered results
    EXPECT_GT(pOutBlock->getDataLen(), 0);
    std::string outputContent((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());

    // Verify refPosChrIndex, refPosBegin, refPosEnd were parsed correctly
    // chr1 should have index 0 (registered in SamInfo from @SQ header)
    uint16_t chrIndex = SamInfo::getInstance().getChrNameIndex("chr1");
    EXPECT_NE(chrIndex, 65535) << "chr1 should be registered";
    EXPECT_EQ(decompressor.refPosChrIndex, chrIndex);
    EXPECT_EQ(decompressor.refPosBegin, 1);
    EXPECT_EQ(decompressor.refPosEnd, 100);

    // Should contain reads at positions 1, 50, 100
    EXPECT_TRUE(outputContent.find("read_at_pos1") != std::string::npos) << "Should contain read_at_pos1";
    EXPECT_TRUE(outputContent.find("read_at_pos50") != std::string::npos) << "Should contain read_at_pos50";
    EXPECT_TRUE(outputContent.find("read_at_pos100") != std::string::npos) << "Should contain read_at_pos100";

    // Should NOT contain reads at positions 150, 200, chr2, or unmapped
    EXPECT_FALSE(outputContent.find("read_at_pos150") != std::string::npos) << "Should NOT contain read_at_pos150";
    EXPECT_FALSE(outputContent.find("read_at_pos200") != std::string::npos) << "Should NOT contain read_at_pos200";
    EXPECT_FALSE(outputContent.find("read_on_chr2") != std::string::npos) << "Should NOT contain read_on_chr2";
    EXPECT_FALSE(outputContent.find("read_unmapped") != std::string::npos) << "Should NOT contain read_unmapped";

    std::remove("filter_test.sam");
}

TEST_F(SamActuatorTest, testDecompressWithRefGenePosAllIncluded) {
    // Generate SAM file with specific positions for testing filtering
    std::ofstream file("range_test.sam");
    if (!file.is_open()) {
        std::string testPath = "./test/range_test.sam";
        file.open(testPath);
        if (!file.is_open()) {
            testPath = "../test/range_test.sam";
            file.open(testPath);
        }
    }

    if (!file.is_open()) {
        return;
    }

    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    file << "@PG\tID:bwa\tPN:bwa\tVN:0.7.17\n";

    // Read at position 1
    file << "read_1\t0\tchr1\t1\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n";
    // Read at position 200
    file << "read_200\t0\tchr1\t200\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n";
    // Read at position 500
    file << "read_500\t0\tchr1\t500\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n";
    // Read at position 1000
    file << "read_1000\t0\tchr1\t1000\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n";

    file.close();

    loadSamData("range_test.sam");

    Reference reference = createTestReference();

    PbgzParameter para;
    para.isMakeIndex = true;
    para.refeGenePos = "chr1:1-10000";  // Wide range to include all reads
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    result = compressor.compress();
    EXPECT_EQ(result, 0);

    result = compressor.buildSamIndex();
    EXPECT_EQ(result, 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    result = decompressor.decompress();
    EXPECT_EQ(result, 0);

    // Verify refPosChrIndex, refPosBegin, refPosEnd are set correctly
    uint16_t chrIndex = SamInfo::getInstance().getChrNameIndex("chr1");
    EXPECT_NE(chrIndex, 65535) << "chr1 should be registered";
    EXPECT_EQ(decompressor.refPosChrIndex, chrIndex);
    EXPECT_EQ(decompressor.refPosBegin, 1);
    EXPECT_EQ(decompressor.refPosEnd, 10000);

    EXPECT_GT(pOutBlock->getDataLen(), 0);
    std::string outputContent((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());

    // All reads should be included
    EXPECT_TRUE(outputContent.find("read_1") != std::string::npos) << "Should contain read_1";
    EXPECT_TRUE(outputContent.find("read_200") != std::string::npos) << "Should contain read_200";
    EXPECT_TRUE(outputContent.find("read_500") != std::string::npos) << "Should contain read_500";
    EXPECT_TRUE(outputContent.find("read_1000") != std::string::npos) << "Should contain read_1000";

    std::remove("range_test.sam");
}

TEST_F(SamActuatorTest, testDecompressWithRefGenePosNoneMatched) {
    // Test scenario where no reads match the filter criteria
    std::ofstream file("no_match_test.sam");
    if (!file.is_open()) {
        std::string testPath = "./test/no_match_test.sam";
        file.open(testPath);
        if (!file.is_open()) {
            testPath = "../test/no_match_test.sam";
            file.open(testPath);
        }
    }

    if (!file.is_open()) {
        return;
    }

    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    file << "@SQ\tSN:chr2\tLN:1000\n";
    file << "@PG\tID:bwa\tPN:bwa\tVN:0.7.17\n";

    // Read at position 500 on chr1
    file << "read_500\t0\tchr1\t500\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n";
    // Read at position 200 on chr2
    file << "read_chr2_200\t0\tchr2\t200\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n";

    file.close();

    loadSamData("no_match_test.sam");

    Reference reference = createTestReference();

    PbgzParameter para;
    para.isMakeIndex = true;
    para.refeGenePos = "chr1:1-100";  // No reads match this range
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    result = compressor.compress();
    EXPECT_EQ(result, 0);

    result = compressor.buildSamIndex();
    EXPECT_EQ(result, 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    result = decompressor.decompress();
    EXPECT_EQ(result, 0);

    // Should contain header but no reads
    std::string outputContent((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_FALSE(outputContent.find("@HD") != std::string::npos) << "Should not contain header";
    EXPECT_FALSE(outputContent.find("read_500") != std::string::npos) << "Should NOT contain read_500";

    // Verify refPosChrIndex is not 65535 (chr1 is registered), but no reads match range
    EXPECT_NE(decompressor.refPosChrIndex, 65535);
    EXPECT_EQ(decompressor.refPosBegin, 1);
    EXPECT_EQ(decompressor.refPosEnd, 100);

    std::remove("no_match_test.sam");
}

TEST_F(SamActuatorTest, testDecompressWithRefGenePosInvalidChr) {
    // Test with invalid chromosome name
    std::ofstream file("invalid_chr_test.sam");
    if (!file.is_open()) {
        std::string testPath = "./test/invalid_chr_test.sam";
        file.open(testPath);
        if (!file.is_open()) {
            testPath = "../test/invalid_chr_test.sam";
            file.open(testPath);
        }
    }

    if (!file.is_open()) {
        return;
    }

    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:1000\n";
    file << "@PG\tID:bwa\tPN:bwa\tVN:0.7.17\n";

    file << "read_1\t0\tchr1\t1\t60\t76M\t*\t0\t0\tATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG\t!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n";

    file.close();

    loadSamData("invalid_chr_test.sam");

    Reference reference = createTestReference();

    PbgzParameter para;
    para.isMakeIndex = true;
    para.refeGenePos = "chr999:1-100";  // Non-existent chromosome
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);

    int32_t result = compressor.preAnalysis();
    EXPECT_EQ(result, 0);

    result = compressor.compress();
    EXPECT_EQ(result, 0);

    result = compressor.buildSamIndex();
    EXPECT_EQ(result, 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());

    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);

    // An unknown chromosome selects no records (header-only output), matching CRAM.
    result = decompressor.decompress();
    EXPECT_EQ(result, 0);

    std::string outputContent((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_FALSE(outputContent.find("read_1") != std::string::npos)
        << "Unknown region chromosome should not emit records";

    // Verify refPosChrIndex is 65535 because chr999 doesn't exist
    EXPECT_EQ(decompressor.refPosChrIndex, 65535);

    std::remove("invalid_chr_test.sam");
}

/*
 * Byte-exact reference round trip across CIGAR segments.
 *
 * The reference-based SEQ codec must walk the CIGAR: M/=/X segments are XOR'd
 * against the reference, I/S segments are stored directly, D/N only advance the
 * reference position, and H/P consume nothing. This test exercises insertions,
 * deletions, soft-clips, hard-clips, reference skips and =/X ops together with
 * an unmapped read, an N base and a reverse-strand read, and verifies the
 * decompressed output matches the input byte for byte.
 */
TEST_F(SamActuatorTest, testCigarSegmentRefRoundTripByteExact) {
    // Build a periodic reference so reads can be derived from it.
    auto makePeriodic = [](size_t len) {
        static const char* pat = "AACCGGTTAACCGGTT";
        std::string s;
        s.reserve(len);
        for (size_t i = 0; i < len; ++i) s.push_back(pat[i % 16]);
        return s;
    };
    const std::string ref = makePeriodic(400);

    std::ofstream refFile("test_cigar_ref.fa");
    ASSERT_TRUE(refFile.is_open());
    refFile << ">chr1\n";
    for (size_t i = 0; i < ref.size(); i += 80) {
        refFile << ref.substr(i, 80) << "\n";
    }
    refFile.close();

    auto sub = [&](size_t b, size_t e) { return ref.substr(b, e - b); };

    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:" << ref.size() << "\n";
    /* Reads are unpaired (no mate in the block), so RNEXT is `*` and TLEN is 0.
       The CIGAR/SEQ comparison below is independent of the PNEXT column. */
    // 10M: pure match, reference span 10
    file << "readA\t0\tchr1\t1\t60\t10M\t*\t0\t0\t" << sub(0, 10) << "\tIIIIIIIIII\tNM:i:0\n";
    // 5M2I5M: insertion in the middle
    file << "readB\t0\tchr1\t31\t60\t5M2I5M\t*\t0\t0\t" << sub(30, 35) << "TT" << sub(35, 40) << "\tJJJJJJJJJJJJ\tNM:i:0\n";
    // 4M2D6M: deletion in the middle
    file << "readC\t0\tchr1\t61\t60\t4M2D6M\t*\t0\t0\t" << sub(60, 64) << sub(66, 72) << "\tKKKKKKKKKK\tNM:i:0\n";
    // 3S5M: soft clip at start
    file << "readD\t0\tchr1\t91\t60\t3S5M\t*\t0\t0\tCCC" << sub(90, 95) << "\tLLLLLLLL\tNM:i:0\n";
    // 4=2X4M: match and mismatch ops, all consume reference
    file << "readE\t0\tchr1\t121\t60\t4=2X4M\t*\t0\t0\t" << sub(120, 130) << "\tMMMMMMMMMM\tNM:i:2\n";
    // 5M2N3M: reference skip in the middle
    file << "readF\t0\tchr1\t151\t60\t5M2N3M\t*\t0\t0\t" << sub(150, 155) << sub(157, 160) << "\tNNNNNNNN\tNM:i:0\n";
    // 6M1H: hard clip at end (consumes nothing)
    file << "readG\t0\tchr1\t181\t60\t6M1H\t*\t0\t0\t" << sub(180, 186) << "\tOOOOOO\tNM:i:0\n";
    // unmapped read
    file << "readH\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t*\tNM:i:0\n";
    // reverse-strand read (flag 16), arbitrary SEQ not matching the reference
    file << "readI\t16\tchr1\t201\t60\t8M\t*\t0\t0\tGATTACAG\t*\tNM:i:10\n";
    // N base inside an 8M segment
    file << "readJ\t0\tchr1\t231\t60\t8M\t*\t0\t0\t" << sub(230, 234) << "N" << sub(235, 238) << "\tPPPPPPPP\tNM:i:0\n";
    file.close();

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    Reference reference("test_cigar_ref.fa", 1);
    ASSERT_TRUE(reference.makeIndex());

    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    ASSERT_EQ(decompressor.decompress(), 0);

    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);

    std::remove("test_cigar_ref.fa");
}

/*
 * SEQ characters the 2-bit path cannot carry travel as their own sub-streams and are
 * written back on decode: every character that occurs gets a position list of its own
 * (named by its "ch"), so "N", "n", the IUPAC codes and the lower-case A/C/G/T whose case
 * the 2-bit path drops each keep their statistics apart. A single N cannot tell whether any
 * of that is done right - with one offset, a stale zero in the freshly allocated buffer
 * makes the absolute form come out correct by accident, which is why the round trip above
 * passed while the two sides still disagreed about the meaning of the stream - so this
 * block carries many, of several characters, in runs, at both ends of a read, and the
 * comparison is byte for byte. The 'R' also covers the quality coder's base context, which
 * reads a table indexed by the SEQ byte and must see the same character on both sides.
 */
TEST_F(SamActuatorTest, testSeqExceptionClassesRoundTripByteExact) {
    auto makePeriodic = [](size_t len) {
        static const char* pat = "AACCGGTTAACCGGTT";
        std::string s;
        s.reserve(len);
        for (size_t i = 0; i < len; ++i) s.push_back(pat[i % 16]);
        return s;
    };
    const std::string ref = makePeriodic(1024);

    std::ofstream refFile("test_npos_ref.fa");
    ASSERT_TRUE(refFile.is_open());
    refFile << ">chr1\n";
    for (size_t i = 0; i < ref.size(); i += 80) {
        refFile << ref.substr(i, 80) << "\n";
    }
    refFile.close();

    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:" << ref.size() << "\n";
    for (int r = 0; r < 24; ++r) {
        const size_t start = (size_t)r * 12;
        std::string seq = ref.substr(start, 30);
        seq[3] = 'N';
        seq[5] = 'n';               /* lower case N has its own stream */
        if (r % 2 == 0) {           /* an ambiguity code: the general class */
            seq[7] = 'R';
        }
        if (r % 3 == 0) {           /* a run of consecutive Ns */
            seq[10] = 'N';
            seq[11] = 'N';
            seq[12] = 'N';
        }
        if (r % 4 == 0) {           /* exceptions at both ends of the read */
            seq[0] = 'N';
            seq[29] = 'n';
        }
        if (r % 5 == 0) {           /* lower case A/C/G/T keep their case */
            seq[15] = 'a';
            seq[16] = 't';
        }
        file << "read" << r << "\t0\tchr1\t" << (start + 1) << "\t60\t30M\t*\t0\t0\t"
             << seq << "\t" << std::string(30, 'I') << "\tNM:i:0\n";
    }
    file.close();

    loadSamData(SamTestData::testSamFile);
    std::string original((char*)pInBlock->getBuffer(), pInBlock->getDataLen());

    Reference reference("test_npos_ref.fa", 1);
    ASSERT_TRUE(reference.makeIndex());

    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    ASSERT_EQ(decompressor.decompress(), 0);

    std::string roundtrip((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_EQ(roundtrip, original);

    std::remove("test_npos_ref.fa");
}

/*
 * Measurement helper (not a correctness assertion): compress an indel-heavy,
 * forward-strand SAM against a reference and report the compressed SEQ match
 * stream size. Run this on both the old (contiguous reference window) and the
 * new (CIGAR-segment) implementations to compare the reference-based SEQ
 * compression ratio.
 */
TEST_F(SamActuatorTest, testMeasureIndelRefSeqStream) {
    static const char* pat = "ACGTACGTGGCATTGCAACCGTAACCGGTT";
    const size_t reflen = 2000000;
    std::string ref;
    ref.reserve(reflen);
    for (size_t i = 0; i < reflen; ++i) ref.push_back(pat[i % 30]);

    std::ofstream refFile("ratio_ref.fa");
    ASSERT_TRUE(refFile.is_open());
    refFile << ">chr1\n";
    for (size_t i = 0; i < reflen; i += 80) refFile << ref.substr(i, 80) << "\n";
    refFile.close();

    std::mt19937 rng(7);
    const char bases[] = "ACGT";
    auto randseq = [&](int n) {
        std::string s; s.reserve(n);
        for (int i = 0; i < n; ++i) s.push_back(bases[rng() % 4]);
        return s;
    };
    auto seqFor = [&](int pos, const std::string& cigar) {
        std::string out; int rp = pos;
        for (size_t i = 0; i < cigar.size();) {
            size_t j = i; while (j < cigar.size() && isdigit(cigar[j])) ++j;
            int L = std::stoi(cigar.substr(i, j - i)); char op = cigar[j]; i = j + 1;
            if (op == 'M' || op == '=' || op == 'X') { out += ref.substr(rp, L); rp += L; }
            else if (op == 'I' || op == 'S') { out += randseq(L); }
            else if (op == 'D' || op == 'N') { rp += L; }
        }
        return out;
    };

    std::ofstream file(SamTestData::testSamFile);
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:" << reflen << "\n";
    int pos = 100;
    for (int i = 0; i < 20000; ++i) {
        double t = (double)(rng() % 1000) / 1000.0;
        std::string cigar;
        if (t < 0.30) cigar = std::to_string(40 + rng() % 41) + "M";
        else if (t < 0.50) { int L = 35 + rng() % 26; cigar = std::to_string(L) + "M" + std::to_string(2 + rng() % 7) + "I" + std::to_string(L) + "M"; }
        else if (t < 0.70) { int L = 35 + rng() % 26; cigar = std::to_string(L) + "M" + std::to_string(2 + rng() % 7) + "D" + std::to_string(L) + "M"; }
        else if (t < 0.85) { int L = 40 + rng() % 31; cigar = std::to_string(2 + rng() % 9) + "S" + std::to_string(L) + "M"; }
        else { int L = 40 + rng() % 31; cigar = std::to_string(L / 2) + "M" + std::to_string(2 + rng() % 7) + "N" + std::to_string(L / 2) + "M"; }
        std::string seq = seqFor(pos, cigar);
        std::string qual(seq.size(), 'I');
        file << "read" << i << "\t0\tchr1\t" << pos << "\t60\t" << cigar << "\t*\t0\t0\t" << seq
             << "\t" << qual << "\tNM:i:0\n";
        pos += 1 + rng() % 60;
    }
    file.close();

    loadSamData(SamTestData::testSamFile);
    const size_t originalBytes = (size_t)pInBlock->getDataLen();

    Reference reference("ratio_ref.fa", 1);
    ASSERT_TRUE(reference.makeIndex());

    PbgzParameter para;
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);

    /* All non-SEQ fields are identical between the old and new SEQ implementations,
       so the total compressed size delta isolates the reference-based SEQ stream. */
    std::ofstream out("/tmp/indel_seq_match_size.txt");
    out << "original=" << originalBytes << " total_compressed=" << pOutBlock->getDataLen()
        << " ratio=" << (pOutBlock->getDataLen() * 100.0) / originalBytes << "\n";
    out.close();

    std::remove("ratio_ref.fa");
}

/* A later QNAME line with fewer separators than the first makes the split layout unusable:
   the analysis must say so and keep its per-line position vectors uniformly sized (the
   segment walk indexes them by separator). */
TEST_F(SamActuatorTest, testQnameSplitUnavailableForVariableShapes) {
    IdSplitAnalysis analysis;
    const std::string first = "Other_RNA_exon|Abcc1|10|11261142///MN01080:7:1";
    const std::string second = "Genome///MN01080:7:2";
    ASSERT_EQ(analyzeQnameFirstLine((const uint8_t*)first.data(), (uint32_t)first.size(),
                                    analysis), 0);
    ASSERT_EQ(analyzeQnameLine((const uint8_t*)second.data(), (uint32_t)second.size(),
                               analysis), 0);
    EXPECT_TRUE(analysis.unavailable);
    ASSERT_EQ(analysis.positions.size(), 2u);
    EXPECT_EQ(analysis.positions[1].size(), analysis.symbols.size());
}

TEST_F(SamActuatorTest, testDecompressWithRefGenePosOverlapSemantics) {
    std::ofstream file("overlap_test.sam");
    ASSERT_TRUE(file.is_open());
    file << "@HD\tVN:1.6\tSO:coordinate\n";
    file << "@SQ\tSN:chr1\tLN:2000\n";
    file << "@SQ\tSN:chr2\tLN:2000\n";
    const std::string seq76(76, 'A');
    const std::string qual76(76, 'I');
    auto rec = [&](const std::string& q, const std::string& chr, int pos, const std::string& cigar,
                   const std::string& seq) {
        file << q << "\t0\t" << chr << "\t" << pos << "\t60\t" << cigar
             << "\t*\t0\t0\t" << seq << "\t" << std::string(seq.size(), 'I') << "\n";
    };
    rec("read_before", "chr1", 1, "50M", std::string(50, 'A'));
    /* Covers 50-199, overlapping into [100,200] despite POS=50. */
    rec("read_left_overlap", "chr1", 50, "150M", std::string(150, 'A'));
    rec("read_inside", "chr1", 100, "76M", seq76);
    rec("read_at_end", "chr1", 200, "76M", seq76);
    rec("read_after", "chr1", 250, "76M", seq76);
    rec("read_chr2", "chr2", 120, "76M", seq76);
    file.close();

    loadSamData("overlap_test.sam");
    Reference reference = createTestReference();

    PbgzParameter para;
    para.isMakeIndex = true;
    para.refeGenePos = "chr1:100-200";
    CompressEngine engine(para);
    SamCodecActuator compressor(pInBlock, pOutBlock, &engine, &reference);
    ASSERT_EQ(compressor.preAnalysis(), 0);
    ASSERT_EQ(compressor.compress(), 0);
    ASSERT_EQ(compressor.buildSamIndex(), 0);

    pInBlock->reset();
    memcpy(pInBlock->getBuffer(), pOutBlock->getBuffer(), pOutBlock->getDataLen() + pOutBlock->getMetaLen());
    pInBlock->setDataLen(pOutBlock->getDataLen());
    pInBlock->setMetaLen(pOutBlock->getMetaLen());
    pInBlock->setBlockType(pOutBlock->getBlockType());
    pOutBlock->reset();

    SamCodecActuator decompressor(pInBlock, pOutBlock, &engine, &reference);
    ASSERT_EQ(decompressor.decompress(), 0);
    std::string out((char*)pOutBlock->getBuffer(), pOutBlock->getDataLen());
    EXPECT_TRUE(out.find("read_left_overlap") != std::string::npos);
    EXPECT_TRUE(out.find("read_inside") != std::string::npos);
    EXPECT_TRUE(out.find("read_at_end") != std::string::npos);
    EXPECT_FALSE(out.find("read_after") != std::string::npos);
    EXPECT_FALSE(out.find("read_before") != std::string::npos);
    EXPECT_FALSE(out.find("read_chr2") != std::string::npos);

    std::remove("overlap_test.sam");
}

/* Malformed SAM records rejected by pre-analysis, so the engine can store the whole
   block with the generic binary codec before any column coder sees it. */
TEST_F(SamActuatorTest, testPreAnalysisRejectsMalformedRecords) {
    PbgzParameter para;
    CompressEngine engine(para);
    auto expectReject = [&](const std::string& content) {
        const std::string name = "preanalysis_reject.sam";
        {
            std::ofstream out(name, std::ios::binary);
            ASSERT_TRUE(out.is_open());
            out.write(content.data(), (std::streamsize)content.size());
        }
        loadSamData(name);
        SamCodecActuator actuator(pInBlock, pOutBlock, &engine);
        EXPECT_EQ(actuator.preAnalysis(), -1);
        std::remove(name.c_str());
    };

    const std::string header = "@HD\tVN:1.6\n";
    const std::string tail = "\t*\t*\t0\t0\tACGT\tIIII\n";

    expectReject(header + "r1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIII\n"); /* SEQ/QUAL mismatch */
    expectReject(header + "r1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tII" + std::string(1, '\x01') + "I\n"); /* below '!' */
    expectReject(header + "r1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tII" + std::string(1, (char)0x80) + "I\n"); /* above '~' */
    expectReject(header + std::string(255, 'A') + tail); /* QNAME > 254 */
    expectReject(header + "r1\t77\t*\t0\t0\t*\t*\t0\tx\tACGT\tIIII\n"); /* non-numeric TLEN */
    expectReject(header + "r1\t77\t*\t0\tx\t*\t*\t0\t0\tACGT\tIIII\n"); /* non-numeric MAPQ */
    expectReject(header + "r1\t77\t*\t0\t0\t*\t*\t0\t0\t\t\t\t\t0@HD\tVN:1.6\n"); /* empty mandatory fields */
    expectReject(header + "r" + std::string(1, (char)0x80) + "1" + tail); /* invalid QNAME byte */
    expectReject(header + "r\x01" + tail); /* control byte in QNAME */
    expectReject(header + "r1\t65536\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"); /* FLAG > 65535 */
    expectReject(header + "r1\t0\t*\t2147483648\t0\t*\t*\t0\t0\tACGT\tIIII\n"); /* POS > INT32_MAX */
    expectReject(header + "r1\t0\t*\t0\t256\t*\t*\t0\t0\tACGT\tIIII\n"); /* MAPQ > 255 */
    expectReject(header + "r1\t0\t*\t0\t0\t4Z\t*\t0\t0\tACGT\tIIII\n"); /* invalid CIGAR op */
    expectReject(header + "r1\t0\t*\t0\t0\t0M\t*\t0\t0\tACGT\tIIII\n"); /* zero CIGAR length */
    expectReject(header + "r1\t0\t*\t0\t0\t4M\t*\t0\t2147483648\tACGT\tIIII\n"); /* TLEN > INT32_MAX */
    expectReject(std::string("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:-5\n") +
                 "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"); /* negative @SQ LN */
    /* Header lines must form a contiguous prefix; a header after a record used to
       shift the column indices and crash/encode the wrong lines as QNAME. */
    expectReject(header + "r1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n" +
                 "@CO\tinserted\n" +
                 "r2\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n");
}
