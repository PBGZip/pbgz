/*
 * codec_selector_testcase.cpp - Tests for the file preprocessing codec selector
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <cstring>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include "codec_selector.h"
#include "preprocess_info.h"
#include "field_coder_config.h"
#include "coder_factory.h"
#include "io_block.h"
#include "coder.h"
#include "coder/coder_affix_match.h"
#include "utils/memory_util.h"

namespace {

/*
 * Fill n quality bytes mimicking real Illumina QUAL: values sit in a narrow
 * high-quality range and tend to REPEAT, forming runs of identical bytes.
 * Those runs are what make the BWT->MTF output heavily skewed toward symbol 0,
 * which is exactly the distribution coder_simple_rc compresses best.
 */
void fillQuality(uint8_t* data, uint32_t n, std::mt19937& rng)
{
    std::uniform_int_distribution<int> valDist(28, 40);
    std::uniform_int_distribution<int> repeatDist(0, 99);
    int q = valDist(rng);
    for (uint32_t i = 0; i < n; ++i) {
        if (repeatDist(rng) >= 18) {   /* ~82% chance: extend the current run */
            q = valDist(rng);
        }
        data[i] = (uint8_t)(q + 33);
    }
}

std::vector<uint8_t> makeQualityData(uint32_t n, uint32_t seed)
{
    std::vector<uint8_t> data(n);
    std::mt19937 rng(seed);
    fillQuality(data.data(), n, rng);
    return data;
}

void appendQuality(std::string& out, uint32_t n, std::mt19937& rng)
{
    std::vector<uint8_t> tmp(n);
    fillQuality(tmp.data(), n, rng);
    out.append((const char*)tmp.data(), n);
}

/* Locate the real SAM fixture relative to the test working directory. */
std::string findRealSamFile()
{
    const char* candidates[] = {
        "test/con_sorted.sam",
        "../test/con_sorted.sam",
        "../../test/con_sorted.sam",
    };
    for (const char* path : candidates) {
        std::ifstream probe(path);
        if (probe.good()) {
            return path;
        }
    }
    return "";
}

/* Concatenate the QUAL column (11th SAM field) from the first data lines. */
std::vector<uint8_t> extractRealQuality(const std::string& samPath, uint32_t targetBytes)
{
    std::vector<uint8_t> qual;
    std::ifstream in(samPath);
    if (!in) {
        return qual;
    }
    std::string line;
    while (qual.size() < targetBytes && std::getline(in, line)) {
        if (line.empty() || line[0] == '@') {
            continue;
        }
        uint32_t fieldIdx = 0;
        size_t fieldStart = 0;
        for (size_t pos = 0; pos <= line.size() && fieldIdx <= SAM_QUAL; ++pos) {
            if (pos == line.size() || line[pos] == '\t') {
                if (fieldIdx == SAM_QUAL && pos > fieldStart) {
                    qual.insert(qual.end(), line.begin() + fieldStart, line.begin() + pos);
                }
                ++fieldIdx;
                fieldStart = pos + 1;
            }
        }
    }
    return qual;
}

/* Build a block of synthetic SAM alignment lines (11 mandatory fields). */
void buildSamBlock(RoughIOBlock* block, uint32_t numLines, uint32_t readLen)
{
    std::vector<size_t>& npos = block->getNpos();
    uint8_t* buffer = block->getBuffer();
    uint32_t offset = 0;
    std::mt19937 rng(1234);

    for (uint32_t i = 0; i < numLines; ++i) {
        std::string line;
        line += "read" + std::to_string(i);
        line += "\t99\tchrI\t";
        line += std::to_string(i * 100 + 1);
        line += "\t60\t";
        line += std::to_string(readLen) + "M\t";
        line += "=\t";
        line += std::to_string(i * 100 + 100);
        line += "\t200\t";
        for (uint32_t j = 0; j < readLen; ++j) {
            line += "ACGT"[rng() % 4];
        }
        line += "\t";
        appendQuality(line, readLen, rng);
        line += "\n";

        memcpy(buffer + offset, line.data(), line.size());
        offset += (uint32_t)line.size();
        npos.push_back(offset - 1);
    }
    block->setDataLen(offset);
    block->setBlockType(SAM);
}

/*
 * Build a block of synthetic SAM lines whose QNAME column is `name(i)`; the other columns are the
 * minimum a SAM record needs, since the QNAME column is what the caller is looking at.
 */
template <typename NameFn>
void buildQnameBlock(RoughIOBlock* block, uint32_t numLines, NameFn name)
{
    std::vector<size_t>& npos = block->getNpos();
    uint8_t* buffer = block->getBuffer();
    uint32_t offset = 0;

    for (uint32_t i = 0; i < numLines; ++i) {
        std::string line = name(i);
        line += "\t99\tchrI\t";
        line += std::to_string(i * 100 + 1);
        line += "\t60\t10M\t=\t";
        line += std::to_string(i * 100 + 100);
        line += "\t200\tACGTACGTAC\t!!!!!!!!!!\n";

        memcpy(buffer + offset, line.data(), line.size());
        offset += (uint32_t)line.size();
        npos.push_back(offset - 1);
    }
    block->setDataLen(offset);
    block->setBlockType(SAM);
}

/* Build a block of synthetic FASTQ records (4 lines each). */
void buildFastqBlock(RoughIOBlock* block, uint32_t numRecords, uint32_t readLen)
{
    std::vector<size_t>& npos = block->getNpos();
    uint8_t* buffer = block->getBuffer();
    uint32_t offset = 0;
    std::mt19937 rng(5678);

    auto appendLine = [&](const std::string& s) {
        memcpy(buffer + offset, s.data(), s.size());
        offset += (uint32_t)s.size();
        buffer[offset++] = '\n';
        npos.push_back(offset - 1);
    };

    for (uint32_t i = 0; i < numRecords; ++i) {
        appendLine("@read" + std::to_string(i));

        std::string seq;
        for (uint32_t j = 0; j < readLen; ++j) seq += "ACGT"[rng() % 4];
        appendLine(seq);

        appendLine("+");

        std::string qual;
        appendQuality(qual, readLen, rng);
        appendLine(qual);
    }
    block->setDataLen(offset);
    block->setBlockType(FASTQ_GEN2);
}

/* Build a block of SAM lines whose QNAMEs follow an Illumina colon shape with
   either sparse (RNAS-like) or dense tail coordinates; every generated name is
   emitted twice to make the dedup layout win. */
void buildSparseQnameBlock(RoughIOBlock* block, bool sparse)
{
    uint8_t* buffer = block->getBuffer();
    std::vector<size_t>& npos = block->getNpos();
    std::mt19937 rng(2026);
    uint32_t offset = 0;
    std::vector<std::string> names;
    names.reserve(6000);
    for (uint32_t pair = 0; pair < 6000; ++pair) {
        const int tile = 1101 + (int)(pair % 40);
        const int x = sparse ? (1000 + (int)(rng() % 400) * 20)
                             : (1000 + (int)(rng() % 14000));
        const int y = sparse ? (1000 + (int)(rng() % 300) * 20)
                             : (1000 + (int)(rng() % 12000));
        names.push_back("VH00830:5:AAAMVLKHV:" + std::to_string(1 + (pair & 1u)) +
                        ":" + std::to_string(tile) + ":" + std::to_string(x) + ":" +
                        std::to_string(y));
    }
    for (uint32_t copy = 0; copy < 2; ++copy) {
        for (uint32_t pair = 0; pair < names.size(); ++pair) {
            std::string line = names[pair] + "\t0\tchr1\t" + std::to_string(pair + 1) +
                               "\t60\t10M\t=\t1\t10\tACGTACGTAC\tIIIIIIIIII\n";
            memcpy(buffer + offset, line.data(), line.size());
            offset += (uint32_t)line.size();
            npos.push_back(offset - 1);
        }
    }
    block->setDataLen(offset);
    block->setBlockType(SAM);
}

} // namespace

class CodecSelectorTest : public ::testing::Test {
protected:
    void SetUp() override
    {
        coder_ns::register_alloc_proc(MemoryUtil::safeAlloc<uint8_t>);
        coder_ns::register_realloc_proc(MemoryUtil::safeRealloc<uint8_t>);
        coder_ns::register_free_func(MemoryUtil::safeFree<void>);
        coder_ns::initFcCoder();
    }
};

TEST_F(CodecSelectorTest, SmallSampleIsSkipped)
{
    std::vector<uint8_t> data(1024, 'A');
    FieldCodecSelection sel = CodecSelector::selectCoder(data.data(), (uint32_t)data.size());
    EXPECT_EQ(sel.status, FieldStatus::SKIPPED);
}

TEST_F(CodecSelectorTest, NullDataIsSkipped)
{
    FieldCodecSelection sel = CodecSelector::selectCoder(nullptr, 1 << 20);
    EXPECT_EQ(sel.status, FieldStatus::SKIPPED);
}

TEST_F(CodecSelectorTest, QualitySampleIsSelectedAndCompresses)
{
    std::vector<uint8_t> data = makeQualityData(256 << 10, 42);
    /* coder_bwt_cm is opted in so the list holds two coders: a one-entry list is now
     * taken without a trial (see ExplicitCandidateListDrivesSelection), and this test
     * is about the measuring path. */
    FieldCodecSelection sel = CodecSelector::selectCoder(data.data(), (uint32_t)data.size(),
                                                         false, nullptr, /*allowBwtCm=*/true);
    EXPECT_EQ(sel.status, FieldStatus::SELECTED);
    EXPECT_GT(sel.bestCompLen, 0u);
    EXPECT_LT(sel.bestCompLen, sel.sampleLen);
}

/*
 * Line-by-line encode/decode round-trip consistency of coder_affix_match. It is a per-line
 * encoder whose prefix/suffix matching depends on the previous line; feeding data line by line
 * is exactly how the SAM regular fields (FLAG/POS/CIGAR, etc.) are fed when it is selected.
 */
TEST_F(CodecSelectorTest, AffixCoderLineRoundTrip)
{
    const char* lines[] = {"99\t", "147\t", "83\t", "16\t", "0\t", "137\t"};
    std::string data;
    std::vector<uint32_t> lens;
    for (int i = 0; i < 4000; ++i) {
        for (size_t j = 0; j < sizeof(lines) / sizeof(lines[0]); ++j) {
            data += lines[j];
            lens.push_back((uint32_t)strlen(lines[j]));
        }
    }
    std::vector<uint8_t> out(1 << 20, 0);
    coder_io io(out.data(), 1 << 20);
    {
        coder_affix_match c(&io);
        size_t pos = 0;
        for (size_t i = 0; i < lens.size(); ++i) {
            c.encode_line((const uint8_t*)data.data() + pos, lens[i]);
            pos += lens[i];
        }
        c.encode_flush();
    }
    std::vector<uint8_t> dec(1 << 20, 0);
    coder_io dio(out.data(), io.data_len);
    coder_affix_match d(&dio);
    size_t total = 0;
    for (size_t i = 0; i < lens.size(); ++i) {
        int32_t l = d.decode_line(dec.data() + total, lens[i], '\n', false);
        ASSERT_GE(l, 0) << "affix decode failed at line " << i;
        total += (size_t)l;
    }
    EXPECT_EQ(total, data.size());
    EXPECT_EQ(0, memcmp(dec.data(), data.data(), data.size()));
}

/*
 * Verifies the mechanism by which affix takes part in trial compression: with trialAffix enabled
 * and line samples provided, the selection can only improve (bestCompLen no larger than when affix
 * is not tried); with it disabled, AFFIX_MATCH is never selected, matching the existing path.
 * Whether affix wins depends on the data itself; no specific dataset is assumed to win here.
 */
TEST_F(CodecSelectorTest, AffixTrialMechanism)
{
    std::vector<std::string> parts;
    uint32_t total = 0;
    for (uint32_t i = 0; i < 40000; ++i) {
        parts.push_back("chr1:1000000" + std::to_string(i % 100) + "\t");
        total += (uint32_t)parts.back().size();
    }
    /* Reserve the buffer up front so the pointers in LineSample remain valid after concatenation. */
    std::string column;
    column.reserve(total);
    std::vector<LineSample> lines;
    lines.reserve(parts.size());
    for (size_t i = 0; i < parts.size(); ++i) {
        LineSample ls;
        ls.data = (const uint8_t*)column.data() + column.size();
        ls.len = (uint32_t)parts[i].size();
        column += parts[i];
        lines.push_back(ls);
    }
    ASSERT_GE(column.size(), (size_t)(64u << 10)) << "sample too small";

    FieldCodecSelection withAffix = CodecSelector::selectCoder(
        (const uint8_t*)column.data(), (uint32_t)column.size(), true, &lines);
    ASSERT_EQ(withAffix.status, FieldStatus::SELECTED);
    EXPECT_GT(withAffix.bestCompLen, 0u);

    /* coder_fc was measured inside the same trial; the winner (fc or affix) can only
     * be smaller, which is the point of adding the candidate. */
    uint32_t fcLen = 0;
    for (uint32_t i = 0; i < withAffix.trialCount; ++i) {
        if (withAffix.trialCoder[i] == CoderType::FC) {
            fcLen = withAffix.trialLen[i];
        }
    }
    EXPECT_GT(fcLen, 0u);
    EXPECT_LE(withAffix.bestCompLen, fcLen)
        << "Adding the affix candidate must not make the selected result worse";

    /*
     * selectCoder(..., trialAffix=false) builds the one-entry list {coder_fc}, which is
     * taken directly: no trial runs, so nothing is measured (bestCompLen 0) and no coder
     * other than fc can be named.
     */
    FieldCodecSelection withoutAffix = CodecSelector::selectCoder(
        (const uint8_t*)column.data(), (uint32_t)column.size(), false);
    ASSERT_EQ(withoutAffix.status, FieldStatus::SELECTED);
    EXPECT_NE(withoutAffix.selectedCoder, CoderType::AFFIX_MATCH);
    EXPECT_EQ(withoutAffix.selectedCoder, CoderType::FC);
    EXPECT_EQ(withoutAffix.bestCompLen, 0u);
}

/*
 * Measured on 1MB of real QUAL extracted from con_sorted.sam:
 *   bwt_cm 26.60% < fc 27.23% < simple_rc 32.46%.
 * So the selector must pick bwt_cm here; that ratio also beats CRAM FQZ
 * (~28.7%), which is the compression target for the QUAL field.
 */
TEST_F(CodecSelectorTest, RealQualityPrefersBwtCm)
{
    std::string samPath = findRealSamFile();
    if (samPath.empty()) {
        GTEST_SKIP() << "con_sorted.sam fixture not found";
    }
    std::vector<uint8_t> qual = extractRealQuality(samPath, 1 << 20);
    ASSERT_GE(qual.size(), (size_t)(64u << 10)) << "not enough QUAL data extracted";

    FieldCodecSelection sel = CodecSelector::selectCoder(qual.data(), (uint32_t)qual.size());
    ASSERT_EQ(sel.status, FieldStatus::SELECTED);
    EXPECT_EQ(sel.selectedCoder, CoderType::BWT_CM);
    EXPECT_LT(sel.ratio(), 0.29) << "selected coder should beat CRAM FQZ on QUAL";
}

TEST_F(CodecSelectorTest, AnalyzeNullBlockFails)
{
    PreprocessInfo info;
    EXPECT_EQ(CodecSelector::analyze(nullptr, 0, info), -1);
}

TEST_F(CodecSelectorTest, AnalyzeUnsupportedTypeIsNoOp)
{
    RoughIOBlock block(1 << 20);
    block.setBlockType(BINARY);
    PreprocessInfo info;
    EXPECT_EQ(CodecSelector::analyze(&block, 0, info), 0);
    EXPECT_FALSE(info.isDone());
    EXPECT_TRUE(info.fields.empty());
}

TEST_F(CodecSelectorTest, AnalyzeSamBlockSelectsLargeFields)
{
    RoughIOBlock block(1 << 20);
    buildSamBlock(&block, 1000, 90);

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 0, info), 0);
    info.markDone();
    EXPECT_TRUE(info.isDone());
    EXPECT_EQ(info.fileType, SAM);
    ASSERT_EQ(info.fields.size(), (size_t)SAM_FIELD_COUNT_SELECT);

    EXPECT_EQ(info.fields[SAM_QUAL].status, FieldStatus::SELECTED);
    EXPECT_EQ(info.fields[SAM_SEQ].status, FieldStatus::SELECTED);
    EXPECT_LT(info.fields[SAM_QUAL].bestCompLen, info.fields[SAM_QUAL].sampleLen);

    EXPECT_EQ(info.fields[SAM_FLAG].status, FieldStatus::SKIPPED);
    EXPECT_EQ(info.fields[SAM_MAPQ].status, FieldStatus::SKIPPED);
}

/*
 * The QNAME column's layout is a file-level verdict, and it is this stage that takes it: the two
 * layouts are encoders, so the pre-selection runs both on a sample of the block and the block pass
 * only reads the answer. These pin the analysis reaching the encoders and the verdict matching the
 * trial the per-field table reports.
 *
 * A single FASTQ's names - one constant prefix, locally ordered numbers - are what the affix
 * segmentation exists for: the prefix is shared by every line and the number column is a counter
 * (measured: 0.17% against coder_qname's 14.69% on 1000 such names).
 */
TEST_F(CodecSelectorTest, QnameLayoutPrefersAffixForSequentialNames)
{
    RoughIOBlock block(1 << 20);
    buildQnameBlock(&block, 1000, [](uint32_t i) { return "SRR001." + std::to_string(i); });

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 0, info), 0);
    info.markDone();

    EXPECT_EQ(info.fields[SAM_QNAME].status, FieldStatus::SELECTED);
    EXPECT_EQ(info.fields[SAM_QNAME].selectedCoder, CoderType::AFFIX_MATCH);
    EXPECT_EQ(info.qnameUseAffix.load(), 1);
    /* The verdict is the trial's own outcome, and both layouts were measured. */
    ASSERT_GE(info.fields[SAM_QNAME].trialCount, 2u);
    EXPECT_LT(info.fields[SAM_QNAME].bestCompLen, info.fields[SAM_QNAME].decidedLen);
}

/*
 * The other way round: a concatenated file alternates prefixes and its numbers are globally
 * random, so there is no adjacent prefix for the segmentation to hold on to and the per-line
 * dictionary wins (measured: 35.02% against 35.91%).
 */
TEST_F(CodecSelectorTest, QnameLayoutPrefersQnameForConcatenatedNames)
{
    RoughIOBlock block(1 << 20);
    std::mt19937 rng(4321);
    buildQnameBlock(&block, 1000, [&rng](uint32_t i) {
        return std::string(i % 2 ? "B" : "A") + ".R" + std::to_string(rng() % 1000000000000ull);
    });

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 0, info), 0);
    info.markDone();

    EXPECT_EQ(info.fields[SAM_QNAME].status, FieldStatus::SELECTED);
    EXPECT_EQ(info.fields[SAM_QNAME].selectedCoder, CoderType::QNAME);
    EXPECT_EQ(info.qnameUseAffix.load(), 0);
}

/*
 * The field's own tab is a separator too - it is what ends the column - so names built from no
 * punctuation at all still yield one segment, the whole field, and a layout is still chosen. That
 * is what makes the verdict available for every valid SAM block rather than only for names built
 * from punctuation, and it is the degenerate end of the analysis: one shared prefix, and nothing
 * for the dictionary to hold on to.
 */
TEST_F(CodecSelectorTest, QnameLayoutDecidesEvenWithoutAnInnerSeparator)
{
    RoughIOBlock block(1 << 20);
    buildQnameBlock(&block, 1000, [](uint32_t i) { return "read" + std::to_string(i); });

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 0, info), 0);
    info.markDone();

    EXPECT_EQ(info.qnameUseAffix.load(), 1);
    EXPECT_EQ(info.fields[SAM_QNAME].status, FieldStatus::SELECTED);
    EXPECT_EQ(info.fields[SAM_QNAME].selectedCoder, CoderType::AFFIX_MATCH);
}

TEST_F(CodecSelectorTest, AnalyzeFastqBlockSelectsSeqAndQual)
{
    RoughIOBlock block(1 << 20);
    buildFastqBlock(&block, 1000, 90);

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 0, info), 0);
    info.markDone();
    EXPECT_TRUE(info.isDone());
    ASSERT_EQ(info.fields.size(), (size_t)FQ_FIELD_COUNT);

    EXPECT_EQ(info.fields[FQ_SEQ].status, FieldStatus::SELECTED);
    EXPECT_EQ(info.fields[FQ_QUAL].status, FieldStatus::SELECTED);
    EXPECT_LT(info.fields[FQ_QUAL].bestCompLen, info.fields[FQ_QUAL].sampleLen);
}

/*
 * The prior is a one-time fixed cost that pays off only when the total QUAL volume is large
 * enough. Small inputs must not train, otherwise every small file carries an auxiliary block
 * for nothing.
 */
TEST_F(CodecSelectorTest, QualPriorSkippedForSmallInput)
{
    RoughIOBlock block(1 << 20);
    buildSamBlock(&block, 1000, 90);

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 1ull << 20, info), 0);
    EXPECT_TRUE(info.qualPrior().empty());
    EXPECT_EQ(info.qualPriorTrainedBytes(), 0u);
}

/* When the input length is unknown (pipe), treat it as needing the prior: skipping the prior risks unbounded loss, whereas writing it unnecessarily has only a bounded cost. */
TEST_F(CodecSelectorTest, QualPriorKeptWhenInputSizeUnknown)
{
    RoughIOBlock blockSmall(1 << 20);
    buildSamBlock(&blockSmall, 1000, 90);
    PreprocessInfo gated;
    ASSERT_EQ(CodecSelector::analyze(&blockSmall, 1ull << 20, gated), 0);

    RoughIOBlock block(1 << 20);
    buildSamBlock(&block, 1000, 90);
    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 0, info), 0);

    if (info.fields[SAM_QUAL].selectedCoder == CoderType::FCV2) {
        /*
         * analyze() only records the request; the snapshot itself is trained
         * later, once the reader thread has accumulated the pre-training blocks
         * (see CompressEngine::finalizePretrain). So the decision must be read
         * from wantQualPrior(), not from qualPrior(), which is still empty here
         * by design.
         */
        EXPECT_TRUE(info.wantQualPrior());
        EXPECT_FALSE(gated.wantQualPrior());
    }
}

TEST_F(CodecSelectorTest, CoderForFallsBackWhenNotSelected)
{
    PreprocessInfo info;
    info.fields.resize(SAM_FIELD_COUNT);
    info.fields[SAM_QUAL].status = FieldStatus::SELECTED;
    info.fields[SAM_QUAL].selectedCoder = CoderType::SIMPLE_RC;
    info.fields[SAM_SEQ].status = FieldStatus::SKIPPED;
    info.markDone();

    EXPECT_EQ(info.coderFor(SAM_QUAL, CoderType::BWT_CM), CoderType::SIMPLE_RC);
    EXPECT_EQ(info.coderFor(SAM_SEQ, CoderType::BWT_CM), CoderType::BWT_CM);
    EXPECT_EQ(info.coderFor(999, CoderType::FC), CoderType::FC);
}

/*
 * The config table is the single source of candidate and default coders for each field; both the
 * trial-compression scope and the actuator fallback read from it. Asserts a few representative
 * fields: FLAG has an affix candidate and defaults to bwt_cm; SEQ defaults to fc; PNEXT/TLEN/QUAL
 * have no generic candidates (fixed strategy / dedicated path); OPTION (column 12) is included in
 * the affix candidates.
 */
TEST_F(CodecSelectorTest, SamFieldCoderConfigTable)
{
    ASSERT_EQ(samFieldCoderConfig(SAM_QNAME)->fallback, CoderType::BWT_CM);
    ASSERT_TRUE(samFieldCandidate(SAM_FLAG, CoderType::AFFIX_MATCH));
    ASSERT_TRUE(samFieldCandidate(SAM_FLAG, CoderType::FC));
    ASSERT_FALSE(samFieldCandidate(SAM_QNAME, CoderType::AFFIX_MATCH));
    ASSERT_TRUE(samFieldCoderConfig(SAM_PNEXT)->candidates.empty());
    ASSERT_TRUE(samFieldCoderConfig(SAM_TLEN)->candidates.empty());
    /* QUAL is the one field whose candidates are consumed by a dedicated path
     * (QualSelector) instead of the generic trial, so they are asserted through
     * the qualCoderCandidate accessor the selector itself uses. AFFIX_MATCH must
     * stay out of the row: it would drag QUAL into the generic affix trial.
     * BWT_CM is deliberately not a QUAL candidate: it is by far the most
     * expensive per-candidate trial on large QUAL blocks and it loses to fcv2 on
     * the short reads where fcv2 applies, so it was removed from the set. */
    ASSERT_TRUE(qualCoderCandidate(CoderType::QUAL));
    ASSERT_TRUE(qualCoderCandidate(CoderType::FCV2));
    ASSERT_FALSE(qualCoderCandidate(CoderType::BWT_CM));
    ASSERT_FALSE(qualCoderCandidate(CoderType::FC));
    ASSERT_FALSE(samFieldCandidate(SAM_QUAL, CoderType::AFFIX_MATCH));
    ASSERT_EQ(samFieldCoderConfig(SAM_SEQ)->fallback, CoderType::FC);
    ASSERT_EQ(samFieldCoderConfig(SAM_QUAL)->fallback, CoderType::QUAL);
    ASSERT_TRUE(samFieldCandidate(11u, CoderType::AFFIX_MATCH));   /* OPTION */
    ASSERT_EQ(samFieldDefaultCoder(SAM_CIGAR, CoderType::BWT_CM), CoderType::BWT_CM);
    ASSERT_EQ(samFieldDefaultCoder(999, CoderType::FC), CoderType::FC);   /* out-of-range falls through to the fallback */
}

/*
 * The candidate list is split by compression profile (-m): default offers the
 * ratio coders, fast only the speed coders. This is what makes the selection
 * architecture configurable per mode.
 */
TEST_F(CodecSelectorTest, BamFieldCoderConfigTableMatchesSam)
{
    ASSERT_NE(bamFieldCoderConfig(SAM_QNAME), nullptr);
    for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
        ASSERT_NE(samFieldCoderConfig(f), nullptr);
        ASSERT_NE(bamFieldCoderConfig(f), nullptr);
        EXPECT_EQ(bamFieldCoderConfig(f)->fallback, samFieldCoderConfig(f)->fallback);
        EXPECT_EQ(bamFieldCandidates(f, PBGZ_MODE_DEFAULT),
                  samFieldCandidates(f, PBGZ_MODE_DEFAULT));
        EXPECT_EQ(bamFieldCandidates(f, PBGZ_MODE_FAST),
                  samFieldCandidates(f, PBGZ_MODE_FAST));
        EXPECT_EQ(bamFieldDefaultCoder(f, PBGZ_MODE_DEFAULT, CoderType::BWT_CM),
                  samFieldDefaultCoder(f, PBGZ_MODE_DEFAULT, CoderType::BWT_CM));
        EXPECT_EQ(bamFieldDefaultCoder(f, PBGZ_MODE_FAST, CoderType::BWT_CM),
                  samFieldDefaultCoder(f, PBGZ_MODE_FAST, CoderType::BWT_CM));
    }
    EXPECT_EQ(bamFieldDefaultCoder(999, CoderType::FC), CoderType::FC);
    EXPECT_EQ(CoderFactory::bamFieldCoderForMode(SAM_SEQ, PBGZ_MODE_DEFAULT, CoderType::FC),
              CoderType::FC);
    EXPECT_EQ(CoderFactory::bamFieldCoderForMode(SAM_SEQ, PBGZ_MODE_FAST, CoderType::FC),
              CoderType::RANS);
}

/* BAM preprocessing reads BamColumns directly (no temporary SAM text sample) and uses
   the BAM field table; the field trials still produce selected QNAME/SEQ/QUAL verdicts. */
TEST_F(CodecSelectorTest, AnalyzeBamBlockUsesColumnsDirectly)
{
    const uint32_t n = 3000;
    auto cols = std::make_shared<BamColumns>();
    cols->nRecords = n;
    cols->columnsBuilt = true;
    cols->recordStreamOffset = 0;
    const std::string bases = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC";
    std::string quals(bases.size(), 'I');
    for (uint32_t i = 0; i < n; ++i) {
        cols->flag.push_back(0);
        cols->refId.push_back(-1);
        cols->pos.push_back(-1);
        cols->mapq.push_back(0);
        cols->nextRefId.push_back(-1);
        cols->nextPos.push_back(-1);
        cols->tlen.push_back(0);
        const std::string name = "SRR001." + std::to_string(i);
        cols->qname.insert(cols->qname.end(), name.begin(), name.end());
        cols->qnameLen.push_back((uint32_t)name.size());
        cols->cigarLen.push_back(0);
        cols->seq.insert(cols->seq.end(), bases.begin(), bases.end());
        cols->seqLen.push_back((uint32_t)bases.size());
        cols->lSeq.push_back((int32_t)bases.size());
        cols->qual.insert(cols->qual.end(), quals.begin(), quals.end());
        cols->qualMissing.push_back(0);
        cols->tagsLen.push_back(0);
    }

    RoughIOBlock block(1 << 20);
    block.setBlockType(BAM);
    block.setBamColumns(cols);

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyzeBam(&block, 0, info), 0);
    info.markDone();
    EXPECT_EQ(info.fileType, BAM);
    ASSERT_EQ(info.fields.size(), (size_t)SAM_FIELD_COUNT_SELECT);
    EXPECT_EQ(info.fields[SAM_QNAME].status, FieldStatus::SELECTED);
    EXPECT_EQ(info.fields[SAM_SEQ].status, FieldStatus::SELECTED);
    EXPECT_EQ(info.fields[SAM_QUAL].status, FieldStatus::SELECTED);
    EXPECT_GT(info.scannedBytes, 0u);
    EXPECT_GT(info.sampleBytes, 0u);
    EXPECT_NE(info.qnameUseAffix.load(), -1);
}

TEST_F(CodecSelectorTest, CandidateListsAreProfileSpecific)
{
    const std::vector<CoderType>& defaultProfile = samFieldCandidates(SAM_SEQ, PBGZ_MODE_DEFAULT);
    /* SEQ's candidate list no longer offers bwt_cm (removed like QUAL's); it
     * stays only as the payload's length fallback and the mval sub-stream. */
    EXPECT_EQ(std::find(defaultProfile.begin(), defaultProfile.end(), CoderType::BWT_CM), defaultProfile.end());
    EXPECT_NE(std::find(defaultProfile.begin(), defaultProfile.end(), CoderType::FC), defaultProfile.end());

    const std::vector<CoderType>& fast = samFieldCandidates(SAM_SEQ, PBGZ_MODE_FAST);
    ASSERT_EQ(fast.size(), (size_t)1);
    EXPECT_EQ(fast[0], CoderType::RANS);

    EXPECT_EQ(samFieldDefaultCoder(SAM_SEQ, PBGZ_MODE_DEFAULT, CoderType::FC), CoderType::FC);
    EXPECT_EQ(samFieldDefaultCoder(SAM_SEQ, PBGZ_MODE_FAST, CoderType::FC), CoderType::RANS);

    /* A field without generic candidates (PNEXT/TLEN) stays out in both modes. */
    EXPECT_TRUE(samFieldCandidates(SAM_PNEXT, PBGZ_MODE_DEFAULT).empty());
    EXPECT_TRUE(samFieldCandidates(SAM_PNEXT, PBGZ_MODE_FAST).empty());
}

/*
 * The registry is the -m gate: a coder declares the profiles it belongs to, and
 * coder_bwt_cm additionally only competes from -l 8 up (it is the slowest of
 * the ratio coders).
 */
TEST_F(CodecSelectorTest, CoderRegistryGatesByProfileAndLevel)
{
    EXPECT_TRUE(CoderFactory::eligibleProfile(CoderType::BWT_CM, PBGZ_MODE_DEFAULT));
    EXPECT_FALSE(CoderFactory::eligibleProfile(CoderType::BWT_CM, PBGZ_MODE_FAST));
    EXPECT_TRUE(CoderFactory::eligibleProfile(CoderType::RANS, PBGZ_MODE_FAST));
    EXPECT_FALSE(CoderFactory::eligibleProfile(CoderType::RANS, PBGZ_MODE_DEFAULT));

    EXPECT_FALSE(CoderFactory::eligible(CoderType::BWT_CM, PBGZ_MODE_DEFAULT, 7));
    EXPECT_TRUE(CoderFactory::eligible(CoderType::BWT_CM, PBGZ_MODE_DEFAULT, 8));
    EXPECT_TRUE(CoderFactory::eligible(CoderType::FC, PBGZ_MODE_DEFAULT, 1));

    /* Every creatable coder has a descriptor, and its magic round-trips through
     * the decode-side lookup. */
    const CoderType creatable[] = {CoderType::BWT_CM, CoderType::FC, CoderType::AFFIX_MATCH,
                                   CoderType::ARITH, CoderType::RANS};
    for (CoderType t : creatable) {
        ASSERT_TRUE(CoderFactory::canMake(t));
        const CoderDescriptor* d = CoderFactory::descriptor(t);
        ASSERT_NE(d, nullptr);
        EXPECT_NE(CoderFactory::descriptorByMagic(coderTypeToMagic(t)), nullptr);
    }
    /* QUAL/FCV2 have dedicated paths and are not creatable through the factory. */
    EXPECT_FALSE(CoderFactory::canMake(CoderType::QUAL));
    EXPECT_FALSE(CoderFactory::canMake(CoderType::FCV2));
}

/*
 * The generic trial walks an explicit candidate list, so a coder added to the
 * config competes without touching any actuator. Restricting the list to a
 * single coder makes that one the verdict without a trial: there is nothing to
 * compare, so the (expensive) sample compression is skipped and no size is
 * measured.
 */
TEST_F(CodecSelectorTest, ExplicitCandidateListDrivesSelection)
{
    std::vector<uint8_t> data = makeQualityData(256 << 10, 7);
    std::vector<CoderType> onlyRans{CoderType::RANS};
    FieldCodecSelection sel = CodecSelector::selectCoder(data.data(), (uint32_t)data.size(),
                                                         nullptr, onlyRans);
    ASSERT_EQ(sel.status, FieldStatus::SELECTED);
    EXPECT_EQ(sel.selectedCoder, CoderType::RANS);
    EXPECT_EQ(sel.bestCompLen, 0u);   /* not measured: one-entry list */
    EXPECT_EQ(sel.trialCount, 0u);    /* no trial record either */
}

/* Variable separator shapes make the QNAME split unavailable; the selector must return the
   whole-column verdict instead of walking a short per-line position vector. */
TEST_F(CodecSelectorTest, QnameLayoutHandlesVariableSeparatorShapes)
{
    RoughIOBlock block(1 << 20);
    buildQnameBlock(&block, 1000, [](uint32_t i) {
        std::string q;
        if (i % 2 == 0) {
            q = "Other_RNA_exon_exon_ENSRNOG00000032748|Abcc1|10|11261142|11261318///"
                "MN01080:7:000H37TCT:1:21103:19852:";
        } else {
            q = "Genome///MN01080:7:000H37TCT:1:11102:17240:";
        }
        return q + std::to_string(i);
    });

    PreprocessInfo info;
    ASSERT_EQ(CodecSelector::analyze(&block, 0, info), 0);
    info.markDone();
}

/*
 * The first-block QNAME trial is only a seed. The reader-thread confirmation adds
 * later blocks and flips the layout when the cumulative evidence is clear; this is
 * what recovers the default-level QNAME regression on MHC-sized files.
 */
TEST_F(CodecSelectorTest, ConfirmQnameLayoutSwitchesAfterLaterBlocks)
{
    RoughIOBlock block(1 << 20);
    buildQnameBlock(&block, 1000, [](uint32_t i) {
        return "SRR001." + std::to_string(i);
    });

    block.setBlockId(1);
    PreprocessInfo info;
    info.qnameConfirmed = false;
    info.qnameUseAffix.store(0);
    info.qnameInitialBlockId = UINT32_MAX;

    for (int i = 0; i < 4; ++i) {
        EXPECT_TRUE(CodecSelector::confirmQnameLayout(&block, info));
    }
    EXPECT_TRUE(info.qnameConfirmed);
    EXPECT_GT(info.qnameConfirmBlocks, 0u);
    EXPECT_EQ(info.qnameUseAffix.load(), 1);
}

/* Concatenated/random names prefer coder_qname; confirmation must not flip them
   merely because it saw more blocks. */
TEST_F(CodecSelectorTest, ConfirmQnameLayoutKeepsQnameForConcatenatedNames)
{
    RoughIOBlock block(1 << 20);
    std::mt19937 rng(4321);
    buildQnameBlock(&block, 1000, [&rng](uint32_t i) {
        return std::string(i % 2 ? "B" : "A") + ".R" + std::to_string(rng() % 1000000000000ull);
    });
    block.setBlockId(1);

    PreprocessInfo info;
    info.qnameConfirmed = false;
    info.qnameUseAffix.store(0);
    info.qnameInitialBlockId = UINT32_MAX;

    for (int i = 0; i < 4; ++i) {
        EXPECT_TRUE(CodecSelector::confirmQnameLayout(&block, info));
    }
    EXPECT_TRUE(info.qnameConfirmed);
    EXPECT_EQ(info.qnameUseAffix.load(), 0);
}

/* Trial winner policy by level: L8 allows only a clearly faster coder within a tiny
 * size penalty to win, while L9 ignores timing and selects strictly by compressed size. */
TEST_F(CodecSelectorTest, TrialWinnerPolicyByLevel)
{
    FieldCodecSelection sel;
    sel.sampleLen = 100000;
    sel.addTrial(CoderType::FC, 1000, 1000);     /* smallest, slower */
    sel.addTrial(CoderType::RANS, 1005, 10);     /* within 0.5%, 100x faster */
    uint32_t chosenLen = 0;

    EXPECT_EQ(CodecSelector::chooseTrialWinner(sel, 9, chosenLen), CoderType::FC);
    EXPECT_EQ(chosenLen, 1000u);
    EXPECT_EQ(CodecSelector::chooseTrialWinner(sel, 8, chosenLen), CoderType::RANS);
    EXPECT_EQ(chosenLen, 1005u);

    /* Outside the 0.5% size guard or below the 3x speed threshold stays on the size winner. */
    FieldCodecSelection tooBig;
    tooBig.addTrial(CoderType::FC, 1000, 1000);
    tooBig.addTrial(CoderType::RANS, 1006, 10);
    EXPECT_EQ(CodecSelector::chooseTrialWinner(tooBig, 8, chosenLen), CoderType::FC);
    EXPECT_EQ(chosenLen, 1000u);

    FieldCodecSelection notFastEnough;
    notFastEnough.addTrial(CoderType::FC, 1000, 1000);
    notFastEnough.addTrial(CoderType::RANS, 1005, 400);
    EXPECT_EQ(CodecSelector::chooseTrialWinner(notFastEnough, 8, chosenLen), CoderType::FC);

    /* Levels below 8 keep the deterministic size-only verdict. */
    EXPECT_EQ(CodecSelector::chooseTrialWinner(sel, 5, chosenLen), CoderType::FC);
    EXPECT_EQ(chosenLen, 1000u);
}

/* The sparse numeric QNAME path is gated strictly by data shape: it opens only
 * for a dedup layout with sparse numeric tail segments, and stays closed for the
 * same layout with dense coordinates. */
TEST_F(CodecSelectorTest, QnameSparseGateFollowsSegmentShape)
{
    {
        RoughIOBlock block(4 << 20);
        buildSparseQnameBlock(&block, true);
        PreprocessInfo info;
        ASSERT_EQ(CodecSelector::analyze(&block, (1ull << 30), info), 0);
        ASSERT_EQ(info.fields[SAM_QNAME].status, FieldStatus::SELECTED);
        EXPECT_EQ(info.fields[SAM_QNAME].selectedCoder, CoderType::AFFIX_MATCH);
        // The dedup layout wins on repeated names; the sparse tail opens the gate.
        EXPECT_EQ(info.qnameUseAffix.load(), 2);
        EXPECT_TRUE(info.qnameSparseNumericEnabled());
    }
    {
        RoughIOBlock block(4 << 20);
        buildSparseQnameBlock(&block, false);
        PreprocessInfo info;
        ASSERT_EQ(CodecSelector::analyze(&block, (1ull << 30), info), 0);
        ASSERT_EQ(info.fields[SAM_QNAME].status, FieldStatus::SELECTED);
        // Dense coordinates must not enter the sparse path even under dedup.
        EXPECT_FALSE(info.qnameSparseNumericEnabled());
        EXPECT_EQ(info.qnameUseAffix.load(), 2);
    }
}
