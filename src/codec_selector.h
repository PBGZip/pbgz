/*
 * codec_selector.h - Codec pre-selection for the file preprocessing module
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <stdint.h>
#include <string>
#include <vector>

#include "pbgz_types.h"
#include "preprocess_info.h"
#include "qual_selector.h"

class RoughIOBlock;
class Reference;
struct BamColumns;
struct ChromosomeInfo;

/* A per-field sample split into lines, fed line by line to line-based coders
   (coder_affix_match); the trailing tab is included. */
struct LineSample {
    const uint8_t* data;
    uint32_t len;
};

/*
 * CodecSelector: codec pre-selection step of file preprocessing. It samples the first
 * data block, splits it into per-field byte streams, trial-compresses each with every
 * candidate coder, and records the best in a PreprocessInfo.
 *
 * Self-contained (parses the block itself) and failure-safe: fields too small or whose
 * trial fails are marked SKIPPED/FAILED and actuators fall back to defaults.
 */
class CodecSelector {
public:
    /* Cap on QUAL bytes used to train the prior; the gain past this point is
       negligible and the extra time delays worker startup. */
    static constexpr uint32_t QUAL_PRIOR_TRAIN_MAX = 45u * 1024u * 1024u; // TEMP

    /*
     * Analyze a sample of block and fill info. Returns 0 on success (including skipped
     * fields), -1 only on a fatal error. inputTotalBytes is the whole input size (0 when
     * unknown); mode selects per-field candidate lists; reference enables the SEQ trial.
     */
    static int32_t analyze(RoughIOBlock* block, uint64_t inputTotalBytes, PreprocessInfo& info,
                           uint8_t compressLevel = 5, uint8_t mode = PBGZ_MODE_DEFAULT,
                           Reference* reference = nullptr,
                           const std::vector<ChromosomeInfo>* headerChrs = nullptr);

    /*
     * BAM-specific preprocessing: analyze structured BamColumns directly (no temporary
     * SAM-text sample). Candidates and defaults come from kBamFieldCoderConfig, which
     * currently mirrors the SAM table but is maintained independently.
     */
    static int32_t analyzeBam(RoughIOBlock* block, uint64_t inputTotalBytes, PreprocessInfo& info,
                              uint8_t compressLevel = 5, uint8_t mode = PBGZ_MODE_DEFAULT,
                              Reference* reference = nullptr,
                              const std::vector<ChromosomeInfo>* headerChrs = nullptr);

    /*
     * Trial-compress one byte stream with every candidate coder and return the result.
     * Candidates are tried in registry trialPriority order, later ties losing. lines
     * supplies per-line samples for line-based coders (empty means they are skipped).
     */
    static FieldCodecSelection selectCoder(const uint8_t* data, uint32_t len,
                                           const std::vector<LineSample>* lines,
                                           const std::vector<CoderType>& candidates,
                                           uint8_t compressLevel = 5);

    /* Convenience overload: rebuilds the historical candidate set (coder_fc; plus
       coder_affix_match when trialAffix; plus coder_bwt_cm when allowBwtCm). */
    static FieldCodecSelection selectCoder(const uint8_t* data, uint32_t len,
                                           bool trialAffix = false,
                                           const std::vector<LineSample>* lines = nullptr,
                                           bool allowBwtCm = false,
                                           uint8_t compressLevel = 5);

    /* Pick the winner among a field's recorded trial results under the compression
       level's size/speed policy: levels below 8 and level 9 select by compressed size
       only; level 8 allows a clearly faster coder to win within a small size penalty.
       Exposed for tests; outLen receives the chosen coder's measured length. */
    static CoderType chooseTrialWinner(const FieldCodecSelection& sel, uint8_t compressLevel,
                                       uint32_t& outLen);

    /* Compare coder_bwt_cm and coder_arith on the rebuilt POS delta-varint stream (not
       the raw text). posLines/chrLines supply the per-line samples; returns SKIPPED when
       the stream is too small. */
    static FieldCodecSelection selectPosDeltaCoder(const std::vector<LineSample>& posLines,
                                                   const std::vector<LineSample>& chrLines,
                                                   std::vector<uint64_t>* varintCounts = nullptr,
                                                   uint8_t compressLevel = 5);

    /* Reader-thread second-stage QNAME layout confirmation: accumulates a few lines
       from later blocks and flips info.qnameUseAffix only when the alternative is
       clearly smaller. Safe to call on every SAM-text block; it stops after the first
       decisive sample. */
    static bool confirmQnameLayout(RoughIOBlock* block, PreprocessInfo& info);

    /* Structured-BAM counterpart of confirmQnameLayout: extracts the QNAME field from
       the raw record stream directly (the QNAME-only block is not a SAM record render)
       and runs the same second-stage confirmation. */
    static bool confirmBamQnameLayout(RoughIOBlock* block, PreprocessInfo& info);

    /* Reader-thread QUAL coder confirmation: samples the middle of later blocks,
       trials the incumbent QCM/QUAL coder against the other, and publishes an
       override only after enough evidence. No-op when the incumbent is FCV2 or
       another coder. Safe from any SAM-text block; stops after the decision. */
    static bool confirmQualCoder(RoughIOBlock* block, PreprocessInfo& info,
                                 uint8_t compressLevel);

    /* Cross-block QUAL accumulator for prior training, held by CompressEngine on the
       read thread; collection stops at QUAL_PRIOR_TRAIN_MAX. */
    struct QualPriorAccum {
        std::vector<QualSampleRecord> records;
        std::vector<uint32_t> freqByByte;
        uint64_t collectedBytes = 0;

        bool full() const { return collectedBytes >= QUAL_PRIOR_TRAIN_MAX; }
    };

    /* Append one block's QUAL records to the accumulator (capped at QUAL_PRIOR_TRAIN_MAX). */
    static void accumulateQualPrior(RoughIOBlock* block, QualPriorAccum& acc);

    /* Train fcv2 on the accumulated samples and export a snapshot; trainedBytes reports
       the bytes trained. params must match the compression-side tier. Empty on failure. */
    static std::vector<uint8_t> trainQualPriorModel(const QualPriorAccum& acc,
                                                    const QualFcv2Params& params,
                                                    uint64_t* trainedBytes);

private:
    static int32_t analyzeSam(RoughIOBlock* block, uint64_t inputTotalBytes, PreprocessInfo& info,
                              uint8_t compressLevel, uint8_t mode, Reference* reference,
                              const std::vector<ChromosomeInfo>* headerChrs);

    /* FASTQ: ID / SEQ / QUAL / comment, trialled with the FASTQ candidate lists under
       the run's mode and level. QUAL uses QualSelector's dedicated record-level path. */
    static int32_t analyzeFastq(RoughIOBlock* block, uint64_t inputTotalBytes, PreprocessInfo& info,
                                uint8_t compressLevel, uint8_t mode);

    /* Choose between affix segmentation and coder_qname for the QNAME column by running
       both. Fills info.fields[SAM_QNAME] and pins qnameUseAffix; false when there is
       nothing to choose. */
    static bool selectQnameLayout(RoughIOBlock* block, PreprocessInfo& info);

    /* Extract per-field concatenated samples from a block. */
    /* Collect QUAL record samples (not a concatenated column) because the quality
       coders need record boundaries, each record's bases, and the FLAG strand bit. */
    static void extractQualSamples(RoughIOBlock* block,
                                   std::vector<QualSampleRecord>& records,
                                   std::vector<uint32_t>& freqByByte,
                                   uint32_t sampleBudget,
                                   uint64_t qualBudget = UINT64_MAX);

    static uint32_t extractSamFieldSamples(RoughIOBlock* block,
                                       std::vector<std::string>& fieldBufs,
                                       std::vector<std::vector<LineSample>>& fieldLines,
                                       uint32_t sampleBudget,
                                       uint8_t mode);

    /* RNAME+POS line views for the POS delta trial, collected by line count so the
       trial sees block-like volume; only pointers are stored. */
    static uint32_t extractPosDeltaSamples(RoughIOBlock* block,
                                           std::vector<LineSample>& posLines,
                                           std::vector<LineSample>& chrLines,
                                           uint32_t maxLines);
    /* FASTQ sampling in one pass: per-field concatenated bytes, per-line views, and the
       QUAL per-record sample with alphabet counts. */
    static uint32_t extractFastqFieldSamples(RoughIOBlock* block,
                                         std::vector<std::string>& fieldBufs,
                                         std::vector<std::vector<LineSample>>& fieldLines,
                                         std::vector<QualSampleRecord>& qualRecords,
                                         std::vector<uint32_t>& qualFreq,
                                         uint32_t sampleBudget,
                                         uint64_t qualBudget = UINT64_MAX);

    /* Choose the smallest coder_bwt_cm block level whose size fits the sample. */
    static int pickBwtLevel(uint32_t sampleLen);
};
