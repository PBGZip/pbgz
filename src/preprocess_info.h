/*
 * preprocess_info.h - Data model for the file preprocessing module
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
#include <atomic>
#include <condition_variable>
#include <map>
#include <mutex>
#include <set>
#include <utility>
#include <vector>

#include "io_block.h"

/*
 * Candidate coders the pre-selector may trial-compress with. Magic strings match what
 * each coder writes into coder_io::meta, so decompression can dispatch on them.
 */
enum class CoderType : uint8_t {
    BWT_CM = 0,   /* coder_bwt_cm: BWT + context model (current default)   */
    FC,           /* coder_fc:     LZP + BWT + MTF + context range coder   */
    SIMPLE_RC,    /* coder_simple_rc: lossy, removed; kept only as an enum placeholder */
    FCV2,         /* coder_fcv2:   context-mixing coder for quality values (SAM QUAL only) */
    QUAL,         /* coder_qual:   quality-specific context model coder    */
    AFFIX_MATCH,  /* coder_affix_match: prefix/suffix matching column coder */
    ARITH,        /* coder_arith:  order-0 adaptive arithmetic byte-stream coder */
    ARITH_K,      /* coder_arith_k: htscodecs order-1 rANS byte coder (see coder_arith_k.h) */
    ARITH_CTX,      /* coder_arith_ctx: order-2 arithmetic context coder, SAM SEQ only */
    RANS,         /* coder_rans:   static order-0 entropy coder, fast preset only (never a trial candidate) */
    QCM,          /* coder_qcm:    order-2 context model for the quality column (see coder_qcm.h) */
    QNAME,        /* coder_qname:  the QNAME column's own coder; never a trial candidate */
    QNAME_DEDUP,  /* coder_qname_dedup: the QNAME dedup layout's flag/distance stream */
    COUNT
};

/* Map a CoderType to the magic string stored in block meta. */
static inline const char* coderTypeToMagic(CoderType type)
{
    switch (type) {
    case CoderType::BWT_CM:    return "coder_bwt_cm";
    case CoderType::FC:        return "coder_fc";
    case CoderType::SIMPLE_RC: return "coder_simple_rc";
    case CoderType::FCV2:      return "coder_fcv2";
    case CoderType::QUAL:      return "coder_qual";
    case CoderType::AFFIX_MATCH: return "coder_affix_match";
    case CoderType::ARITH:     return "coder_arith";
    case CoderType::ARITH_K:   return "coder_arith_k";
    case CoderType::ARITH_CTX:   return "coder_arith_ctx";
    case CoderType::RANS:      return "coder_rans";
    case CoderType::QCM:       return "coder_qcm";
    case CoderType::QNAME:     return "coder_qname";
    case CoderType::QNAME_DEDUP: return "coder_qname_dedup";
    default:                   return "unknown";
    }
}

/* Selection status for a single field. */
enum class FieldStatus : uint8_t {
    SELECTED = 0,  /* a coder was chosen successfully                  */
    FAILED,        /* trial compression failed; use the default coder  */
    SKIPPED        /* field not analyzed (empty / too small / n-a)     */
};

/*
 * Context parameter tier for the fcv2 quality coder, picked by QualSelector's trial
 * compression. Once selected it travels with PreprocessInfo to the compression side and
 * prior training; the decoder reads it back from the stream header. Field semantics are
 * defined in Fcv2Cfg in coder_fcv2.h.
 */
struct QualFcv2Params {
    int  cycleMax    = 96;
    int  cycleBucket = 16;
    int  prevShift   = 1;
    bool useDedup    = false;
    int  counterMode = 0;
    bool cycleWrap   = false;

    bool operator==(const QualFcv2Params& o) const
    {
        return cycleMax == o.cycleMax && cycleBucket == o.cycleBucket &&
               prevShift == o.prevShift && useDedup == o.useDedup &&
               counterMode == o.counterMode && cycleWrap == o.cycleWrap;
    }
    bool operator!=(const QualFcv2Params& o) const { return !(*this == o); }
};

/* Codec selection result for one field. */
struct FieldCodecSelection {
    FieldStatus status;
    CoderType   selectedCoder;
    uint32_t    sampleLen;
    uint32_t    bestCompLen;

    /* Trial-compression results per candidate coder: which coder, bytes produced, microseconds
       taken. The candidate set differs per field, so each field declares its list. Timings are
       indicative of order-of-magnitude differences, not small ones. */
    static const uint32_t TRIAL_MAX = 3;
    CoderType   trialCoder[TRIAL_MAX] = { CoderType::BWT_CM, CoderType::BWT_CM, CoderType::BWT_CM };
    uint32_t    trialLen[TRIAL_MAX] = { 0, 0, 0 };
    uint32_t    trialUs[TRIAL_MAX] = { 0, 0, 0 };
    uint32_t    trialCount = 0;

    /* Record one candidate's trial result; results beyond TRIAL_MAX are dropped outright and do not affect selection itself. */
    void addTrial(CoderType coder, uint32_t len, uint32_t usec)
    {
        if (trialCount >= TRIAL_MAX) {
            return;
        }
        trialCoder[trialCount] = coder;
        trialLen[trialCount] = len;
        trialUs[trialCount] = usec;
        trialCount++;
    }

    /* Sample bytes actually used to finalize the decision, and rounds run to get there.
       Evaluation starts small and doubles until the leader opens enough of a gap. */
    uint32_t    decidedLen = 0;
    uint32_t    rounds = 0;

    /* Context parameter tier carried when fcv2 is selected; meaningless for other coders. */
    QualFcv2Params fcv2Params;

    FieldCodecSelection()
        : status(FieldStatus::SKIPPED),
          selectedCoder(CoderType::BWT_CM),
          sampleLen(0),
          bestCompLen(0) {}

    /* Compression ratio of the selected coder on the sample (1.0 = no gain). */
    double ratio() const
    {
        return (sampleLen == 0) ? 1.0 : (double)bestCompLen / (double)sampleLen;
    }
};

/* SAM mandatory field indices (0-based, matching the SAM spec columns). */
enum SamField : uint32_t {
    SAM_QNAME = 0,
    SAM_FLAG,
    SAM_RNAME,
    SAM_POS,
    SAM_MAPQ,
    SAM_CIGAR,
    SAM_RNEXT,
    SAM_PNEXT,
    SAM_TLEN,
    SAM_SEQ,
    SAM_QUAL,
    SAM_FIELD_COUNT   /* 11 mandatory fields */
};

/* FASTQ field indices (one record = ID / SEQ / comment / QUAL lines). */
enum FastqField : uint32_t {
    FQ_ID = 0,
    FQ_SEQ,
    FQ_QUAL,
    FQ_COMMENT,
    FQ_FIELD_COUNT    /* 4 fields */
};

/*
 * Result of file preprocessing. Preprocessing runs once, independent of block-level
 * concurrency: the first worker to arrive runs the trial compression, others see
 * "in progress" and use their default coder without blocking. Publication is lock-free
 * (writer sets DONE with release, readers acquire-load it before consulting `fields`).
 */
enum class PreprocessState : uint8_t {
    IDLE = 0,
    RUNNING,
    DONE
};

struct PreprocessInfo {
    BlockType fileType;
    std::atomic<PreprocessState> state;

    /* Sum of the per-field sample lengths, excluding tab separators, newlines, and header lines. */
    uint32_t  sampleBytes;

    /* Raw data bytes actually scanned for analysis, i.e. the size of the slice taken from the head of the data block. */
    uint32_t  scannedBytes;

    std::vector<FieldCodecSelection> fields;

    /* Snapshot of the model fcv2 trained on QUAL accumulated across blocks, plus the amount
       of data it was trained on. Empty means no prior is available this run, so the caller
       falls back to cold start. */
    std::vector<uint8_t> qualPriorSnapshot;
    uint64_t qualPriorTrainingBytes;

    /* POS delta-varint file-level prior: a packed 256 x uint16 weight table
       (coder_arith::kPriorBytes bytes), produced directly during preprocessing and written
       into the file-level meta. Empty means no prior. */
    std::vector<uint8_t> posPriorSnapshot;

    /* Which coder codes the SEQ match stream ("m"), set once per file by the codec
       pre-selection (CodecSelector::selectSeqReferenceCoder). A value >= 0 is honored as-is;
       -1 means no verdict, and the coder side uses coder_bwt_cm. */
    std::atomic<int32_t> seqMatchCoder;

    /* Whether SEQ is written as the split layout (aligned M/=/X stream + inserted/soft-clipped
       stream) instead of one match stream: 1 = split, 0 = legacy, -1 = not decided. Decided once
       per file from a size trial on the pre-selection sample (see selectSeqReferenceCoder). */
    std::atomic<int32_t> seqSplitMode;

    /* OPTION value layout: 0 = one record-order stream, 1 = one column per tag, -1 undecided.
       Decided once per file on the first tags block by encoding both and keeping the smaller. */
    std::atomic<int32_t> tagLayout;
    /* BAM per-block binary-vs-columns decision: -1 undecided, 0 columns, 1 binary.
       The first few blocks trial both; afterwards only the winner is encoded. */
    std::atomic<int32_t> bamTrialMode;
    std::atomic<uint32_t> bamTrialBlocks;
    std::atomic<uint64_t> bamColSum;
    std::atomic<uint64_t> bamBinSum;
    /* Deterministic warm-up resolution for the legacy BAM binary/columns mode.
       The reader pre-scans blocks 1..4 for missing SEQ; if not every warm-up block
       has a missing-SEQ record the mode can never be chosen, so no worker waits.
       Otherwise blocks >4 wait until blocks 1..4 have both trialled and been
       marked done, and the mode is computed once from the accumulated sizes. */
    std::atomic<int32_t> bamWarmupModePossible{0};
    std::mutex bamWarmupMutex;
    std::condition_variable bamWarmupCv;
    std::set<uint32_t> bamWarmupDoneBlocks;
    bool bamWarmupResolved = false;
    uint64_t bamWarmupColSum = 0;
    uint64_t bamWarmupBinSum = 0;
    uint32_t bamWarmupSamples = 0;
    uint32_t bamWarmupMissingBlocks = 0;   /* reader thread only */
    /* File-level OPTION text candidate: -1 undecided, 1 = skip integer text on large
       tag blocks (typed clearly wins), 0 = keep the text candidate. */
    std::atomic<int32_t> tagTextSkip;
    /* Ordered warm-up/seed state for the BAM tag encoder: block 1 seeds the
       tag plan and tag text-skip verdict; blocks 1..64 contribute the tag-layout
       warm-up aggregate.  Later blocks wait for these values instead of racing
       with completion order. */
    std::condition_variable tagPlanCv;
    bool tagPlanSeeded = false;
    std::mutex tagTextSkipMutex;
    std::condition_variable tagTextSkipCv;
    bool tagTextSkipSeeded = false;
    std::mutex tagLayoutMutex;
    std::condition_variable tagLayoutCv;
    std::set<uint32_t> tagLayoutWarmupDone;

    /* No-usable-reference SEQ: 1 = block consensus, 0 = plain 2-bit bases, -1 = undecided.
       The first block trials both and the file keeps the smaller. */
    std::atomic<int32_t> seqSelfRefMode;

    /* Whether the first SEQ block already trialled its match coder against BWT. */
    std::atomic<int32_t> seqMatchTrialDone;

    /* Per-tag value layout chosen on the first tags block: one full trial per tag, then
       every later block encodes only the winner (SAM's file-level OPTION plan). */
    std::mutex tagPlanMutex;
    /* Tag-layout re-decision schedule: first block, +8, +32, +128 (SAM-style). */
    uint32_t tagLayoutSamples = 0;
    uint32_t tagLayoutFirstBlock = 0;
    uint32_t tagLayoutNextBlock = 0;
    /* Aggregate cost of both layouts over the warm-up blocks (file-level choice). */
    uint64_t tagCombSum = 0;
    uint64_t tagPerTagSum = 0;
    std::map<std::string, uint8_t> tagPlan;   /* 0 typed, 1 text, 2 delta */


    /* Which form the block's N positions travel in: 0 = absolute 4-byte offsets ("npos"),
       1 = varint deltas ("nposd"), 2 = runs ("nposr"), -1 while undecided. All three are
       measured and the smallest wins; measured once on the first block that has positions. */
    std::atomic<int32_t> nposForm;

    /* Which layout writes the QNAME column: 1 = affix segmentation, 0 = coder_qname's
       cross-line deduplication, 2 = affix segmentation of the block's first occurrences
       plus a separate repeat stream (see encodeQnameDedup), -1 while undecided. Decided
       from a sample of the first block (see CodecSelector::selectQnameLayout); -1 keeps
       the affix layout. */
    std::atomic<int32_t> qnameUseAffix;

    /* File-level gate set by the first-block QNAME layout trial: 1 when the
       chosen dedup layout also has sparse numeric tail segments (RNAS x/y shape),
       so later blocks may use the sparse segment layout and context-coded flags.
       0 keeps the existing QNAME code path untouched. */
    std::atomic<int32_t> qnameSparseNumeric;

    /* QUAL coder override from the reader-side multi-block confirmation; -1 means use the
       file-level fields[SAM_QUAL] verdict. Written only by CodecSelector::confirmQualCoder
       and read by compressQuality, so a late switch is safe: every block records its own
       coder in the stream meta. */
    std::atomic<int32_t> qualCoderOverride{-1};
    uint64_t qualConfirmIncumbent = 0;
    uint64_t qualConfirmChallenger = 0;
    uint32_t qualConfirmBlocks = 0;
    bool qualConfirmDone = false;

    /* Second-stage QNAME confirmation, run on the reader thread over later blocks.
       Sizes are compressed QNAME bytes for exactly the same trial lines; the first
       block's trial seeds them. When enough lines are seen, the alternative layout
       wins by QNAME_SWITCH_MARGIN percent, qnameUseAffix is flipped for subsequent
       blocks. Per-block QNAME meta records the layout, so earlier blocks stay valid. */
    int64_t qnameAffixSize = 0;
    int64_t qnameQnameSize = 0;
    int64_t qnameDedupSize = 0;
    uint64_t qnameTrialBytes = 0;
    uint32_t qnameTrialLines = 0;
    uint32_t qnameConfirmBlocks = 0;
    uint32_t qnameInitialBlockId = UINT32_MAX;
    bool qnameConfirmed = true;

    /* No-reference SEQ column layout, decided once per file on the first block that has
       data: 0 = ASCII (N inline), 1 = 2-bit codes + exception positions, -1 = undecided.
       The per-block trial cost two extra whole-block coder_fc passes (3x the SAM path's
       SEQ cost on N-rich blocks) for a ~0.6% size difference.
       seqNoRefMutex/seqNoRefCv order blocks by id so the lowest-id block that needs the
       layout decides it; without that worker scheduling could change the file layout. */
    std::atomic<int32_t> seqNoRefLayout{-1};
    std::mutex seqNoRefMutex;
    std::condition_variable seqNoRefCv;
    std::set<uint32_t> seqNoRefDoneBlocks;

    void markSeqNoRefBlockDone(uint32_t blockId)
    {
        std::lock_guard<std::mutex> lock(seqNoRefMutex);
        seqNoRefDoneBlocks.insert(blockId);
        seqNoRefCv.notify_all();
    }

    /* Ordered SEQ probe helpers (see chooseSeqMatchCoder). */
    void waitSeqProbeOrder(uint32_t blockId)
    {
        std::unique_lock<std::mutex> lock(seqProbeOrderMutex);
        seqProbeOrderCv.wait(lock, [this, blockId]() {
            for (uint32_t id = 0; id < blockId; ++id) {
                if (seqProbeResolvedBlocks.find(id) == seqProbeResolvedBlocks.end()) {
                    return false;
                }
            }
            return true;
        });
    }
    void markSeqProbeBlockDone(uint32_t blockId)
    {
        std::lock_guard<std::mutex> lock(seqProbeOrderMutex);
        seqProbeResolvedBlocks.insert(blockId);
        seqProbeOrderCv.notify_all();
    }

    /* Ordered TAG warm-up/plan helpers. */
    void markTagPlanSeeded()
    {
        std::lock_guard<std::mutex> lock(tagPlanMutex);
        tagPlanSeeded = true;
        tagPlanCv.notify_all();
    }
    void waitTagPlanSeeded()
    {
        std::unique_lock<std::mutex> lock(tagPlanMutex);
        tagPlanCv.wait(lock, [this]() { return tagPlanSeeded; });
    }
    void publishTagTextSkip(int32_t verdict)
    {
        std::lock_guard<std::mutex> lock(tagTextSkipMutex);
        if (!tagTextSkipSeeded) {
            tagTextSkip.store(verdict, std::memory_order_release);
            tagTextSkipSeeded = true;
        }
        tagTextSkipCv.notify_all();
    }
    /* Non-blocking query used by later blocks to skip building text they know
       the block-1 verdict will discard.  -1 means the verdict is not seeded yet. */
    bool tryGetTagTextSkip(int32_t& verdict) const
    {
        verdict = tagTextSkip.load(std::memory_order_acquire);
        return verdict >= 0;
    }
    void waitTagTextSkipSeeded()
    {
        std::unique_lock<std::mutex> lock(tagTextSkipMutex);
        tagTextSkipCv.wait(lock, [this]() { return tagTextSkipSeeded; });
    }
    void markTagLayoutWarmupDone(uint32_t blockId)
    {
        std::lock_guard<std::mutex> lock(tagLayoutMutex);
        tagLayoutWarmupDone.insert(blockId);
        tagLayoutCv.notify_all();
    }
    void waitTagLayoutWarmup()
    {
        std::unique_lock<std::mutex> lock(tagLayoutMutex);
        tagLayoutCv.wait(lock, [this]() {
            for (uint32_t id = 1; id <= 64; ++id) {
                if (tagLayoutWarmupDone.find(id) == tagLayoutWarmupDone.end()) {
                    return false;
                }
            }
            return true;
        });
    }

    /* Deterministic BAM binary/columns warm-up helpers. */
    void recordBamWarmupSample(uint64_t colLen, uint64_t binLen)
    {
        std::lock_guard<std::mutex> lock(bamWarmupMutex);
        bamWarmupColSum += colLen;
        bamWarmupBinSum += binLen;
        ++bamWarmupSamples;
    }
    void markBamWarmupDone(uint32_t blockId)
    {
        std::lock_guard<std::mutex> lock(bamWarmupMutex);
        bamWarmupDoneBlocks.insert(blockId);
        if (!bamWarmupResolved) {
            bool allDone = true;
            for (uint32_t id = 1; id <= 4; ++id) {
                if (bamWarmupDoneBlocks.find(id) == bamWarmupDoneBlocks.end()) {
                    allDone = false;
                    break;
                }
            }
            if (allDone) {
                bamWarmupResolved = true;
                int32_t mode = -1;
                if (bamWarmupSamples >= 4) {
                    mode = (bamWarmupBinSum < bamWarmupColSum) ? 1 : 0;
                }
                bamTrialMode.store(mode, std::memory_order_release);
            }
        }
        bamWarmupCv.notify_all();
    }
    void waitBamWarmupResolved()
    {
        std::unique_lock<std::mutex> lock(bamWarmupMutex);
        bamWarmupCv.wait(lock, [this]() { return bamWarmupResolved; });
    }

    /* Whether the short-read, reference-free SEQ fast path (unpacked order-1 rANS) is
       within 3% of coder_fc on this file: 1 = yes, 0 = no, -1 = not probed yet. */
    std::atomic<int32_t> seqFastEligible;

    /* File-level SEQ match coder chosen by the two-stage probe (a CoderType value), or -1
       until the first sample. The probe samples a few blocks, accumulates fc/arith_ctx/
       order-1 sizes and times, and re-decides when the evidence is clear. Earlier blocks
       keep the coder recorded in their own meta, so a mid-file switch stays decodable. */
    std::atomic<int32_t> seqChosenCoder;
    std::mutex seqProbeMutex;
    /* Serializes probe calls by block id so the sampled blocks do not depend on
       worker scheduling.  Kept under a separate mutex from seqProbeMutex so
       block-done notifications never wait for a probe trial to finish. */
    std::mutex seqProbeOrderMutex;
    std::condition_variable seqProbeOrderCv;
    std::set<uint32_t> seqProbeResolvedBlocks;
    int64_t seqProbeFcSize = 0;
    int64_t seqProbeCtxSize = 0;
    int64_t seqProbeAkSize = 0;
    uint64_t seqProbeFcUs = 0;
    uint64_t seqProbeCtxUs = 0;
    uint64_t seqProbeAkUs = 0;
    uint32_t seqProbeSamples = 0;
    uint32_t seqProbeFirstBlock = UINT32_MAX;
    uint32_t seqProbeNextBlock = UINT32_MAX;
    bool seqProbeDone = false;

    /* File-level cache for referenceLinesUpWithHeader(): the check only depends on the
       loaded reference and the file's @SQ table, so compute it once per file instead of
       rebuilding the contig maps for every block/actuator. -1 unknown, 0 no, 1 yes. */
    std::atomic<int32_t> refUsableForSeq{-1};
    std::mutex refUsableMutex;

    /* Input file size in bytes (0 when unknown, e.g. a pipe). Used by the SEQ coder
       decision as the speed-sensitivity guard for very large files. */
    uint64_t inputTotalBytes = 0;

    /* Whether this file is worth training and publishing a QUAL prior for; training is
       deferred until the pre-training blocks are consumed (see
       CompressEngine::finalizePretrain). */
    bool qualPriorRequested;

    /* Initializers follow the declaration order of the members. */
    PreprocessInfo() : fileType(TYPE_UNKNOW), state(PreprocessState::IDLE), sampleBytes(0), scannedBytes(0),
                       qualPriorTrainingBytes(0), seqMatchCoder(-1), seqSplitMode(-1), tagLayout(-1), bamTrialMode(-1), bamTrialBlocks(0), bamColSum(0), bamBinSum(0), tagTextSkip(-1), seqSelfRefMode(-1), seqMatchTrialDone(0), nposForm(-1), qnameUseAffix(-1), qnameSparseNumeric(0),
                       qnameAffixSize(0), qnameQnameSize(0), qnameDedupSize(0), qnameTrialBytes(0), qnameTrialLines(0),
                       qnameConfirmBlocks(0), qnameInitialBlockId(UINT32_MAX), qnameConfirmed(true),
                       seqFastEligible(-1), seqChosenCoder(-1),
                       inputTotalBytes(0), qualPriorRequested(false) {}

    void reset(BlockType type)
    {
        fileType = type;
        state.store(PreprocessState::IDLE, std::memory_order_relaxed);
        sampleBytes = 0;
        scannedBytes = 0;
        fields.clear();
        qualPriorSnapshot.clear();
        qualPriorTrainingBytes = 0;
        qualPriorRequested = false;
        posPriorSnapshot.clear();
        seqMatchCoder.store(-1, std::memory_order_relaxed);
        seqSplitMode.store(-1, std::memory_order_relaxed);
        tagLayout.store(-1, std::memory_order_relaxed);
        bamTrialMode.store(-1, std::memory_order_relaxed);
        bamTrialBlocks.store(0, std::memory_order_relaxed);
        bamColSum.store(0, std::memory_order_relaxed);
        bamBinSum.store(0, std::memory_order_relaxed);
        tagTextSkip.store(-1, std::memory_order_relaxed);
        seqSelfRefMode.store(-1, std::memory_order_relaxed);
        seqMatchTrialDone.store(0, std::memory_order_relaxed);
        {
            std::lock_guard<std::mutex> lock(tagPlanMutex);
            tagPlan.clear();
            tagPlanSeeded = false;
        }
        {
            std::lock_guard<std::mutex> lock(tagTextSkipMutex);
            tagTextSkipSeeded = false;
        }
        {
            std::lock_guard<std::mutex> lock(tagLayoutMutex);
            tagLayoutWarmupDone.clear();
        }
        tagLayoutSamples = 0;
        tagLayoutFirstBlock = 0;
        tagLayoutNextBlock = 0;
        tagCombSum = 0;
        tagPerTagSum = 0;
        {
            std::lock_guard<std::mutex> lock(bamWarmupMutex);
            bamWarmupDoneBlocks.clear();
            bamWarmupResolved = false;
            bamWarmupColSum = 0;
            bamWarmupBinSum = 0;
            bamWarmupSamples = 0;
            bamWarmupMissingBlocks = 0;
        }
        bamWarmupModePossible.store(0, std::memory_order_relaxed);
        {
            std::lock_guard<std::mutex> lock(seqProbeOrderMutex);
            seqProbeResolvedBlocks.clear();
        }
        nposForm.store(-1, std::memory_order_relaxed);
        qnameUseAffix.store(-1, std::memory_order_relaxed);
        qnameSparseNumeric.store(0, std::memory_order_relaxed);
        qualCoderOverride.store(-1, std::memory_order_relaxed);
        qualConfirmIncumbent = 0;
        qualConfirmChallenger = 0;
        qualConfirmBlocks = 0;
        qualConfirmDone = false;
        qnameAffixSize = 0;
        qnameQnameSize = 0;
        qnameDedupSize = 0;
        qnameTrialBytes = 0;
        qnameTrialLines = 0;
        qnameConfirmBlocks = 0;
        qnameInitialBlockId = UINT32_MAX;
        qnameConfirmed = true;
        {
            std::lock_guard<std::mutex> lock(seqNoRefMutex);
            seqNoRefDoneBlocks.clear();
            seqNoRefLayout.store(-1, std::memory_order_relaxed);
        }
        seqFastEligible.store(-1, std::memory_order_relaxed);
        seqChosenCoder.store(-1, std::memory_order_relaxed);
        refUsableForSeq.store(-1, std::memory_order_relaxed);
        seqProbeFcSize = seqProbeCtxSize = seqProbeAkSize = 0;
        seqProbeFcUs = seqProbeCtxUs = seqProbeAkUs = 0;
        seqProbeSamples = 0;
        seqProbeFirstBlock = UINT32_MAX;
        seqProbeNextBlock = UINT32_MAX;
        seqProbeDone = false;
    }

    bool isDone() const
    {
        return state.load(std::memory_order_acquire) == PreprocessState::DONE;
    }

    /* Atomically claim the right to run preprocessing. True if this caller won the claim,
       false if another thread is already running or has finished. */
    bool tryClaim()
    {
        PreprocessState expected = PreprocessState::IDLE;
        return state.compare_exchange_strong(
            expected, PreprocessState::RUNNING,
            std::memory_order_acq_rel, std::memory_order_acquire);
    }

    void markDone()
    {
        state.store(PreprocessState::DONE, std::memory_order_release);
    }

    const FieldCodecSelection* getField(uint32_t idx) const
    {
        return (idx < fields.size()) ? &fields[idx] : nullptr;
    }

    /* Coder to use for a field: the selected one if preprocessing is DONE, else fallback.
       Safe from any worker without blocking. */
    CoderType coderFor(uint32_t idx, CoderType fallback) const
    {
        if (!isDone()) {
            return fallback;
        }
        const FieldCodecSelection* sel = getField(idx);
        if (sel != nullptr && sel->status == FieldStatus::SELECTED) {
            return sel->selectedCoder;
        }
        return fallback;
    }

    bool wantQualPrior() const { return qualPriorRequested; }

    void setQualPriorRequested(bool v) { qualPriorRequested = v; }

    const std::vector<uint8_t>& qualPrior() const
    {
        return qualPriorSnapshot;
    }

    uint64_t qualPriorTrainedBytes() const
    {
        return qualPriorTrainingBytes;
    }

    void setQualPrior(std::vector<uint8_t>&& snapshot, uint64_t trainedBytes)
    {
        qualPriorSnapshot = std::move(snapshot);
        qualPriorTrainingBytes = qualPriorSnapshot.empty() ? 0 : trainedBytes;
    }

    const std::vector<uint8_t>& posPrior() const
    {
        return posPriorSnapshot;
    }

    void setPosPrior(std::vector<uint8_t>&& snapshot)
    {
        posPriorSnapshot = std::move(snapshot);
    }

    /* The two SEQ verdicts, published by the codec pre-selection (see
       CodecSelector::selectSeqReferenceCoder) and read by every block afterwards. A caller may
       also write them before analyze to force one candidate. */
    void setSeqMatchCoder(int32_t coder)
    {
        seqMatchCoder.store(coder, std::memory_order_release);
    }

    void setNposForm(int32_t form)
    {
        nposForm.store(form, std::memory_order_release);
    }

    /* Which QNAME layout the file's names suit; see the field. */
    void setQnameUseAffix(int32_t useAffix)
    {
        qnameUseAffix.store(useAffix, std::memory_order_release);
    }

    void setQnameSparseNumeric(bool enabled)
    {
        qnameSparseNumeric.store(enabled ? 1 : 0, std::memory_order_release);
    }

    bool qnameSparseNumericEnabled() const
    {
        return qnameSparseNumeric.load(std::memory_order_acquire) != 0;
    }

    /* QUAL coder chosen by the multi-block confirmation, or -1 for the initial verdict. */
    int32_t qualCoder() const
    {
        return qualCoderOverride.load(std::memory_order_acquire);
    }

    void setQualCoder(int32_t coder)
    {
        qualCoderOverride.store(coder, std::memory_order_release);
    }
};
