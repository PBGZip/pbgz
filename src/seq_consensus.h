/*
 * seq_consensus.h - shared multi-window self-consensus builder
 *
 * Both the BAM structured-column path and the SAM text path encode a block's SEQ
 * against a consensus built from the block's own reads when no file reference can
 * be used.  l5 blocks are small and often stack many reads on one tiny window; an
 * l8 block (10x the reads) merges several such windows, so a single window no
 * longer reaches the coverage floor.  This builder supports several disjoint
 * windows per block: the caller reports each mapped record's reference span, then
 * walks its aligned bases, and gets back up to N windows with their 2-bit squash.
 */
#pragma once

#include <cstdint>
#include <vector>

struct SeqConsensusWindow {
    int64_t windowStart = 0;
    int64_t windowBases = 0;
    std::vector<uint8_t> squash;   /* 2-bit codes, first base in the high bits */
};

struct SeqConsensusOptions {
    int64_t maxWindowBases = 32LL << 20;   /* one window may cover this much */
    int64_t denseWindowBases = 16LL << 10; /* dense-window size once the span exceeds it */
    uint32_t maxWindows = 64;              /* upper bound per block */
    int minCoverageShift = 3;
    /* Try the whole span first and fall back to dense windows only when it fails
       coverage; homogeneous blocks keep their larger context. */
    bool preferWholeSpan = true;              /* accept a window when covered >= bases / 2^shift */
    uint8_t level = 5;
};

class SeqConsensusBuilder {
public:
    explicit SeqConsensusBuilder(const SeqConsensusOptions& opt) : opt_(opt) {}

    /* Phase A: every mapped record that could be walked against a reference. */
    void addRun(int64_t refStart, uint32_t refConsumed);

    /* Pick the windows and optionally size their counters.  False when there is nothing to build. */
    bool selectWindows(bool allocateVoteCounters = true);

    /* Allocate the vote counters after the caller has checked that the selected
       windows can actually cover enough records. */
    void allocateCounters();

    /* True when the last selectWindows() call used the whole-span branch. */
    bool lastSelectionWholeSpan() const { return lastWholeSpan_; }

    /* Phase B: true when this record should contribute votes (bounds the counter pass). */
    bool beginRecordVote();

    /* One aligned base, at its absolute (chromosome-offset) reference position. */
    void addBase(int64_t globalRefPos, uint8_t base);

    /* A contiguous aligned run starting at globalRefPos. Keeps the hot voting loop
       inside this translation unit instead of making one call per base. */
    void addBases(int64_t globalRefPos, const uint8_t* bases, uint32_t len);

    /* Compute the squash and drop windows below the coverage floor. */
    bool finish();

    const std::vector<SeqConsensusWindow>& windows() const { return windows_; }

private:
    struct Run {
        int64_t start;
        uint32_t len;
    };
    struct Counter {
        std::vector<uint8_t> c[4];
    };
    int windowIndexOf(int64_t pos) const;

    SeqConsensusOptions opt_;
    std::vector<Run> runs_;
    std::vector<SeqConsensusWindow> windows_;
    std::vector<Counter> counters_;
    uint32_t voteStride_ = 1;
    uint32_t voteIndex_ = 0;
    bool lastWholeSpan_ = false;
};

/* Pick the window a record uses for its aligned bases.  Windows are sorted and disjoint,
   so at most one contains the record's first base; returns its index, or -1 for the raw
   path.  `relPos` is rebased on the chosen window. */
int seqConsensusWindowForRecord(const std::vector<SeqConsensusWindow>& windows,
                                uint16_t chrId, uint16_t flag, uint64_t startPos,
                                uint32_t refConsumed, int64_t& relPos);
