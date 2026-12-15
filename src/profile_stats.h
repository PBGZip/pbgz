/*
 * profile_stats.h - lightweight pipeline phase profiler
 *
 * Header-only timer for the "read -> parallel compress -> write" pipeline. Each category
 * is a pair of atomic counters, so instrumentation is thread safe and cheap (a couple of
 * clock reads per block, never per line). Enabled at build time with -DPBGZ_PROFILE; when
 * disabled the scope objects do not read the clock.
 * Copyright (C) 2025 PBGZip
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

#pragma once

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <vector>

namespace pbgzprof {

enum Cat {
    READ_TOTAL = 0,
    READ_BLOCK,
    READ_DECISION,
    READ_PRETRAIN,
    READ_PRETRAIN_TRAIN,
    READ_QUEUE_WAIT,
    READ_MD5,
    READ_INFLATE,
    READ_PARSE,
    READ_HEADER,      /* SAM/BAM header block: pre-parse into the chromosome table */
    READ_RENDER,      /* archive-mode raw BAM block -> SAM text + MD5 (conversion threads) */

    /* SEQ / QUAL internals: preparation vs coder construction vs encoding */
    SEQ_PREP = 20,
    SEQ_CTOR,
    SEQ_CODEC,
    QUAL_PREP = 24,
    QUAL_CTOR,
    QUAL_CODEC,

    CODER_TOTAL,
    CODER_BARRIER,
    CODER_WAIT_INPUT,
    CODER_WAIT_OUTPUT,
    CODER_CREATE,
    CODER_COMPRESS,
    CODER_PARSE,      /* worker-side BAM record stream -> BamColumns parsing */

    WRITE_TOTAL,
    WRITE_WAIT,
    WRITE_SORT,
    WRITE_BLOCK,

    /* FASTQ reference path inside SEQ_prep, which is the largest single item there */
    SEQ_MAP = 38,
    SEQ_STRIP,
    MAP_PREP,    /* squash setup + hash + index query, one per (alignment, offset) attempt */
    MAP_CAND,    /* scanning the index's candidate positions for one attempt */
    MAP_ATTEMPTS,/* how many attempts a read costs, as a count */
    MAP_SQUASH,  /* per read: complement + the four alignments' squash setup */
    MAP_PAYLOAD, /* per read: building the mapped payload once a position is chosen */
    MAP_WINDOW,  /* per read: the sliding-window loop, as one sample */

    /* archive-mode SEQ match-stream decomposition (temporary analysis categories) */
    SEQ_MATCH_CONSENSUS = 56, /* per-block consensus build (buildBlockConsensus) */
    SEQ_MATCH_BUILD,          /* per-read 2-bit payload build + exception scan */
    SEQ_MATCH_SPLIT,          /* splitSeqMatchStream RLE/whole decision */
    SEQ_MATCH_ENCODE,         /* writeSeqMatchStreams incl. the match coder encode */
    SEQ_NOREF_TRIAL = 60,     /* no-reference block: ascii-vs-codes coder trial */
    SEQ_NOREF_ENCODE,         /* no-reference block: the chosen stream encode */
    QNAME_ANALYZE,            /* QNAME column shape analysis (shared SAM/BAM) */
    REF_DEMAND,               /* demand-mode reference squash reads (seek+read) */
    READ_DISPATCH = 68,       /* reader: pretrain + checksum + enqueue (incl. queue back-pressure) */
    QNAME_BUILD = 93,         /* BAM QNAME: rebuild the SAM-shaped buffer + per-line tabs */
    QNAME_ENCODE = 94,        /* BAM QNAME: the layout encoder itself */
    TAG_PARSE = 95,           /* BAM OPTION: per-record aux parse + key maps */
    TAG_ENCODE = 96,          /* BAM OPTION: per-tag/combined layout builds + coder trials */

    FIELD_BASE = 64,
    FIELD_HDR = 90,
    FIELD_META = 91,
    FIELD_INDEX = 92,

    /* codec pre-selection: one slot per field trial, READ_TRIAL_BASE + fieldIdx */
    READ_TRIAL_BASE = 100,
    READ_TRIAL_QUAL_EXTRACT = 116,
    READ_TRIAL_QUAL_SELECT = 117,

    /* One slot per fcv2 preset's trial-compression (READ_TRIAL_QUAL_FCV2_BASE + i,
       i over FCV2_PRESETS). Only charged when the fcv2 ladder runs. */
    READ_TRIAL_QUAL_FCV2_BASE = 118,

    CAT_MAX = 128
};

inline const int kFieldNameCount = 12;

inline const char* const* trialNames()
{
    static const char* kNames[] = {
        "TRIAL_F0_QNAME", "TRIAL_F1_FLAG", "TRIAL_F2_RNAME", "TRIAL_F3_POS", "TRIAL_F4_MAPQ",
        "TRIAL_F5_CIGAR", "TRIAL_F6_RNEXT", "TRIAL_F7_PNEXT", "TRIAL_F8_TLEN", "TRIAL_F9_SEQ",
        "TRIAL_F10_QUAL", "TRIAL_F11_OPT"
    };
    return kNames;
}

inline const char* const* fieldNames()
{
    static const char* kNames[] = {
        "F0_QNAME", "F1_FLAG", "F2_RNAME", "F3_POS", "F4_MAPQ", "F5_CIGAR",
        "F6_RNEXT", "F7_PNEXT", "F8_TLEN", "F9_SEQ", "F10_QUAL", "F11_OPT"
    };
    return kNames;
}

struct Slot {
    std::atomic<uint64_t> us;
    std::atomic<uint64_t> cnt;
};

inline Slot* slots()
{
    static Slot s[CAT_MAX];
    return s;
}

inline constexpr bool enabled()
{
    /* Compiled in only with -DPBGZ_PROFILE; a production build carries no overhead. */
#ifdef PBGZ_PROFILE
    return true;
#else
    return false;
#endif
}

inline std::chrono::steady_clock::time_point nowOrZero()
{
    return enabled() ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point();
}

inline void add(int cat, uint64_t us)
{
    /* Compiled out entirely without -DPBGZ_PROFILE, like addSince()/Scope: call sites may
       pass a constant (e.g. MAP_ATTEMPTS) without paying for the counters. */
    if (!enabled()) {
        return;
    }
    if (cat < 0 || cat >= CAT_MAX) {
        return;
    }
    slots()[cat].us.fetch_add(us, std::memory_order_relaxed);
    slots()[cat].cnt.fetch_add(1, std::memory_order_relaxed);
}

/* Add the elapsed time since t0 to cat; used where a scope object would hide declarations.
   An unstarted timer (clock epoch) is treated as not measured. */
inline void addSince(int cat, const std::chrono::steady_clock::time_point& t0)
{
    if (!enabled() || t0 == std::chrono::steady_clock::time_point()) {
        return;
    }
    const auto d = std::chrono::steady_clock::now() - t0;
    add(cat, (uint64_t)std::chrono::duration_cast<std::chrono::microseconds>(d).count());
}


class Scope {
public:
    explicit Scope(int cat) : cat_(cat), on_(enabled())
    {
        if (on_) {
            t0_ = std::chrono::steady_clock::now();
        }
    }

    ~Scope()
    {
        if (on_) {
            const auto d = std::chrono::steady_clock::now() - t0_;
            add(cat_, (uint64_t)std::chrono::duration_cast<std::chrono::microseconds>(d).count());
        }
    }

private:
    int cat_;
    bool on_;
    std::chrono::steady_clock::time_point t0_;
};

inline const char* catName(int cat)
{
    switch (cat) {
        case READ_TOTAL:          return "READ_total";
        case READ_BLOCK:          return "READ_readBlock";
        case READ_DECISION:       return "READ_fileDecision(codec trial)";
        case READ_PRETRAIN:       return "READ_pretrainAccum";
        case READ_PRETRAIN_TRAIN: return "READ_pretrainTrain(incl above)";
        case READ_QUEUE_WAIT:     return "READ_waitFreeBlock";
        case READ_MD5:            return "READ_md5(reader side)";
        case READ_INFLATE:        return "READ_bgzf(inflate+io)";
        case READ_PARSE:          return "READ_parseRec2Cols";
        case READ_HEADER:         return "READ_header(chromosome table)";
        case READ_RENDER:         return "READ_render(BAM->SAM on conv thread)";
        case SEQ_PREP:            return "SEQ_prep(buf+collect)";
        case SEQ_CTOR:            return "SEQ_ctor";
        case SEQ_CODEC:           return "SEQ_encode+flush";
        case QUAL_PREP:           return "QUAL_prep";
        case QUAL_CTOR:           return "QUAL_ctor";
        case QUAL_CODEC:          return "QUAL_encode+flush";
        case SEQ_MATCH_CONSENSUS: return "SEQ_match_consensus";
        case SEQ_MATCH_BUILD:     return "SEQ_match_build";
        case SEQ_MATCH_SPLIT:     return "SEQ_match_split";
        case SEQ_MATCH_ENCODE:    return "SEQ_match_encode";
        case SEQ_NOREF_TRIAL:     return "SEQ_noref_trial(ascii vs codes)";
        case SEQ_NOREF_ENCODE:    return "SEQ_noref_encode";
        case QNAME_ANALYZE:       return "QNAME_analyze(shape)";
        case REF_DEMAND:          return "REF_demand_read(seek+read)";
        case READ_DISPATCH:       return "READ_dispatch(pretrain+md5+enqueue)";
        case QNAME_BUILD:         return "QNAME_build(buffer+tabs)";
        case QNAME_ENCODE:        return "QNAME_encode(layout)";
        case TAG_PARSE:           return "TAG_parse(per-record aux)";
        case TAG_ENCODE:          return "TAG_encode(layouts+trials)";
        case READ_TRIAL_QUAL_EXTRACT: return "TRIAL_qual_extract";
        case READ_TRIAL_QUAL_SELECT:  return "TRIAL_qual_select";
        /* Order must match FCV2_PRESETS in coder_fcv2.h. */
        case READ_TRIAL_QUAL_FCV2_BASE + 0: return "TRIAL_fcv2_ultra";
        case READ_TRIAL_QUAL_FCV2_BASE + 1: return "TRIAL_fcv2_ultra-80";
        case READ_TRIAL_QUAL_FCV2_BASE + 2: return "TRIAL_fcv2_fine";
        case CODER_TOTAL:         return "CODER_total";
        case CODER_BARRIER:       return "CODER_startBarrier";
        case CODER_WAIT_INPUT:    return "CODER_waitInput";
        case CODER_WAIT_OUTPUT:   return "CODER_waitOutput";
        case CODER_CREATE:        return "CODER_createActuator(preAnalysis)";
        case CODER_COMPRESS:      return "CODER_compress";
        case CODER_PARSE:         return "CODER_parseRec2Cols(worker)";
        case SEQ_MAP:             return "SEQ_map(reference search)";
        case SEQ_STRIP:           return "SEQ_stripN+collect";
        case MAP_PREP:            return "MAP_prep+hash+query";
        case MAP_CAND:            return "MAP_candidates";
        case MAP_ATTEMPTS:        return "MAP_attempts(count)";
        case MAP_SQUASH:          return "MAP_readPrep+4x squash";
        case MAP_PAYLOAD:         return "MAP_payload build";
        case MAP_WINDOW:          return "MAP_window loop(as a whole)";
        case WRITE_TOTAL:         return "WRITE_total";
        case WRITE_WAIT:          return "WRITE_waitOutput";
        case WRITE_SORT:          return "WRITE_sort";
        case WRITE_BLOCK:         return "WRITE_writeBlock";
        case FIELD_HDR:           return "F_samHeader";
        case FIELD_META:          return "F_meta(md5+json)";
        case FIELD_INDEX:         return "F_buildIndex";
        default:
            if (cat >= FIELD_BASE && cat < FIELD_BASE + kFieldNameCount) {
                return fieldNames()[cat - FIELD_BASE];
            }
            if (cat >= READ_TRIAL_BASE && cat < READ_TRIAL_BASE + kFieldNameCount) {
                return trialNames()[cat - READ_TRIAL_BASE];
            }
            return "unknown";
    }
}

/* Print every non-empty category, hottest first. wallSec is the pipeline wall time used
   as the 100% reference; stages run concurrently, so per-thread numbers exceed it. */
inline void dump(FILE* f, double wallSec)
{
    if (!enabled()) {
        return;
    }

    struct Row {
        const char* name;
        uint64_t us;
        uint64_t cnt;
    };

    std::vector<Row> rows;
    for (int i = 0; i < CAT_MAX; ++i) {
        const uint64_t us = slots()[i].us.load(std::memory_order_relaxed);
        if (us == 0 && slots()[i].cnt.load(std::memory_order_relaxed) == 0) {
            continue;
        }
        Row r;
        r.name = catName(i);
        r.us = us;
        r.cnt = slots()[i].cnt.load(std::memory_order_relaxed);
        rows.push_back(r);
    }

    std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.us > b.us; });

    fprintf(f, "\n===== PBGZ pipeline profile (PBGZ_PROFILE) =====\n");
    fprintf(f, "wall = %.3f s\n", wallSec);
    fprintf(f, "%-34s %12s %10s %8s %12s\n", "category", "total_ms", "count", "%wall", "avg_us");
    fprintf(f, "--------------------------------------------------------------------------------\n");
    for (size_t i = 0; i < rows.size(); ++i) {
        const double ms = (double)rows[i].us / 1000.0;
        const double pct = (wallSec > 0.0) ? (ms / 10.0) / wallSec : 0.0;
        const double avg = (rows[i].cnt > 0) ? (double)rows[i].us / (double)rows[i].cnt : 0.0;
        fprintf(f, "%-34s %12.1f %10llu %7.1f%% %12.1f\n", rows[i].name, ms,
                (unsigned long long)rows[i].cnt, pct, avg);
    }
    fprintf(f, "===========================================\n\n");
    fflush(f);
}

inline void reset()
{
    for (int i = 0; i < CAT_MAX; ++i) {
        slots()[i].us.store(0, std::memory_order_relaxed);
        slots()[i].cnt.store(0, std::memory_order_relaxed);
    }
}

}  // namespace pbgzprof

#define PBGZ_PROF_SCOPE(cat) pbgzprof::Scope profScope##__LINE__(cat)
