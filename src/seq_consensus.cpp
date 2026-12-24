#include "seq_consensus.h"

#include <algorithm>
#include <cstdlib>

#include "sam_seq_payload.h"

namespace {

/* A/C/T/G -> 0..3, matching the squash layout seqSquashStretch reads. */
inline int consensusCode(uint8_t ch)
{
    switch (ch) {
        case 'A': return 0;
        case 'C': return 1;
        case 'T': return 2;
        case 'G': return 3;
        default: return -1;
    }
}

}  // namespace

void SeqConsensusBuilder::addRun(int64_t refStart, uint32_t refConsumed)
{
    if (refConsumed == 0) {
        return;
    }
    runs_.push_back({refStart, refConsumed});
}

bool SeqConsensusBuilder::selectWindows(bool allocateVoteCounters)
{
    windows_.clear();
    counters_.clear();
    lastWholeSpan_ = false;
    if (runs_.empty()) {
        return false;
    }

    int64_t winStart = runs_[0].start;
    int64_t winEnd = runs_[0].start + (int64_t)runs_[0].len;
    int64_t alignedBases = runs_[0].len;
    for (size_t i = 1; i < runs_.size(); ++i) {
        const Run& r = runs_[i];
        alignedBases += r.len;
        if (r.start < winStart) {
            winStart = r.start;
        }
        if (r.start + (int64_t)r.len > winEnd) {
            winEnd = r.start + (int64_t)r.len;
        }
    }
    const int64_t span = winEnd - winStart;
    if (span <= 0) {
        return false;
    }

    /* A whole-span window is only useful while the span is small enough to stay dense
       (the l5 consensus hits top out around 124 KB).  Anything wider -- including the
       l8 blocks whose span is under maxWindowBases but already ~10x the l5 span -- uses
       the dense-window search instead of one mostly-empty window. */
    if (opt_.preferWholeSpan && span <= opt_.maxWindowBases) {
        lastWholeSpan_ = true;
        /* The whole-span window can pass finish() only when its covered positions
           reach ceil(span/8); coverage cannot exceed the aligned bases added. */
        if (alignedBases < (span + 7) / 8) {
            return false;
        }
        SeqConsensusWindow w;
        w.windowStart = winStart;
        w.windowBases = span;
        windows_.push_back(std::move(w));
    } else {
        /* Wide block: the reads span far more than one window.  Find a few disjoint
           dense windows instead of covering the (mostly empty) whole span. */
        const int64_t W = std::min<int64_t>(opt_.denseWindowBases, span);
        const int64_t BIN = 1024;
        const size_t nbins = (size_t)((span + BIN - 1) / BIN);
        std::vector<uint64_t> hist(nbins, 0);
        for (const Run& r : runs_) {
            const int64_t b = (r.start - winStart) / BIN;
            if (b >= 0 && (size_t)b < nbins) {
                hist[(size_t)b] += r.len;
            }
        }
        std::vector<uint64_t> histPref(nbins + 1, 0);
        for (size_t i = 0; i < nbins; ++i) {
            histPref[i + 1] = histPref[i] + hist[i];
        }
        const size_t winBins = (size_t)((W + BIN - 1) / BIN);
        std::vector<char> used(nbins, 0);
        std::vector<uint32_t> usedPref(nbins + 1, 0);
        for (uint32_t k = 0; k < opt_.maxWindows && winBins <= nbins; ++k) {
            uint64_t best = 0;
            size_t bestIdx = 0;
            bool found = false;
            usedPref[0] = 0;
            for (size_t i = 0; i < nbins; ++i) {
                usedPref[i + 1] = usedPref[i] + (used[i] ? 1u : 0u);
            }
            for (size_t i = 0; i + winBins <= nbins; ++i) {
                if (usedPref[i + winBins] != usedPref[i]) {
                    continue;
                }
                const uint64_t sum = histPref[i + winBins] - histPref[i];
                if (!found || sum > best) {
                    best = sum;
                    bestIdx = i;
                    found = true;
                }
            }
            if (!found || best == 0 || best * 16 < (uint64_t)W) {
                break;   /* nothing dense enough left; an empty window is not worth a stream */
            }
            SeqConsensusWindow w;
            w.windowStart = winStart + (int64_t)bestIdx * BIN;
            w.windowBases = std::min<int64_t>(W, winEnd - w.windowStart);
            if (w.windowBases <= 0) {
                break;
            }
            windows_.push_back(std::move(w));
            for (size_t j = bestIdx; j < bestIdx + winBins && j < nbins; ++j) {
                used[j] = 1;
            }
        }
    }
    if (windows_.empty()) {
        return false;
    }
    std::sort(windows_.begin(), windows_.end(),
              [](const SeqConsensusWindow& a, const SeqConsensusWindow& b) {
                  return a.windowStart < b.windowStart;
              });

    int64_t totalWindow = 0;
    for (size_t i = 0; i < windows_.size(); ++i) {
        totalWindow += windows_[i].windowBases;
    }

    /* Only bound the vote pass, not the window sizes: a base needs far fewer than one
       vote per read once the windows are dense. */
    voteStride_ = 1;
    if (opt_.level >= 8 && totalWindow > 0) {
        const int64_t budget = 8 * totalWindow;
        if (alignedBases > budget) {
            voteStride_ = (uint32_t)std::max<int64_t>(1, alignedBases / budget);
        }
    }
    voteIndex_ = 0;
    if (allocateVoteCounters) {
        allocateCounters();
    }
    return true;
}

void SeqConsensusBuilder::allocateCounters()
{
    counters_.resize(windows_.size());
    for (size_t i = 0; i < windows_.size(); ++i) {
        for (int k = 0; k < 4; ++k) {
            counters_[i].c[k].assign((size_t)windows_[i].windowBases, 0);
        }
    }
}

bool SeqConsensusBuilder::beginRecordVote()
{
    return (voteIndex_++ % voteStride_) == 0;
}

int SeqConsensusBuilder::windowIndexOf(int64_t pos) const
{
    if (windows_.empty()) {
        return -1;
    }
    size_t lo = 0;
    size_t hi = windows_.size();
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (windows_[mid].windowStart <= pos) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if (lo == 0) {
        return -1;
    }
    const size_t i = lo - 1;
    if (pos >= windows_[i].windowStart &&
        pos < windows_[i].windowStart + windows_[i].windowBases) {
        return (int)i;
    }
    return -1;
}

void SeqConsensusBuilder::addBase(int64_t globalRefPos, uint8_t base)
{
    const int code = consensusCode(base);
    if (code < 0) {
        return;
    }
    const int wi = windowIndexOf(globalRefPos);
    if (wi < 0) {
        return;
    }
    const int64_t rel = globalRefPos - windows_[(size_t)wi].windowStart;
    uint8_t& c = counters_[(size_t)wi].c[code][(size_t)rel];
    if (c < 255) {
        ++c;
    }
}

void SeqConsensusBuilder::addBases(int64_t globalRefPos, const uint8_t* bases, uint32_t len)
{
    if (windows_.empty() || bases == nullptr || len == 0) {
        return;
    }
    /* The common whole-span case (long-read self reference) has a single window:
       avoid the per-base binary search and function call. */
    if (windows_.size() == 1) {
        const SeqConsensusWindow& w = windows_[0];
        const int64_t rel0 = globalRefPos - w.windowStart;
        if (rel0 >= 0 && rel0 + (int64_t)len <= w.windowBases) {
            uint8_t* c0 = counters_[0].c[0].data();
            uint8_t* c1 = counters_[0].c[1].data();
            uint8_t* c2 = counters_[0].c[2].data();
            uint8_t* c3 = counters_[0].c[3].data();
            for (uint32_t i = 0; i < len; ++i) {
                uint8_t* dst;
                switch (bases[i]) {
                    case 'A': dst = c0; break;
                    case 'C': dst = c1; break;
                    case 'T': dst = c2; break;
                    case 'G': dst = c3; break;
                    default: continue;
                }
                uint8_t& c = dst[(size_t)rel0 + i];
                if (c < 255) {
                    ++c;
                }
            }
            return;
        }
    }
    for (uint32_t i = 0; i < len; ++i) {
        addBase(globalRefPos + (int64_t)i, bases[i]);
    }
}

bool SeqConsensusBuilder::finish()
{
    std::vector<SeqConsensusWindow> kept;
    kept.reserve(windows_.size());
    for (size_t i = 0; i < windows_.size(); ++i) {
        SeqConsensusWindow& w = windows_[i];
        const uint64_t squashLen = (uint64_t)(w.windowBases >> 2) + !!(w.windowBases & 0x3) + 1;
        w.squash.assign((size_t)squashLen, 0);
        int64_t covered = 0;
        for (int64_t p = 0; p < w.windowBases; ++p) {
            int best = 4;
            uint8_t bestCount = 0;
            for (int k = 0; k < 4; ++k) {
                const uint8_t c = counters_[i].c[k][(size_t)p];
                if (c > bestCount) {
                    bestCount = c;
                    best = k;
                }
            }
            if (best >= 4) {
                continue;
            }
            ++covered;
            w.squash[(size_t)(p >> 2)] |= (uint8_t)(best << (6 - 2 * (p & 0x3)));
        }
        if ((covered << opt_.minCoverageShift) >= w.windowBases) {
            kept.push_back(std::move(w));
        }
    }
    windows_.swap(kept);
    counters_.clear();
    return !windows_.empty();
}

int seqConsensusWindowForRecord(const std::vector<SeqConsensusWindow>& windows,
                                uint16_t chrId, uint16_t flag, uint64_t startPos,
                                uint32_t refConsumed, int64_t& relPos)
{
    for (size_t i = 0; i < windows.size(); ++i) {
        if (seqRecordUsesSquashWindow(chrId, flag, startPos, refConsumed,
                                      windows[i].windowStart, windows[i].windowBases, relPos)) {
            return (int)i;
        }
    }
    relPos = 0;
    return -1;
}
