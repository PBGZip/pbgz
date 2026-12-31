/*
 * codec_selector.cpp - Codec pre-selection for the file preprocessing module
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include "codec_selector.h"

#include <chrono>

#include <climits>
#include <string>
#include <vector>

#include "io_block.h"
#include "block_wrapper.h"
#include "bam_columns.h"
#include "bam_field_format.h"
#include "log/logger.h"
#include "safe_line_reader.h"
#include "reference.h"
#include "sam_info.h"
#include "sam_qname_column.h"
#include "sam_seq_payload.h"
#include "seq_stream_util.h"
#include "seq_coder_probe.h"   /* SeqRleSplit, used by the SEQ trials below */
#include "coder/coder_bwt_cm.h"
#include "coder/coder_fc.h"
#include "coder/coder_fcv2.h"
#include "coder/coder_arith.h"
#include "coder/coder_io.h"
#include "coder_factory.h"
#include "field_coder_config.h"

#include <atomic>
#include <functional>
#include <thread>
#include "profile_stats.h"

namespace {

/* Raw line bytes scanned from the start of the first block. */
const uint32_t SAMPLE_TARGET = 4u << 20;   /* 4 MB */

/* Each candidate is measured on PROBE_START of the SAMPLE_TARGET sample (see trialProbeStart). */
static uint32_t trialSampleTarget()
{
    return SAMPLE_TARGET;
}

/* Minimum per-field sample before a codec comparison is trusted; smaller fields are SKIPPED. */
const uint32_t MIN_SELECT_SAMPLE = 64u << 10;   /* 64 KB */

/* SEQ bases taken for the reference trial.  This trial runs on the reader thread before
   any block is dispatched, so on a 10-100 MB file its cost is pure serial latency; 1 MB
   is plenty to rank coder_fc / arith_ctx / order-1 (the per-block probe refines it). */
/* 4 MB: the single-vs-split layout verdict flips on a smaller sample (with 1 MB
   SRR21887622 chose "split" and lost 6% of its SEQ column; at 4 MB it chooses
   "single", matching the per-block result). */
/* 2 MB of SEQ.  Swept 4/3/2/1.5 MB on short-read, long-read, N-rich and mixed-format
   files: the coder and single-vs-split verdicts are unchanged (sizes within 0.03%, and
   SRR25748396 l8 is 72 KB smaller) while the serial trial time halves (S22 sample:
   750 -> 362 ms).  Do not go lower: at 1 MB SRR21887622 flips to "split" and loses 6%. */
const uint32_t kSeqRefSampleBytes = 2u << 20;   /* 2 MB of SEQ */

/* Cap on the QUAL sample for the codec trial: bounds the ladder's trial cost while
   still letting the l8 fcv2 preset compete. Separate from QUAL_PRIOR_TRAIN_MAX. */
const uint32_t QUAL_TRIAL_MAX = 32u << 20;   /* 32 MB of QUAL */

/* Lines of the QNAME column encoded with each candidate in the layout trial. */
/* 20k lines: the dedup layout only pays off with enough repeats, so a shorter sample
   can flip the affix/dedup verdict (it cost 0.2% on ERR10386793). The trial itself is
   ~0.2 s, cheap next to that. */
const uint32_t QNAME_TRIAL_LINES = 20000;
/* Second-stage confirmation: a few lines from each of the next blocks, until the
   cumulative trial reaches the same line target (or block cap). */
const uint32_t QNAME_CONFIRM_LINES = 4000;
const uint32_t QNAME_CONFIRM_BLOCKS = 4;
/* Only switch when the alternative is at least this much smaller (percent). */
const uint32_t QNAME_SWITCH_MARGIN = 2;

/* coder_bwt_cm internal block sizes per level, mirroring coder_bwt_cm. */
const uint32_t BWT_LEVEL_SIZE[10] = {
    0, 1u << 20, 1u << 22, 1u << 23, 0x00FFFFFFu,
    1u << 25, 1u << 26, 1u << 27, 1u << 28, 0x7FFFFFFFu
};

/* Smallest coder_bwt_cm level whose block size fits the whole sample in one block. */
int bwtLevelForSample(uint32_t sampleLen)
{
    for (int lv = 1; lv <= 9; ++lv) {
        if (BWT_LEVEL_SIZE[lv] >= sampleLen) {
            return lv;
        }
    }
    return 9;
}

/* Minimum POS delta-varint bytes before trusting the bwt_cm vs coder_arith comparison. */
const uint32_t MIN_POS_DELTA_SAMPLE = 8u << 10;   /* 8 KB of varint bytes */

/* Upper bound on POS delta trial lines: the trial must run near block granularity, but
   its cost must stay bounded. */
const uint32_t POS_TRIAL_MAX_LINES = 32u << 10;   /* 32768 lines */

/* Minimum estimated whole-file POS varint bytes before writing the ~512-byte prior. */
const uint64_t POS_PRIOR_MIN_ESTIMATED = 100ull << 10;   /* 100 KB varint */

/* Pack the varint histogram into the 512-byte prior layout (256 LE uint16 weights,
   total ~2^14). */
std::vector<uint8_t> packPosPriorBlob(const std::vector<uint64_t>& counts)
{
    std::vector<uint8_t> blob(coder_arith::kPriorBytes, 0);
    uint64_t total = 0;
    for (int i = 0; i < 256; ++i)
        total += counts[i];
    if (total == 0)
        return {}; /* no data: no prior */
    for (int i = 0; i < 256; ++i) {
        uint64_t w = (counts[i] * (1u << 14)) / total;
        if (w == 0 && counts[i] != 0)
            w = 1;
        if (w > 0xFFFFu)
            w = 0xFFFFu;
        blob[2 * i] = (uint8_t)(w & 0xff);
        blob[2 * i + 1] = (uint8_t)(w >> 8);
    }
    return blob;
}

/* Trial-compress a stream with one coder type and report the compressed size. The
   output buffer is generously sized (2x input + margin). */
template <typename CoderT>
bool trialEncode(const uint8_t* data, uint32_t len, int bwtLevel, uint32_t& outLen, uint32_t& usec)
{
    const auto t0 = std::chrono::steady_clock::now();
    uint32_t cap = (len << 1) + 65536;
    std::vector<uint8_t> outBuf(cap, 0);
    coder_io io(outBuf.data(), (int32_t)cap);
    if (bwtLevel > 0) {
        io.set_level(bwtLevel);   /* only coder_bwt_cm consumes this */
    }
    {
        CoderT coder(&io);
        coder.encode_line(data, len);
        coder.encode_flush();
    }
    outLen = (uint32_t)io.data_len;
    usec = (uint32_t)std::chrono::duration_cast<std::chrono::microseconds>(
               std::chrono::steady_clock::now() - t0).count();
    /* A coder that overran its trial buffer is not a usable candidate. */
    return (outLen > 0 && outLen < cap && io.err == coder_io::IO_OK);
}

/* Trial-compress a stream with a coder chosen at runtime through the registry. Output
   buffer sized 2x input + margin. */
bool trialStream(CoderType type, const uint8_t* data, uint32_t len, int level,
                 uint32_t& outLen, uint32_t& usec)
{
    /* coder_fc only accepts (FC_MIN_LEN, FC_MAX_LEN); a trial must not reach its check_exit. */
    if (type == CoderType::FC && (len <= FC_MIN_LEN || len >= (uint32_t)FC_MAX_LEN)) {
        return false;
    }
    const auto t0 = std::chrono::steady_clock::now();
    uint32_t cap = (len << 1) + 65536;
    std::vector<uint8_t> outBuf(cap, 0);
    coder_io io(outBuf.data(), (int32_t)cap);
    if (level > 0) {
        io.set_level(level);
    }
    {
        std::shared_ptr<coder> c = CoderFactory::makeEncoder(type, &io);
        if (c == nullptr) {
            return false;
        }
        c->encode_line(data, len);
        c->encode_flush();
    }
    outLen = (uint32_t)io.data_len;
    usec = (uint32_t)std::chrono::duration_cast<std::chrono::microseconds>(
               std::chrono::steady_clock::now() - t0).count();
    /* A coder that overran its trial buffer is not a usable candidate. */
    return (outLen > 0 && outLen < cap && io.err == coder_io::IO_OK);
}

/* Line-by-line trial for line-based coders (descriptor lineMode); preserving line
   boundaries is required to measure them faithfully. */
bool trialLines(CoderType type, const std::vector<LineSample>& lines,
                uint32_t& outLen, uint32_t& usec)
{
    if (lines.empty()) {
        return false;
    }

    /* Every sampled line, not just the probe's: a line-based coder is measured on the
       sampled lines it is handed either way. */
    const auto t0 = std::chrono::steady_clock::now();
    uint64_t total = 0;
    for (size_t i = 0; i < lines.size(); ++i) {
        total += lines[i].len;
    }
    uint32_t cap = (uint32_t)((total << 1) + 65536);
    std::vector<uint8_t> outBuf(cap, 0);
    coder_io io(outBuf.data(), (int32_t)cap);
    {
        std::shared_ptr<coder> c = CoderFactory::makeEncoder(type, &io);
        if (c == nullptr) {
            return false;
        }
        for (size_t i = 0; i < lines.size(); ++i) {
            c->encode_line(lines[i].data, lines[i].len);
        }
        c->encode_flush();
    }
    outLen = (uint32_t)io.data_len;
    usec = (uint32_t)std::chrono::duration_cast<std::chrono::microseconds>(
               std::chrono::steady_clock::now() - t0).count();
    /* A coder that overran its trial buffer is not a usable candidate. */
    return (outLen > 0 && outLen < cap && io.err == coder_io::IO_OK);
}

bool candidatesNeedLineSample(const std::vector<CoderType>& candidates)
{
    for (size_t i = 0; i < candidates.size(); ++i) {
        const CoderDescriptor* d = CoderFactory::descriptor(candidates[i]);
        if (d != nullptr && d->trialLineBased) {
            return true;
        }
    }
    return false;
}

/* Whether a field's candidates include a line-based coder that needs per-line views. */
bool fieldNeedsLineSample(uint32_t fieldIdx, uint8_t mode)
{
    return candidatesNeedLineSample(samFieldCandidates(fieldIdx, mode));
}

/* BAM twin of fieldNeedsLineSample, read from kBamFieldCoderConfig. */
bool bamFieldNeedsLineSample(uint32_t fieldIdx, uint8_t mode)
{
    return candidatesNeedLineSample(bamFieldCandidates(fieldIdx, mode));
}

} // namespace

int CodecSelector::pickBwtLevel(uint32_t sampleLen)
{
    return bwtLevelForSample(sampleLen);
}

/* Sample bytes each candidate is measured on. A small probe is biased: coder_fc's
   long-range redundancy is invisible while bwt_cm's block is sized to the probe. */
const uint32_t PROBE_START = 256u << 10;

/* Probe size, overridable from the environment for measurement (PBGZ_TRIAL_PROBE). */
static uint32_t trialProbeStart()
{
    return PROBE_START;
}

/* Fixed verdict for a field whose fast path has exactly one coder: no trial is run, so no
   default-profile coder is exercised during preprocessing. */
static FieldCodecSelection fixedSelection(CoderType type, uint32_t sampleLen)
{
    FieldCodecSelection sel;
    sel.status = FieldStatus::SELECTED;
    sel.selectedCoder = type;
    sel.sampleLen = sampleLen;
    sel.decidedLen = sampleLen;
    sel.bestCompLen = 0;
    sel.rounds = 1;
    return sel;
}

/* Winner among the trialled candidates: smallest compressed output only.
   Timing is recorded for reporting but never influences the choice, so worker
   scheduling or machine load cannot change the archive bytes.  Ties keep the
   first trial in the fixed priority order.  Kept as a level-taking API for
   compatibility with callers and tests; every level uses the same rule. */
static CoderType pickTrialWinner(const FieldCodecSelection& sel,
                                 [[maybe_unused]] uint8_t compressLevel, uint32_t& outLen)
{
    CoderType best = CoderType::FC;
    uint32_t bestLen = UINT32_MAX;
    for (uint32_t i = 0; i < sel.trialCount; ++i) {
        if (sel.trialLen[i] == 0) {
            continue;
        }
        if (sel.trialLen[i] < bestLen) {
            bestLen = sel.trialLen[i];
            best = sel.trialCoder[i];
        }
    }
    outLen = (bestLen == UINT32_MAX) ? 0 : bestLen;
    return best;
}

CoderType CodecSelector::chooseTrialWinner(const FieldCodecSelection& sel, uint8_t compressLevel,
                                           uint32_t& outLen)
{
    return pickTrialWinner(sel, compressLevel, outLen);
}

/* Sort candidates into registry trialPriority order so the verdict is order-independent
   (plain insertion sort; lists are tiny). */
static void orderCandidates(std::vector<CoderType>& candidates)
{
    for (size_t i = 1; i < candidates.size(); ++i) {
        for (size_t j = i; j > 0; --j) {
            const CoderDescriptor* a = CoderFactory::descriptor(candidates[j - 1]);
            const CoderDescriptor* b = CoderFactory::descriptor(candidates[j]);
            const uint8_t pa = (a != nullptr) ? a->trialPriority : 0xFF;
            const uint8_t pb = (b != nullptr) ? b->trialPriority : 0xFF;
            if (pa <= pb) {
                break;
            }
            CoderType tmp = candidates[j - 1];
            candidates[j - 1] = candidates[j];
            candidates[j] = tmp;
        }
    }
}

FieldCodecSelection CodecSelector::selectCoder(const uint8_t* data, uint32_t len,
                                               const std::vector<LineSample>* lines,
                                               const std::vector<CoderType>& candidates,
                                               uint8_t compressLevel)
{
    FieldCodecSelection sel;
    sel.sampleLen = len;
    if (data == nullptr || len < MIN_SELECT_SAMPLE) {
        sel.status = FieldStatus::SKIPPED;
        return sel;
    }

    /* Trial each candidate on [0, probe) with a fresh instance; the candidate set comes
       from field_coder_config.h and CoderFactory. */
    std::vector<CoderType> ordered = candidates;
    orderCandidates(ordered);

    const uint32_t probeTarget = trialProbeStart();
    const uint32_t probe = (probeTarget < len) ? probeTarget : len;
    sel.rounds = 1;
    sel.decidedLen = probe;

    /* Coders that can actually be trialled, in priority order: creatable, a trial
       candidate, and line-based coders only when sample lines are present. */
    std::vector<CoderType> eligible;
    eligible.reserve(ordered.size());
    for (size_t i = 0; i < ordered.size(); ++i) {
        const CoderType type = ordered[i];
        const CoderDescriptor* d = CoderFactory::descriptor(type);
        if (d == nullptr || !d->trialCandidate || !CoderFactory::canMake(type)) {
            continue;
        }
        if (d->trialLineBased && (lines == nullptr || lines->empty())) {
            continue;
        }
        eligible.push_back(type);
    }

    /* One eligible coder means nothing to compare, so skip the trial and take it
       directly (bestCompLen 0, trialCount 0). */
    if (eligible.size() == 1) {
        sel.status = FieldStatus::SELECTED;
        sel.selectedCoder = eligible[0];
        return sel;
    }

    uint32_t bestLen = UINT32_MAX;
    bool haveBest = false;

    for (size_t i = 0; i < eligible.size(); ++i) {
        const CoderType type = eligible[i];
        const CoderDescriptor* d = CoderFactory::descriptor(type);
        bool ok = false;
        uint32_t outLen = 0;
        uint32_t outUs = 0;
        if (d->trialLineBased) {
            ok = trialLines(type, *lines, outLen, outUs);
        } else {
            /* trialUsesLevel: block level chosen to hold this sample (coder_bwt_cm). */
            const int level = d->trialUsesLevel ? pickBwtLevel(probe) : 0;
            ok = trialStream(type, data, probe, level, outLen, outUs);
        }

        sel.addTrial(type, ok ? outLen : 0u, outUs);
        if (ok && (!haveBest || outLen < bestLen)) {
            bestLen = outLen;
            haveBest = true;
        }
    }

    if (!haveBest) {
        sel.status = FieldStatus::FAILED;
        return sel;
    }

    /* Pick the winner from recorded sizes and times under the level policy. */
    uint32_t chosenLen = 0;
    sel.status = FieldStatus::SELECTED;
    sel.selectedCoder = pickTrialWinner(sel, compressLevel, chosenLen);
    sel.bestCompLen = chosenLen;
    return sel;
}

FieldCodecSelection CodecSelector::selectCoder(const uint8_t* data, uint32_t len, bool trialAffix,
                                               const std::vector<LineSample>* lines, bool allowBwtCm,
                                               uint8_t compressLevel)
{
    /* Historical candidate set: coder_fc; plus affix_match when trialAffix; plus bwt_cm when
       allowBwtCm. */
    std::vector<CoderType> candidates;
    candidates.push_back(CoderType::FC);
    if (trialAffix) {
        candidates.push_back(CoderType::AFFIX_MATCH);
    }
    if (allowBwtCm) {
        candidates.push_back(CoderType::BWT_CM);
    }
    return selectCoder(data, len, lines, candidates, compressLevel);
}

/* Trial bwt_cm and coder_arith on a rebuilt POS delta-varint stream. */
static FieldCodecSelection finishPosDeltaSelection(const std::vector<uint8_t>& varint,
                                                   uint8_t compressLevel)
{
    FieldCodecSelection sel;
    sel.sampleLen = (uint32_t)varint.size();
    if (varint.size() < MIN_POS_DELTA_SAMPLE) {
        sel.status = FieldStatus::SKIPPED;
        return sel;
    }
    sel.decidedLen = (uint32_t)varint.size();
    sel.rounds = 1;

    uint32_t bwtLen = 0, bwtUs = 0, arithLen = 0, arithUs = 0, outLen = 0, outUs = 0;
    bool okBwt = trialEncode<coder_bwt_cm>(varint.data(), (uint32_t)varint.size(),
                                           bwtLevelForSample((uint32_t)varint.size()),
                                           outLen, outUs);
    if (okBwt) {
        bwtLen = outLen;
        bwtUs = outUs;
    }
    bool okArith = trialEncode<coder_arith>(varint.data(), (uint32_t)varint.size(), 0, outLen, outUs);
    if (okArith) {
        arithLen = outLen;
        arithUs = outUs;
    }

    if (!okBwt && !okArith) {
        sel.status = FieldStatus::FAILED;
        return sel;
    }

    sel.status = FieldStatus::SELECTED;
    sel.addTrial(CoderType::BWT_CM, bwtLen, bwtUs);
    sel.addTrial(CoderType::ARITH, arithLen, arithUs);
    uint32_t chosenLen = 0;
    sel.selectedCoder = pickTrialWinner(sel, compressLevel, chosenLen);
    sel.bestCompLen = chosenLen;
    return sel;
}

/* Append one unsigned LEB128 varint to the POS stream and its byte histogram. */
static void appendPosVarint(std::vector<uint8_t>& varint, std::vector<uint64_t>* varintCounts,
                            int64_t delta)
{
    uint64_t u = (uint64_t)delta;
    do {
        uint8_t b = (uint8_t)(u & 0x7f);
        u >>= 7;
        if (u) b |= 0x80;
        varint.push_back(b);
        if (varintCounts != nullptr)
            (*varintCounts)[b]++;
    } while (u);
}

/* Rebuild the LEB128 delta-varint stream that compressPosFieldDelta feeds the POS coder
   (baseline reset on RNAME change), then trial bwt_cm and coder_arith on it. */
FieldCodecSelection CodecSelector::selectPosDeltaCoder(const std::vector<LineSample>& posLines,
                                                       const std::vector<LineSample>& chrLines,
                                                       std::vector<uint64_t>* varintCounts,
                                                       uint8_t compressLevel)
{
    if (varintCounts != nullptr) {
        varintCounts->assign(256, 0);
    }

    /* Rebuild the varint delta stream. */
    std::vector<uint8_t> varint;
    int64_t prevPos = 0;
    std::string prevChr;
    for (size_t i = 0; i < posLines.size(); ++i) {
        std::string chr((const char*)chrLines[i].data, chrLines[i].len - 1); /* drop trailing tab */
        if (i > 0 && !prevChr.empty() && chr != prevChr) {
            prevPos = 0;
        }
        prevChr = chr;

        int64_t pos = 0;
        bool valid = false;
        const uint8_t* p = posLines[i].data;
        uint32_t n = posLines[i].len - 1; /* drop trailing tab */
        if (n > 0) {
            int64_t v = 0;
            uint32_t k = 0;
            while (k < n && p[k] >= '0' && p[k] <= '9') {
                v = v * 10 + (p[k] - '0');
                ++k;
            }
            if (k == n) {
                pos = v;
                valid = true;
            }
        }

        int64_t delta = 0;
        if (valid) {
            delta = pos - prevPos;
            prevPos = pos;
        }
        appendPosVarint(varint, varintCounts, delta);
    }

    return finishPosDeltaSelection(varint, compressLevel);
}

namespace {
/* BAM structured block: the SAM text reader cannot see these records, so walk the
   parsed columns.  QUAL holds the ASCII text (and '*' for a missing quality), SEQ the
   per-base characters, exactly like the rendered SAM lines the text path samples. */
void collectBamQualSamplesInto(RoughIOBlock* block,
                               std::vector<QualSampleRecord>& records,
                               std::vector<uint32_t>& freqByByte,
                               uint32_t sampleBudget,
                               uint64_t qualBudget,
                               uint64_t& collectedQualBytes)
{
    BamColumns* cols = block->getBamColumns().get();
    if (cols == nullptr) {
        return;
    }
    if (!cols->columnsBuilt) {
        if ((size_t)cols->recordStreamOffset > (size_t)block->getDataLen()) {
            return;
        }
        const uint8_t* stream = block->getBuffer() + cols->recordStreamOffset;
        const size_t streamLen = (size_t)block->getDataLen() - cols->recordStreamOffset;
        if (bamcol::parseRecordStream(stream, streamLen, *cols) != 0) {
            return;
        }
    }
    size_t qOff = 0;
    size_t sOff = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t qualLen = (uint32_t)(cols->lSeq[r] > 0 ? cols->lSeq[r] : 0);
        if (qualLen == 0) {
            continue;
        }
        if (sampleBudget != UINT32_MAX && qOff >= (size_t)sampleBudget) {
            break;
        }
        const uint8_t* qual = cols->qual.data() + qOff;
        const uint8_t* seq = cols->seq.data() + sOff;
        qOff += qualLen;
        sOff += qualLen;
        if (r < cols->qualMissing.size() && cols->qualMissing[r] != 0) {
            continue;   /* '*' in the SAM text path is not sampled either */
        }
        if (collectedQualBytes + qualLen > qualBudget) {
            continue;
        }
        for (uint32_t p = 0; p < qualLen; ++p) {
            freqByByte[qual[p]]++;
        }
        QualSampleRecord rec;
        rec.qual.assign((const char*)qual, qualLen);
        rec.seq.assign((const char*)seq, qualLen);
        rec.rev = (cols->flag[r] & 16) != 0;
        records.push_back(std::move(rec));
        collectedQualBytes += qualLen;
    }
}

/* Append QUAL records from a block; supports single-shot and cross-block
   accumulation. qualBudget is the total cap, not the remaining budget. */
void collectQualSamplesInto(RoughIOBlock* block,
                            std::vector<QualSampleRecord>& records,
                            std::vector<uint32_t>& freqByByte,
                            uint32_t sampleBudget,
                            uint64_t qualBudget,
                            uint64_t& collectedQualBytes)
{
    if (block != nullptr && block->getBamColumns() != nullptr) {
        collectBamQualSamplesInto(block, records, freqByByte, sampleBudget, qualBudget,
                                  collectedQualBytes);
        return;
    }
    SafeLineReader reader(block);

    const uint8_t* line = nullptr;
    uint32_t lineLen = 0;
    while (reader.nextLine(line, lineLen)) {
        if (reader.scannedBytes() >= sampleBudget) {
            break;
        }
        if (lineLen == 0 || line[0] == '@') {
            continue;
        }

        /* Split on tabs to locate the first SAM_FIELD_COUNT fields. */
        uint32_t beg[SAM_FIELD_COUNT] = {0};
        uint32_t end[SAM_FIELD_COUNT] = {0};
        uint32_t fieldIdx = 0;
        uint32_t pos = 0;
        while (pos <= lineLen && fieldIdx < SAM_FIELD_COUNT) {
            uint32_t tabPos = pos;
            while (tabPos < lineLen && line[tabPos] != '\t') {
                ++tabPos;
            }
            beg[fieldIdx] = pos;
            end[fieldIdx] = tabPos;
            ++fieldIdx;
            pos = tabPos + 1;
        }
        if (fieldIdx < SAM_FIELD_COUNT) {
            continue;   /* incomplete fields: skip the line */
        }

        uint32_t qBeg = beg[SAM_QUAL], qEnd = end[SAM_QUAL];
        if (qEnd <= qBeg) {
            continue;
        }
        /* QUAL '*' means missing quality. */
        if (qEnd - qBeg == 1 && line[qBeg] == '*') {
            continue;
        }

        uint32_t qualLen = qEnd - qBeg;
        /* Only complete records (no truncation); over-cap records are skipped but the
           scan continues. */
        if (collectedQualBytes + qualLen > qualBudget) {
            continue;
        }

        for (uint32_t p = qBeg; p < qEnd; ++p) {
            freqByByte[line[p]]++;
        }

        QualSampleRecord rec;
        rec.qual.assign((const char*)(line + qBeg), qualLen);
        rec.seq.assign((const char*)(line + beg[SAM_SEQ]), end[SAM_SEQ] - beg[SAM_SEQ]);

        /* Parse FLAG manually for the 0x10 (reverse) bit; the field is not NUL-terminated. */
        long flagVal = 0;
        for (uint32_t p = beg[SAM_FLAG]; p < end[SAM_FLAG]; ++p) {
            uint8_t ch = line[p];
            if (ch < '0' || ch > '9') {
                break;
            }
            flagVal = flagVal * 10 + (ch - '0');
        }
        rec.rev = (flagVal & 16) != 0;

        records.push_back(rec);
        collectedQualBytes += qualLen;
    }
}

/* Append a FASTQ record's QUAL with its base line as context and no strand (FASTQ has
   no FLAG). Only complete records; over-cap records are dropped without stopping. */
void appendFastqQualRecord(const uint8_t* qualLine, uint32_t qualLen,
                           const uint8_t* baseLine, uint32_t baseLen,
                           std::vector<QualSampleRecord>& records,
                           std::vector<uint32_t>& freqByByte,
                           uint64_t& collectedQualBytes,
                           uint64_t qualBudget)
{
    if (qualLen == 0) {
        return;
    }
    if (collectedQualBytes + qualLen > qualBudget) {
        return;
    }
    for (uint32_t p = 0; p < qualLen; ++p) {
        freqByByte[qualLine[p]]++;
    }
    QualSampleRecord rec;
    rec.qual.assign((const char*)qualLine, qualLen);
    rec.seq.assign((const char*)baseLine, baseLen);
    rec.rev = false;
    records.push_back(rec);
    collectedQualBytes += qualLen;
}

/* FASTQ counterpart of collectQualSamplesInto: consumes records four lines at a time. */
void collectFastqQualSamplesInto(RoughIOBlock* block,
                                 std::vector<QualSampleRecord>& records,
                                 std::vector<uint32_t>& freqByByte,
                                 uint32_t sampleBudget,
                                 uint64_t qualBudget,
                                 uint64_t& collectedQualBytes)
{
    SafeLineReader reader(block);

    const uint8_t* lines[4];
    uint32_t lens[4];
    uint32_t slot = 0;
    while (reader.nextLine(lines[slot], lens[slot])) {
        if (reader.scannedBytes() >= sampleBudget) {
            break;
        }
        ++slot;
        if (slot < 4) {
            continue;
        }
        slot = 0;
        if (lens[0] == 0 || lines[0][0] != '@') {
            continue;
        }
        appendFastqQualRecord(lines[3], lens[3], lines[1], lens[1], records, freqByByte,
                              collectedQualBytes, qualBudget);
    }
}
} /* namespace */

void CodecSelector::extractQualSamples(RoughIOBlock* block,
                                       std::vector<QualSampleRecord>& records,
                                       std::vector<uint32_t>& freqByByte,
                                       uint32_t sampleBudget,
                                       uint64_t qualBudget)
{
    records.clear();
    freqByByte.assign(256, 0);
    uint64_t collected = 0;
    collectQualSamplesInto(block, records, freqByByte, sampleBudget, qualBudget, collected);
}

/* Append a block's QUAL records to the cross-block accumulator, capped at
   QUAL_PRIOR_TRAIN_MAX. */
void CodecSelector::accumulateQualPrior(RoughIOBlock* block, QualPriorAccum& acc)
{
    if (block == nullptr || block->getDataLen() <= 0 || acc.full()) {
        return;
    }
    if (acc.freqByByte.empty()) {
        acc.freqByByte.assign(256, 0);
    }
    /* The budget is the total cap, not a remaining quota (see collectQualSamplesInto). */
    if (BlockUtil::isFastqBlock(block->getBlockType())) {
        collectFastqQualSamplesInto(block, acc.records, acc.freqByByte, UINT32_MAX,
                                    QUAL_PRIOR_TRAIN_MAX, acc.collectedBytes);
        return;
    }
    collectQualSamplesInto(block, acc.records, acc.freqByByte, UINT32_MAX, QUAL_PRIOR_TRAIN_MAX, acc.collectedBytes);
}

/* Train fcv2 on the accumulated QUAL and export a model snapshot. Only produces the
   snapshot, so coder/ stays unaware of blocks and file offsets. */
std::vector<uint8_t> CodecSelector::trainQualPriorModel(const QualPriorAccum& acc,
                                                        const QualFcv2Params& params,
                                                        uint64_t* trainedBytes)
{
    uint64_t trained = 0;
    for (const QualSampleRecord& r : acc.records) {
        trained += r.qual.size();
    }
    if (trainedBytes != nullptr) {
        *trainedBytes = trained;
    }
    if (trained == 0) {
        return {};
    }
    for (size_t b = 0; b < acc.freqByByte.size() && b < 256; ++b) {
        if (acc.freqByByte[b] > 0 && (b < (size_t)'!' || b > (size_t)'~')) {
            return {};
        }
    }

    try {
        std::vector<uint8_t> scratch((size_t)trained * 2 + (1u << 16), 0);
        coder_io io(scratch.data(), (int32_t)scratch.size());
        /* Translate the QualSelector tier into coder-layer parameters. */
        Fcv2Cfg cfg;
        cfg.cycleMax = params.cycleMax;
        cfg.cycleBucket = params.cycleBucket;
        cfg.prevShift = params.prevShift;
        cfg.useDedup = params.useDedup;
        cfg.counterMode = params.counterMode;
        cfg.cycleWrap = params.cycleWrap;
        coder_fcv2 coder(&io, acc.freqByByte, cfg);
        for (const QualSampleRecord& r : acc.records) {
            /* The compressed stream is discarded; only the adapted model state
               is needed for the snapshot.  train_record performs the identical
               model/counter updates without range coding. */
            coder.train_record((const uint8_t*)r.qual.data(),
                               (uint32_t)r.qual.size(), r.rev,
                               (const uint8_t*)r.seq.data(), (uint32_t)r.seq.size());
        }

        std::vector<uint8_t> snapshot;
        if (!coder.export_model(snapshot) || snapshot.empty()) {
            return {};
        }
        return snapshot;
    } catch (...) {
        /* Optimization only; any failure falls back to the prior-less path. */
        return {};
    }
}

/* True when the sampled records look like the reference-free target scenario:
 * every read unmapped (FLAG 0x4) and no read longer than 512 bases.  This is the
 * same condition SamCodecActuator uses to enable the SEQ fast path; it gates the
 * fcv2 counter-mode trial so only the target scenario may change bytes. */
static bool samSampleTargetLike(RoughIOBlock* block, uint32_t sampleBudget)
{
    SafeLineReader reader(block);
    const uint8_t* line = nullptr;
    uint32_t lineLen = 0;
    uint64_t records = 0;
    uint64_t unmapped = 0;
    uint32_t maxSeq = 0;
    while (reader.nextLine(line, lineLen)) {
        if (reader.scannedBytes() >= sampleBudget) {
            break;
        }
        if (lineLen == 0 || line[0] == '@') {
            continue;
        }
        long flag = -1;
        uint32_t seqLen = 0;
        uint32_t field = 0;
        uint32_t start = 0;
        for (uint32_t i = 0; i <= lineLen && field <= 9; ++i) {
            if (i != lineLen && line[i] != '\t') {
                continue;
            }
            if (field == 1) {
                flag = 0;
                for (uint32_t k = start; k < i; ++k) {
                    if (line[k] < '0' || line[k] > '9') {
                        flag = -1;
                        break;
                    }
                    flag = flag * 10 + (line[k] - '0');
                }
            } else if (field == 9) {
                seqLen = i - start;
                if (seqLen == 1 && line[start] == '*') {
                    seqLen = 0;
                }
            }
            ++field;
            start = i + 1;
        }
        if (flag < 0 || seqLen == 0) {
            continue;
        }
        ++records;
        if ((flag & 4) != 0) {
            ++unmapped;
        }
        if (seqLen > maxSeq) {
            maxSeq = seqLen;
        }
    }
    return records > 0 && unmapped == records && maxSeq > 0 && maxSeq <= 512;
}

uint32_t CodecSelector::extractSamFieldSamples(RoughIOBlock* block,
                                           std::vector<std::string>& fieldBufs,
                                           std::vector<std::vector<LineSample>>& fieldLines,
                                           uint32_t sampleBudget,
                                           uint8_t mode)
{
    fieldBufs.assign(SAM_FIELD_COUNT_SELECT, std::string());
    fieldLines.assign(SAM_FIELD_COUNT_SELECT, std::vector<LineSample>());
    SafeLineReader reader(block);

    const uint8_t* line = nullptr;
    uint32_t lineLen = 0;
    while (reader.nextLine(line, lineLen)) {
        if (reader.scannedBytes() >= sampleBudget) {
            break;
        }
        if (lineLen == 0 || line[0] == '@') {
            continue;
        }

        uint32_t fieldIdx = 0;
        uint32_t pos = 0;
        while (pos <= lineLen && fieldIdx < SAM_FIELD_COUNT_SELECT) {
            uint32_t tabPos = pos;
            while (tabPos < lineLen && line[tabPos] != '\t') {
                ++tabPos;
            }
            fieldBufs[fieldIdx].append((const char*)(line + pos), (size_t)(tabPos - pos));
            /* Record line views for line-based trials and for the POS delta trial
               (POS + RNAME). Only pointers are stored; the trailing tab is included. */
            if (fieldNeedsLineSample(fieldIdx, mode) ||
                fieldIdx == (uint32_t)SAM_POS || fieldIdx == (uint32_t)SAM_RNAME) {
                LineSample ls;
                ls.data = line + pos;
                ls.len = (uint32_t)(tabPos - pos) + 1;
                fieldLines[fieldIdx].push_back(ls);
            }
            ++fieldIdx;
            pos = tabPos + 1;
        }
    }
    return reader.scannedBytes();
}

/* Collect RNAME+POS line views for the POS delta trial, bounded by line count so the
   trial sees block-like volume; the two vectors stay index-aligned. */
uint32_t CodecSelector::extractPosDeltaSamples(RoughIOBlock* block,
                                               std::vector<LineSample>& posLines,
                                               std::vector<LineSample>& chrLines,
                                               uint32_t maxLines)
{
    posLines.clear();
    chrLines.clear();
    if (maxLines == 0) {
        return 0;
    }

    SafeLineReader reader(block);

    const uint8_t* line = nullptr;
    uint32_t lineLen = 0;
    while (reader.nextLine(line, lineLen)) {
        if (posLines.size() >= maxLines) {
            break;
        }
        if (lineLen == 0 || line[0] == '@') {
            continue;
        }

        uint32_t pos = 0;
        uint32_t fieldIdx = 0;
        bool haveChr = false;
        LineSample chr;
        while (pos <= lineLen && fieldIdx <= (uint32_t)SAM_POS) {
            uint32_t tabPos = pos;
            while (tabPos < lineLen && line[tabPos] != '\t') {
                ++tabPos;
            }
            if (fieldIdx == (uint32_t)SAM_RNAME) {
                chr.data = line + pos;
                chr.len = (uint32_t)(tabPos - pos) + 1; /* trailing tab, as compression feeds it */
                haveChr = true;
            } else if (fieldIdx == (uint32_t)SAM_POS) {
                /* Malformed/truncated line: drop it so the two views stay aligned. */
                if (!haveChr) {
                    break;
                }
                LineSample p;
                p.data = line + pos;
                p.len = (uint32_t)(tabPos - pos) + 1;
                chrLines.push_back(chr);
                posLines.push_back(p);
                break;
            }
            ++fieldIdx;
            pos = tabPos + 1;
        }
    }
    return reader.scannedBytes();
}

uint32_t CodecSelector::extractFastqFieldSamples(RoughIOBlock* block,
                                             std::vector<std::string>& fieldBufs,
                                             std::vector<std::vector<LineSample>>& fieldLines,
                                             std::vector<QualSampleRecord>& qualRecords,
                                             std::vector<uint32_t>& qualFreq,
                                             uint32_t sampleBudget,
                                             uint64_t qualBudget)
{
    fieldBufs.assign(FQ_FIELD_COUNT, std::string());
    fieldLines.assign(FQ_FIELD_COUNT, std::vector<LineSample>());
    qualRecords.clear();
    qualFreq.assign(256, 0);
    SafeLineReader reader(block);

    const uint8_t* lines[4];
    uint32_t lens[4];
    uint32_t slot = 0;
    uint64_t collectedQual = 0;

    while (reader.nextLine(lines[slot], lens[slot])) {
        if (reader.scannedBytes() >= sampleBudget) {
            break;
        }

        ++slot;
        if (slot < 4) {
            continue;
        }

        /* A complete 4-line FASTQ record is now buffered in lines[0..3]. */
        const uint8_t* id = lines[0];
        const uint8_t* comment = lines[2];
        if (lens[0] > 0 && lens[2] > 0 && id[0] == '@' && comment[0] == '+') {
            /* Line views are the block's own bytes including the newline. */
            static const uint32_t kFieldOfLine[4] = {FQ_ID, FQ_SEQ, FQ_COMMENT, FQ_QUAL};
            for (uint32_t l = 0; l < 4; ++l) {
                LineSample s;
                s.data = lines[l];
                s.len = lens[l] + 1;   /* the trailing newline; see the header */
                fieldLines[kFieldOfLine[l]].push_back(s);
            }

            if (lens[0] > 1) fieldBufs[FQ_ID].append((const char*)(id + 1), (size_t)(lens[0] - 1));
            if (lens[1] > 0) fieldBufs[FQ_SEQ].append((const char*)lines[1], (size_t)lens[1]);
            if (lens[3] > 0) fieldBufs[FQ_QUAL].append((const char*)lines[3], (size_t)lens[3]);
            if (lens[2] > 1) fieldBufs[FQ_COMMENT].append((const char*)(comment + 1), (size_t)(lens[2] - 1));

            appendFastqQualRecord(lines[3], lens[3], lines[1], lens[1], qualRecords, qualFreq,
                                  collectedQual, qualBudget);
        }

        slot = 0;
    }
    return reader.scannedBytes();
}

/* Whether the QUAL prior is worth writing: a fixed cost versus a benefit that grows
   with total QUAL volume. Unknown input size writes; the threshold is the break-even. */
static bool qualPriorPaysOff(uint64_t qualSampleBytes, uint64_t scannedBytes, uint64_t inputTotalBytes)
{
    /* Break-even total QUAL volume, taken at the high end of the measured range so the
       prior is never written at a loss. Size trade-off only. */
    const uint64_t QUAL_PRIOR_MIN_TOTAL = 150ull * 1024ull * 1024ull;

    if (inputTotalBytes == 0 || scannedBytes == 0) {
        LOG_INFO("Input size unknown, keep QUAL prior.");
        return true;
    }

    const double qualShare = (double)qualSampleBytes / (double)scannedBytes;
    const uint64_t estimatedQual = (uint64_t)(qualShare * (double)inputTotalBytes);

    LOG_INFO("Estimated total QUAL %llu bytes (share %.4f of %llu), prior threshold %llu.",
             (unsigned long long)estimatedQual, qualShare,
             (unsigned long long)inputTotalBytes, (unsigned long long)QUAL_PRIOR_MIN_TOTAL);

    return estimatedQual >= QUAL_PRIOR_MIN_TOTAL;
}

/* Run the independent per-field trials in parallel on the idle cores. The verdict
   depends only on measured sizes, never on order or timing. */
void runTrialsInParallel(const std::vector<std::function<void()>>& tasks)
{
    if (tasks.empty()) {
        return;
    }

    const unsigned hw = std::thread::hardware_concurrency();
    size_t workers = (hw == 0) ? 1u : (size_t)hw;
    if (workers > tasks.size()) {
        workers = tasks.size();
    }
    if (workers <= 1) {
        for (size_t i = 0; i < tasks.size(); ++i) {
            tasks[i]();
        }
        return;
    }

    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    pool.reserve(workers - 1);
    for (size_t i = 1; i < workers; ++i) {
        pool.emplace_back([&tasks, &next]() {
            while (true) {
                const size_t k = next.fetch_add(1, std::memory_order_relaxed);
                if (k >= tasks.size()) {
                    break;
                }
                tasks[k]();
            }
        });
    }
    /* The calling thread takes part too, otherwise one core stays unused. */
    while (true) {
        const size_t k = next.fetch_add(1, std::memory_order_relaxed);
        if (k >= tasks.size()) {
            break;
        }
        tasks[k]();
    }
    for (size_t i = 0; i < pool.size(); ++i) {
        pool[i].join();
    }
}

/* Decimal value of a field view, stopping at the first non-digit (FLAG, POS). */
static uint64_t parseDecimalField(const LineSample& field)
{
    uint64_t value = 0;
    for (uint32_t i = 0; i < field.len; ++i) {
        if (field.data[i] < '0' || field.data[i] > '9') {
            break;
        }
        value = value * 10 + (uint64_t)(field.data[i] - '0');
    }
    return value;
}

/* Candidate lists are heterogeneous only in where they are configured; the registry
   gate (trialCandidate + creatable + profile/level eligible) is shared. */
static std::vector<CoderType> filterEligibleCandidates(std::vector<CoderType> configured,
                                                       uint8_t mode, uint8_t level)
{
    std::vector<CoderType> candidates;
    candidates.reserve(configured.size());
    for (size_t c = 0; c < configured.size(); ++c) {
        const CoderType type = configured[c];
        const CoderDescriptor* desc = CoderFactory::descriptor(type);
        if (desc == nullptr || !desc->trialCandidate || !CoderFactory::canMake(type) ||
            !CoderFactory::eligible(type, mode, level)) {
            continue;
        }
        candidates.push_back(type);
    }
    return candidates;
}

static std::vector<CoderType> appendExtremeCandidates(std::vector<CoderType> configured,
                                                      const std::vector<CoderType>& extra)
{
    configured.insert(configured.end(), extra.begin(), extra.end());
    return configured;
}

/* Candidate coders for a SAM field: its mode-specific list intersected with the
   registry's profile/level gate. Empty means a fixed strategy or none available. */
static std::vector<CoderType> eligibleCandidates(uint32_t fieldIdx, uint8_t mode, uint8_t level)
{
    std::vector<CoderType> configured = samFieldCandidates(fieldIdx, mode);
    const std::vector<CoderType> extra = samFieldExtremeCandidates(fieldIdx, mode, level);
    return filterEligibleCandidates(appendExtremeCandidates(std::move(configured), extra),
                                    mode, level);
}

/* BAM candidate list intersected with the registry's profile/level gate. */
static std::vector<CoderType> eligibleBamCandidates(uint32_t fieldIdx, uint8_t mode, uint8_t level)
{
    std::vector<CoderType> configured = bamFieldCandidates(fieldIdx, mode);
    const std::vector<CoderType> extra = bamFieldExtremeCandidates(fieldIdx, mode, level);
    return filterEligibleCandidates(appendExtremeCandidates(std::move(configured), extra),
                                    mode, level);
}

/* The same intersection for a FASTQ field, read off kFastqFieldCoderConfig. */
static std::vector<CoderType> eligibleFastqCandidates(uint32_t fieldIdx, uint8_t mode, uint8_t level)
{
    std::vector<CoderType> configured = fastqFieldCandidates(fieldIdx, mode);
    const std::vector<CoderType> extra = fastqFieldExtremeCandidates(fieldIdx, mode, level);
    return filterEligibleCandidates(appendExtremeCandidates(std::move(configured), extra),
                                    mode, level);
}

/* Chromosome index of an RNAME view, or 0xFFFF for '*', '=', or an undeclared name. */
static uint16_t chrIndexOf(const LineSample& field)
{
    if (field.len == 0) {
        return 0xFFFF;
    }
    if (field.len == 1 && (field.data[0] == '*' || field.data[0] == '=')) {
        return 0xFFFF;
    }
    const uint16_t idx =
        SamInfo::getInstance().getChrNameIndex(std::string((const char*)field.data, field.len));
    return (idx != 65535) ? idx : 0xFFFF;
}

/* The SEQ match payload coder: coder_fc by default (single-entry list, no trial). At the
   extreme-ratio level (-l9) coder_bwt_cm joins it and the smaller of the two is taken.
   Returned as a FieldCodecSelection so the per-field table reports the choice. */
static FieldCodecSelection seqMatchCoderChoice(const uint8_t* sample, uint32_t segmentLen,
                                               uint8_t level, uint64_t fileBytes,
                                               bool allowOrder1)
{
    FieldCodecSelection sel;
    sel.status = FieldStatus::SELECTED;
    sel.selectedCoder = CoderType::FC;
    sel.sampleLen = segmentLen;
    sel.decidedLen = segmentLen;
    sel.rounds = 1;

    if (level < 9 && !allowOrder1) {
        return sel;
    }
    if (level < 9) {
        /* Deterministic version of the actuator's per-block probe, run once on the
           pre-selection sample so every block uses the same coder. */
        uint32_t fc = 0, ctx = 0, ak = 0;
        uint64_t fcu = 0, ctxu = 0, aku = 0;
        const bool okFc = seqTrialCoder(CoderType::FC, sample, segmentLen, level, false, fc, fcu);
        const bool okCtx =
            seqTrialCoder(CoderType::ARITH_CTX, sample, segmentLen, level, false, ctx, ctxu);
        const bool okAk =
            seqTrialCoder(CoderType::ARITH_K, sample, segmentLen, level, false, ak, aku);
        if (!okAk) {
            return sel;
        }
        if (!okFc) { fc = ak; }
        if (!okCtx) { ctx = ak; }
        sel.selectedCoder = seqDecideCoder(fc, ctx, ak, fileBytes);
        sel.bestCompLen = (sel.selectedCoder == CoderType::FC)
                              ? fc
                              : (sel.selectedCoder == CoderType::ARITH_CTX ? ctx : ak);
        return sel;
    }

    const CoderType kCandidates[2] = {CoderType::BWT_CM, CoderType::FC};
    for (int i = 0; i < 2; ++i) {
        const CoderType type = kCandidates[i];
        /* coder_fc refuses inputs of FC_MIN_LEN bytes or less (and above its own maximum). */
        if (type == CoderType::FC &&
            (segmentLen <= FC_MIN_LEN || segmentLen >= (uint32_t)FC_MAX_LEN)) {
            continue;
        }
        uint32_t outLen = 0, usec = 0;
        if (!trialStream(type, sample, segmentLen, level, outLen, usec)) {
            continue;   /* this coder cannot carry the segment */
        }
        sel.addTrial(type, outLen, usec);
    }

    uint32_t chosenLen = 0;
    sel.selectedCoder = pickTrialWinner(sel, level, chosenLen);
    sel.bestCompLen = chosenLen;
    return sel;
}

/* One record of the SEQ reference trial: its SEQ range in the sample plus either views
   into a SAM text block or values resolved directly from BAM columns. */
struct SeqRefRecord {
    uint32_t seqBeg = 0;
    uint32_t seqEnd = 0;
    LineSample flag{nullptr, 0};
    LineSample rname{nullptr, 0};
    LineSample pos{nullptr, 0};
    LineSample cigar{nullptr, 0};
    bool resolved = false;
    uint16_t flagVal = 0;
    uint64_t posVal = 0;
    uint16_t chrId = 0;
    uint32_t refConsumed = 0;
    std::vector<CigarOp> ops;
};

static uint32_t extractSeqReferenceSamples(RoughIOBlock* block,
                                           std::vector<SeqRefRecord>& records,
                                           std::vector<uint8_t>& seq,
                                           std::vector<uint32_t>& nPositions,
                                           uint32_t sampleBudget)
{
    records.clear();
    seq.clear();
    nPositions.clear();
    if (block == nullptr || block->getBuffer() == nullptr) {
        return 0;
    }
    const uint8_t* buffer = block->getBuffer();
    const std::vector<size_t>& npos = block->getNpos();
    seq.reserve(sampleBudget);

    for (size_t lineIdx = 0; lineIdx < npos.size(); ++lineIdx) {
        if (seq.size() >= sampleBudget) {
            break;   /* sample full; the rest of the block is not read */
        }
        const size_t lineStart = (lineIdx == 0) ? 0 : npos[lineIdx - 1] + 1;
        const size_t lineEnd = npos[lineIdx];
        if (lineStart >= lineEnd || buffer[lineStart] == '@') {
            continue;   /* header line */
        }

        size_t colBeg[SAM_FIELD_COUNT];
        size_t colEnd[SAM_FIELD_COUNT];
        uint32_t col = 0;
        size_t p = lineStart;
        while (col < SAM_FIELD_COUNT && p < lineEnd) {
            colBeg[col] = p;
            while (p < lineEnd && buffer[p] != '\t') {
                ++p;
            }
            colEnd[col] = p;
            ++col;
            ++p;    /* step over the tab, or past the end of the line */
        }
        if (col < 10) {
            continue;   /* a record line carries at least ten columns */
        }

        const size_t seqBeg = colBeg[SAM_SEQ];
        const size_t seqEnd = colEnd[SAM_SEQ];
        if (seqEnd <= seqBeg) {
            continue;
        }
        const size_t avail = seqEnd - seqBeg;
        const size_t left = sampleBudget - seq.size();
        const size_t take = (avail < left) ? avail : left;

        SeqRefRecord rec;
        rec.seqBeg = (uint32_t)seq.size();
        rec.seqEnd = (uint32_t)(seq.size() + take);
        rec.flag.data = buffer + colBeg[SAM_FLAG];
        rec.flag.len = (uint32_t)(colEnd[SAM_FLAG] - colBeg[SAM_FLAG]);
        rec.rname.data = buffer + colBeg[SAM_RNAME];
        rec.rname.len = (uint32_t)(colEnd[SAM_RNAME] - colBeg[SAM_RNAME]);
        rec.pos.data = buffer + colBeg[SAM_POS];
        rec.pos.len = (uint32_t)(colEnd[SAM_POS] - colBeg[SAM_POS]);
        rec.cigar.data = buffer + colBeg[SAM_CIGAR];
        rec.cigar.len = (uint32_t)(colEnd[SAM_CIGAR] - colBeg[SAM_CIGAR]);

        const size_t base = seq.size();
        for (size_t i = 0; i < take; ++i) {
            const uint8_t ch = buffer[seqBeg + i];
            if (ch == 'N') {
                nPositions.push_back((uint32_t)(base + i));
            }
            seq.push_back(ch);
        }
        records.push_back(rec);
    }
    return (uint32_t)seq.size();
}

/* Compressed size of one form of a class's N positions (0 if uncodable); only the size
   is wanted, so the bytes go to a scratch buffer. */
static uint32_t nposFormSize(const uint8_t* data, uint32_t len, uint8_t level, uint8_t mode,
                             bool useBamConfig = false)
{
    if (len == 0) {
        return 0;
    }
    std::vector<uint8_t> scratch((size_t)len * 2 + 65536);
    coder_io trialIo(scratch.data(), (int32_t)scratch.size());
    const CoderType type = useBamConfig
                               ? CoderFactory::bamFieldCoderForMode(SAM_SEQ, mode, CoderType::BWT_CM)
                               : CoderFactory::fieldCoderForMode(SAM_SEQ, mode, CoderType::BWT_CM);
    CoderFactory::applyLevel(&trialIo, type, level);
    std::shared_ptr<coder> trialCoder = CoderFactory::makeEncoder(type, &trialIo);
    trialCoder->encode_line(data, len);
    trialCoder->encode_flush();
    return (trialIo.err == coder_io::IO_OK && trialIo.data_len > 0) ? (uint32_t)trialIo.data_len : 0;
}

/* Best of the three N-position forms (0 absolute, 1 deltas, 2 runs); ties keep the
   earlier form. `exc` must have keepForms set. */
static int32_t pickSeqExcForm(SeqExceptionClass& exc, uint8_t level, uint8_t mode,
                              bool useBamConfig = false)
{
    exc.closeRun();   /* close the open run so it is measurable */

    const uint32_t absSize = nposFormSize((const uint8_t*)exc.abs.data(),
                                          (uint32_t)(exc.abs.size() * sizeof(uint32_t)), level, mode,
                                          useBamConfig);
    const uint32_t varSize = nposFormSize(exc.varint.data(), (uint32_t)exc.varint.size(), level, mode,
                                          useBamConfig);
    std::vector<uint8_t> runBuf;
    runBuf.reserve((exc.runGaps.size() << 1) + 16);
    buildRunForm(exc, runBuf);
    const uint32_t runSize = nposFormSize(runBuf.data(), (uint32_t)runBuf.size(), level, mode,
                                          useBamConfig);

    int32_t best = 0;
    uint32_t bestSize = absSize;
    if (varSize > 0 && (bestSize == 0 || varSize < bestSize)) {
        best = 1;
        bestSize = varSize;
    }
    if (runSize > 0 && (bestSize == 0 || runSize < bestSize)) {
        best = 2;
    }
    return best;
}

/* Shared verdict side of the SEQ reference trial: build the payload, choose the match
   coder and split layout, and pick the N-position form. */
static bool runSeqRefTrial(const std::vector<SeqRefRecord>& records,
                           const std::vector<uint8_t>& seq,
                           const std::vector<uint32_t>& nPositions,
                           Reference* reference, uint8_t level, uint8_t mode,
                           PreprocessInfo& info, bool useBamConfig,
                           const std::vector<ChromosomeInfo>* headerChrs)
{
    std::vector<uint8_t> match;
    match.reserve(seq.size());
    /* The split layout's two halves, built alongside so the layout can be trialled. */
    std::vector<uint8_t> mat;
    std::vector<uint8_t> ins;
    mat.reserve(seq.size() / 2 + 1024);
    ins.reserve(seq.size() / 2 + 1024);
    uint32_t maxSeqLen = 0;
    std::vector<uint8_t> ref2bit;
    std::vector<uint8_t> coded;
    std::vector<CigarOp> opsLocal;
    uint32_t refCoded = 0;
    bool refUsable = (reference != nullptr);
    if (refUsable && headerChrs != nullptr) {
        refUsable = referenceLinesUpWithHeader(reference, *headerChrs);
    }
    Reference* effectiveRef = refUsable ? reference : nullptr;
    std::unordered_map<std::string, uint16_t> headerChrIds;
    if (headerChrs != nullptr) {
        headerChrIds.reserve(headerChrs->size() * 2);
        for (size_t i = 0; i < headerChrs->size(); ++i) {
            headerChrIds.emplace((*headerChrs)[i].name, (uint16_t)i);
        }
    }
    for (size_t r = 0; r < records.size(); ++r) {
        const SeqRefRecord& rec = records[r];
        const uint32_t seqLength = rec.seqEnd - rec.seqBeg;
        if (seqLength == 0) {
            continue;
        }
        const uint8_t* seqStart = seq.data() + rec.seqBeg;

        uint16_t flag = 0;
        uint64_t startPos = 0;
        uint16_t chrId = 0;
        uint32_t refConsumed = 0;
        const std::vector<CigarOp>* opsPtr = &opsLocal;
        if (rec.resolved) {
            flag = rec.flagVal;
            startPos = rec.posVal;
            chrId = rec.chrId;
            refConsumed = rec.refConsumed;
            opsPtr = &rec.ops;
        } else {
            flag = (uint16_t)parseDecimalField(rec.flag);
            startPos = parseDecimalField(rec.pos);
            if (headerChrs != nullptr) {
                const std::string rname((const char*)rec.rname.data, rec.rname.len);
                const auto it = headerChrIds.find(rname);
                chrId = (it != headerChrIds.end()) ? it->second : SEQ_CHR_ID_NONE;
            } else {
                chrId = chrIndexOf(rec.rname);
            }
            opsLocal.clear();
            refConsumed = parseCigarOps(rec.cigar.data, rec.cigar.len, opsLocal);
        }
        const std::vector<CigarOp>& ops = *opsPtr;

        /* Same payload branch as the block pass (buildSeqRecordPayload); N positions
           were counted over the whole sample. */
        coded.assign(seqLength, 0);
        ref2bit.assign(seqLength + 8, 0);
        const SeqRecordPayload payload =
            buildSeqRecordPayload(chrId, flag, startPos, refConsumed, ops, seqStart, seqLength,
                                  effectiveRef, headerChrs, coded.data(), ref2bit.data());
        if (payload.usedReference) {
            ++refCoded;
        }
        if (seqLength > maxSeqLen) {
            maxSeqLen = seqLength;
        }
        partitionSeqPayload(ops, payload.bytes, seqLength, payload.usedReference, mat, ins);
        match.insert(match.end(), payload.bytes, payload.bytes + payload.length);
    }
    if (match.empty()) {
        return false;
    }

    /* Same RLE decision as the block pass, so the reported segment is the one encoded. */
    const SeqRleSplit rle = splitSeqMatchStream(match.data(), (uint32_t)match.size());
    const uint8_t* payload = rle.useRle ? rle.run.get() : match.data();
    const uint32_t payloadLen = rle.useRle ? rle.runLength : (uint32_t)match.size();
    if (payloadLen == 0) {
        return false;
    }

    const FieldCodecSelection verdict =
        (mode == PBGZ_MODE_FAST)
            ? fixedSelection(CoderType::RANS, payloadLen)
            : seqMatchCoderChoice(payload, payloadLen, level, info.inputTotalBytes,
                                  reference != nullptr);
    info.fields[SAM_SEQ] = verdict;

    /* A caller-published verdict (>= 0) wins over this trial; -1 is undecided. */
    if (info.seqMatchCoder.load(std::memory_order_relaxed) < 0) {
        info.setSeqMatchCoder((int32_t)verdict.selectedCoder);
    }

    /* Split layout trial: code the aligned M/=/X bytes and the inserted/soft-clipped bytes as
       two streams and keep it only when it is clearly smaller than the single match stream.
       Long reads with a meaningful I/S share are the case it targets; short reads keep the
       legacy layout (their sample can prefer split while per-block RANS on soft clips costs
       more than the single match stream), so a short-read block cannot regress. */
    if (info.seqSplitMode.load(std::memory_order_relaxed) < 0) {
        bool useSplit = false;
        uint32_t singleSize = 0;
        uint32_t splitSize = 0;
        const uint64_t totalBases = (uint64_t)mat.size() + (uint64_t)ins.size();
        const bool enoughIns = (!ins.empty()) && (totalBases > 0) &&
                               ((uint64_t)ins.size() * 10 >= totalBases * 1);
        bool tried = false;
        if (!mat.empty() && enoughIns && level < 9 && maxSeqLen > 512) {
            tried = true;
            const CoderType trialCoder = CoderType::FC;
            const SeqRleSplit srle = splitSeqMatchStream(match.data(), (uint32_t)match.size());
            const uint8_t* sp = srle.useRle ? srle.run.get() : match.data();
            const uint32_t sl = srle.useRle ? srle.runLength : (uint32_t)match.size();
            uint32_t part = 0, usec = 0;
            const CoderType singleCoder = (trialCoder == CoderType::FC &&
                                           (sl <= FC_MIN_LEN || sl >= (uint32_t)FC_MAX_LEN))
                                              ? CoderType::BWT_CM : trialCoder;
            bool ok = trialStream(singleCoder, sp, sl, level, part, usec);
            singleSize = part;
            if (ok && srle.useRle && srle.valLength > 0) {
                if (trialStream(CoderType::BWT_CM, srle.val.get(), srle.valLength, level, part, usec)) {
                    singleSize += part;
                } else {
                    ok = false;
                }
            }
            const SeqRleSplit mrle = splitSeqMatchStream(mat.data(), (uint32_t)mat.size());
            const uint8_t* mp = mrle.useRle ? mrle.run.get() : mat.data();
            const uint32_t ml = mrle.useRle ? mrle.runLength : (uint32_t)mat.size();
            const CoderType matCoder = (trialCoder == CoderType::FC &&
                                        (ml <= FC_MIN_LEN || ml >= (uint32_t)FC_MAX_LEN))
                                           ? CoderType::BWT_CM : trialCoder;
            bool ok2 = trialStream(matCoder, mp, ml, level, part, usec);
            splitSize = part;
            if (ok2 && mrle.useRle && mrle.valLength > 0) {
                if (trialStream(CoderType::BWT_CM, mrle.val.get(), mrle.valLength, level, part, usec)) {
                    splitSize += part;
                } else {
                    ok2 = false;
                }
            }
            if (ok2 && trialStream(CoderType::RANS, ins.data(), (uint32_t)ins.size(), level, part, usec)) {
                splitSize += part;
            } else {
                ok2 = false;
            }
            /* 1% margin plus a little per-stream overhead: only an unambiguous win switches. */
            useSplit = ok && ok2 && (splitSize + 64 + splitSize / 100 < singleSize);
        }
        if (tried) {
            info.seqSplitMode.store(useSplit ? 1 : 0, std::memory_order_relaxed);
        }
        LOG_INFO("SEQ layout trial: single=%u split=%u (m=%u ins=%u, maxRead=%u, tried=%d) -> %s",
                 singleSize, splitSize, (uint32_t)mat.size(), (uint32_t)ins.size(), maxSeqLen,
                 (int)tried, tried ? (useSplit ? "split" : "single") : "not-tried");
    }

    /* The smallest N-position form is a file property, so measure it once here. */
    if (!nPositions.empty() && info.nposForm.load(std::memory_order_relaxed) < 0) {
        SeqExceptionClass exc;
        exc.keepForms = true;   /* all three columns must be kept for comparison */
        exc.abs.reserve(nPositions.size() + 16);
        exc.varint.reserve(nPositions.size() + 64);
        for (size_t i = 0; i < nPositions.size(); ++i) {
            exc.add(nPositions[i]);
        }
        info.setNposForm(pickSeqExcForm(exc, level, mode, useBamConfig));
    }

    LOG_DEBUG("SEQ payload: %u of %u records reference-coded, payload %u -> %s (match %u), "
              "npos form %d",
              refCoded, (unsigned)records.size(), payloadLen,
              coderTypeToMagic(verdict.selectedCoder), (uint32_t)match.size(),
              info.nposForm.load(std::memory_order_relaxed));
    return true;
}

static bool selectSeqReferenceCoder(RoughIOBlock* block, Reference* reference, uint8_t level,
                                    uint8_t mode, PreprocessInfo& info,
                                    const std::vector<ChromosomeInfo>* headerChrs)
{
    if (block == nullptr || reference == nullptr) {
        return false;
    }

    /* The @SQ lines RNAME resolves against; the reader thread usually already registered
       them, and re-parsing is a no-op. */
    SamUtil::prefetchHeaderChromosomes(block->getBuffer(), block->getDataLen(), block->getNpos());

    std::vector<SeqRefRecord> records;
    std::vector<uint8_t> seq;
    std::vector<uint32_t> nPositions;
    extractSeqReferenceSamples(block, records, seq, nPositions, kSeqRefSampleBytes);
    if (seq.empty()) {
        return false;
    }
    return runSeqRefTrial(records, seq, nPositions, reference, level, mode, info, false,
                          headerChrs);
}

/* BAM counterpart of selectSeqReferenceCoder: build the same 2 MB SEQ sample straight
   from the structured columns.  Rendered SAM fields are resolved numerically (FLAG, POS,
   chromosome id) and the CIGAR is parsed through the same text form the old sample used,
   so the coder/layout verdicts stay byte-identical. */
static bool selectBamSeqReferenceCoder(const BamColumns& cols, uint32_t includedRecords,
                                       Reference* reference, uint8_t level, uint8_t mode,
                                       PreprocessInfo& info,
                                       const std::vector<ChromosomeInfo>* headerChrs)
{
    if (reference == nullptr) {
        return false;
    }
    const std::vector<ChromosomeInfo>& allChr =
        (headerChrs != nullptr) ? *headerChrs : SamInfo::getInstance().getAllChromosomeInfo();
    std::vector<SeqRefRecord> records;
    std::vector<uint8_t> seq;
    std::vector<uint32_t> nPositions;
    seq.reserve(kSeqRefSampleBytes);
    size_t qOff = 0, sOff = 0, cOff = 0;
    std::string cigarText;
    std::vector<CigarOp> parsedOps;

    for (uint32_t r = 0; r < includedRecords; ++r) {
        if (seq.size() >= kSeqRefSampleBytes) {
            break;
        }
        const uint32_t nQ = cols.qnameLen[r];
        const bool headerLine = (nQ > 0 && cols.qname[qOff] == (uint8_t)'@');
        qOff += nQ;
        const uint32_t lSeq = (cols.lSeq[r] > 0) ? (uint32_t)cols.lSeq[r] : 0;
        const uint32_t nOps = cols.cigarLen[r];
        if (headerLine) {
            sOff += lSeq;
            cOff += nOps;
            continue;
        }

        /* Rendered SEQ field is '*' when lSeq == 0, otherwise the lSeq bases. */
        const uint32_t avail = (lSeq > 0) ? lSeq : 1u;
        const size_t left = (size_t)kSeqRefSampleBytes - seq.size();
        const uint32_t take = (avail < left) ? avail : (uint32_t)left;

        SeqRefRecord rec;
        rec.seqBeg = (uint32_t)seq.size();
        rec.seqEnd = (uint32_t)(seq.size() + take);
        for (uint32_t i = 0; i < take; ++i) {
            const uint8_t ch = (lSeq > 0) ? cols.seq[sOff + i] : (uint8_t)'*';
            if (ch == 'N') {
                nPositions.push_back(rec.seqBeg + i);
            }
            seq.push_back(ch);
        }

        rec.resolved = true;
        rec.flagVal = cols.flag[r];
        rec.posVal = (cols.pos[r] < 0) ? 0 : ((uint64_t)cols.pos[r] + 1);

        std::string rname;
        if (cols.refId[r] >= 0 && (size_t)cols.refId[r] < allChr.size()) {
            rname = allChr[cols.refId[r]].name;
        } else {
            rname = "*";
        }
        if (rname.empty() || (rname.size() == 1 && (rname[0] == '*' || rname[0] == '='))) {
            rec.chrId = SEQ_CHR_ID_NONE;
        } else if (headerChrs != nullptr) {
            /* cols.refId is the @SQ index; headerChrs keeps the same order. */
            const uint32_t refId = (uint32_t)cols.refId[r];
            rec.chrId = (refId < allChr.size()) ? (uint16_t)refId : SEQ_CHR_ID_NONE;
        } else {
            const uint16_t idx = SamInfo::getInstance().getChrNameIndex(rname);
            rec.chrId = (idx != 65535) ? idx : SEQ_CHR_ID_NONE;
        }

        cigarText.clear();
        if (nOps == 0) {
            cigarText.push_back('*');
        } else {
            for (uint32_t i = 0; i < nOps; ++i) {
                bamfmt::cigarOpText(cols.cigar[cOff + i], cigarText);
            }
        }
        parsedOps.clear();
        rec.refConsumed = parseCigarOps((const uint8_t*)cigarText.data(),
                                        (uint32_t)cigarText.size(), parsedOps);
        rec.ops = parsedOps;
        records.push_back(std::move(rec));

        sOff += lSeq;
        cOff += nOps;
    }
    if (seq.empty()) {
        return false;
    }
    return runSeqRefTrial(records, seq, nPositions, reference, level, mode, info, true,
                          headerChrs);
}

/* Scan the QNAME column of a buffer whose lines end at npos (newline excluded),
   locate its header block and tab positions, and analyze the names. */
static bool analyzeQnameColumnBuffer(const uint8_t* buffer, const std::vector<size_t>& npos,
                                     IdSplitAnalysis& analysis,
                                     std::vector<LineTabs>& fieldTabs, size_t& headEndLine)
{
    if (buffer == nullptr || npos.empty()) {
        return false;
    }

    headEndLine = 0;
    while (headEndLine < npos.size()) {
        const size_t lineStart = (headEndLine == 0) ? 0 : npos[headEndLine - 1] + 1;
        if (lineStart >= npos[headEndLine] || buffer[lineStart] != '@') {
            break;
        }
        ++headEndLine;
    }

    for (size_t lineIdx = headEndLine; lineIdx < npos.size(); ++lineIdx) {
        const size_t lineStart = (lineIdx == 0) ? 0 : npos[lineIdx - 1] + 1;
        const size_t lineEnd = npos[lineIdx];
        if (lineStart >= lineEnd || buffer[lineStart] == '@') {
            fieldTabs.emplace_back();
            continue;
        }
        LineTabs tabs;
        for (size_t i = lineStart; i < lineEnd; ++i) {
            if (buffer[i] == '\t') {
                tabs.push_back((int64_t)(i - lineStart));
            }
        }
        if (tabs.empty()) {
            return false;
        }
        fieldTabs.push_back(std::move(tabs));
    }
    return analyzeQnameColumn(buffer, npos, fieldTabs, (int64_t)headEndLine, analysis);
}

/* Collect the QNAME column and its tab positions from a SAM-text block. Returns false
   when the block has no record QNAME or the split layout cannot address every line. */
static bool collectQnameColumn(RoughIOBlock* block, IdSplitAnalysis& analysis,
                               std::vector<LineTabs>& fieldTabs, size_t& headEndLine)
{
    if (block == nullptr || block->getBuffer() == nullptr) {
        return false;
    }
    return analyzeQnameColumnBuffer(block->getBuffer(), block->getNpos(), analysis, fieldTabs,
                                    headEndLine);
}

/* Shared QNAME layout trial body: run affix/qname/dedup encoders on one QNAME column
   and publish the winning layout plus the second-stage confirmation seed. */
static bool selectQnameLayoutFromColumn(const uint8_t* buffer, const std::vector<size_t>& npos,
                                        const IdSplitAnalysis& analysis,
                                        const std::vector<LineTabs>& fieldTabs,
                                        size_t headEndLine, size_t scratchSize,
                                        BlockType scratchType, uint32_t initialBlockId,
                                        PreprocessInfo& info)
{
    /* Run the candidate encoders as the block pass does, into throwaway scratch blocks.
       The three layouts only read the shared QnameColumnInput/analysis, so run them in
       parallel; each keeps its own scratch buffer/sink/meta. */
    RoughIOBlock scratchAffix(scratchSize);
    RoughIOBlock scratchQname(scratchSize);
    RoughIOBlock scratchDedup(scratchSize);
    scratchAffix.setBlockType(scratchType);
    scratchQname.setBlockType(scratchType);
    scratchDedup.setBlockType(scratchType);
    coder_err_sink sinkAffix, sinkQname, sinkDedup;

    QnameColumnInput in;
    in.buffer = buffer;
    in.npos = &npos;
    in.headEndLine = (int64_t)headEndLine;
    in.fieldTabs = &fieldTabs;

    Json::Value metaAffix;
    Json::Value metaQname;
    Json::Value metaDedup;
    uint32_t srcAffix = 0;
    uint32_t srcQname = 0;
    uint32_t srcDedup = 0;
    int32_t lenAffix = -1;
    int32_t lenQname = -1;
    int32_t lenDedup = -1;
    uint32_t affixUs = 0;
    uint32_t qnameUs = 0;
    uint32_t dedupUs = 0;
    std::vector<std::function<void()>> layoutTrials;
    layoutTrials.reserve(3);
    layoutTrials.push_back([&]() {
        const auto t0 = std::chrono::steady_clock::now();
        try {
            lenAffix = encodeQnameSplit(in, analysis, &scratchAffix, &sinkAffix, QNAME_TRIAL_LINES,
                                        metaAffix, srcAffix);
        } catch (const std::exception& e) {
            LOG_WARNING("QNAME affix trial failed: %s", e.what());
            lenAffix = -1;
        } catch (...) {
            lenAffix = -1;
        }
        affixUs = (uint32_t)std::chrono::duration_cast<std::chrono::microseconds>(
                      std::chrono::steady_clock::now() - t0).count();
    });
    layoutTrials.push_back([&]() {
        const auto t0 = std::chrono::steady_clock::now();
        try {
            lenQname = encodeQnameByQname(in, &scratchQname, &sinkQname, QNAME_TRIAL_LINES,
                                          metaQname, srcQname);
        } catch (const std::exception& e) {
            LOG_WARNING("QNAME coder trial failed: %s", e.what());
            lenQname = -1;
        } catch (...) {
            lenQname = -1;
        }
        qnameUs = (uint32_t)std::chrono::duration_cast<std::chrono::microseconds>(
                      std::chrono::steady_clock::now() - t0).count();
    });
    layoutTrials.push_back([&]() {
        const auto t0 = std::chrono::steady_clock::now();
        try {
            lenDedup = encodeQnameDedup(in, analysis, &scratchDedup, &sinkDedup,
                                        QNAME_TRIAL_LINES, metaDedup, srcDedup);
        } catch (const std::exception& e) {
            LOG_WARNING("QNAME dedup trial failed: %s", e.what());
            lenDedup = -1;
        } catch (...) {
            lenDedup = -1;
        }
        dedupUs = (uint32_t)std::chrono::duration_cast<std::chrono::microseconds>(
                      std::chrono::steady_clock::now() - t0).count();
    });
    runTrialsInParallel(layoutTrials);

    /* The smallest of affix / qname / dedup; a failure of one leaves the others. */
    int32_t bestLen = -1;
    int32_t layout = 1;   /* affix is the fallback */
    if (lenAffix >= 0) {
        bestLen = lenAffix;
        layout = 1;
    }
    if (lenQname >= 0 && (bestLen < 0 || lenQname < bestLen)) {
        bestLen = lenQname;
        layout = 0;
    }
    if (lenDedup >= 0 && (bestLen < 0 || lenDedup < bestLen)) {
        bestLen = lenDedup;
        layout = 2;
    }
    if (bestLen < 0) {
        layout = 1;
    }
    const CoderType bestCoder = (layout == 0) ? CoderType::QNAME : CoderType::AFFIX_MATCH;

    FieldCodecSelection sel;
    sel.status = FieldStatus::SELECTED;
    sel.selectedCoder = bestCoder;
    sel.sampleLen = (srcAffix != 0) ? srcAffix : (srcQname != 0 ? srcQname : srcDedup);
    sel.decidedLen = sel.sampleLen;
    sel.rounds = 1;
    if (lenAffix >= 0) {
        sel.addTrial(CoderType::AFFIX_MATCH, (uint32_t)lenAffix, affixUs);
    }
    if (lenQname >= 0) {
        sel.addTrial(CoderType::QNAME, (uint32_t)lenQname, qnameUs);
    }
    if (lenDedup >= 0) {
        /* The dedup layout has no coder table row of its own; report it as an affix variant. */
        sel.addTrial(CoderType::AFFIX_MATCH, (uint32_t)lenDedup, dedupUs);
    }
    sel.bestCompLen = (bestLen > 0) ? (uint32_t)bestLen : 0;
    info.fields[SAM_QNAME] = sel;
    info.setQnameUseAffix(layout);
    /* The sparse numeric QNAME path is a file-level gate: only a dedup layout whose
       sampled tail segments are numeric and sparse enters it.  Other files keep the
       exact old encoder path for every block. */
    info.setQnameSparseNumeric(layout == 2 &&
                               qnameSparseNumericFits(in, analysis, QNAME_TRIAL_LINES));

    /* Seed the reader-thread confirmation. A full 20k-line first sample needs no
       second stage; the default 10k-read block does. */
    const uint32_t trialLines =
        (uint32_t)std::min<size_t>(fieldTabs.size(), QNAME_TRIAL_LINES);
    info.qnameAffixSize = (lenAffix >= 0) ? lenAffix : 0;
    info.qnameQnameSize = (lenQname >= 0) ? lenQname : 0;
    info.qnameDedupSize = (lenDedup >= 0) ? lenDedup : 0;
    info.qnameTrialBytes = srcAffix;
    info.qnameTrialLines = trialLines;
    info.qnameConfirmBlocks = 0;
    info.qnameInitialBlockId = initialBlockId;
    info.qnameConfirmed = (lenAffix < 0 || lenQname < 0 || lenDedup < 0 ||
                           trialLines >= QNAME_TRIAL_LINES);

    LOG_DEBUG("QNAME trial: affix=%d qname=%d dedup=%d (up to %u of the block's %u lines) -> %s",
              lenAffix, lenQname, lenDedup, QNAME_TRIAL_LINES, (unsigned)fieldTabs.size(),
              layout == 1 ? "affix" : (layout == 2 ? "dedup" : "qname"));
    return true;
}

bool CodecSelector::selectQnameLayout(RoughIOBlock* block, PreprocessInfo& info)
{
    if (block == nullptr || block->getBuffer() == nullptr) {
        return false;
    }
    IdSplitAnalysis analysis;
    std::vector<LineTabs> fieldTabs;
    size_t headEndLine = 0;
    if (!collectQnameColumn(block, analysis, fieldTabs, headEndLine)) {
        return false;
    }
    return selectQnameLayoutFromColumn(block->getBuffer(), block->getNpos(), analysis, fieldTabs,
                                       headEndLine, block->getBufferSize(), block->getBlockType(),
                                       (uint32_t)block->getBlockId(), info);
}

/* BAM counterpart of selectQnameLayout: build a QNAME-only line buffer (name + '\t' +
   newline per record), analyze it with the same split layout code, and try the three
   layouts.  The old rendered sample exposed a block id of -1 to this trial; keep that
   so the reader-side confirmation runs on the same blocks as before. */
static bool selectBamQnameLayout(const BamColumns& cols, uint32_t includedRecords,
                                 PreprocessInfo& info)
{
    if (includedRecords == 0) {
        return false;
    }
    std::vector<uint8_t> qbuf;
    qbuf.reserve((size_t)includedRecords * 48);
    std::vector<size_t> npos;
    npos.reserve(includedRecords);
    size_t qOff = 0;
    for (uint32_t r = 0; r < includedRecords; ++r) {
        const uint32_t nQ = cols.qnameLen[r];
        qbuf.insert(qbuf.end(), cols.qname.begin() + qOff, cols.qname.begin() + qOff + nQ);
        qOff += nQ;
        qbuf.push_back('\t');
        npos.push_back(qbuf.size());
        qbuf.push_back('\n');
    }

    IdSplitAnalysis analysis;
    std::vector<LineTabs> fieldTabs;
    size_t headEndLine = 0;
    if (!analyzeQnameColumnBuffer(qbuf.data(), npos, analysis, fieldTabs, headEndLine)) {
        return false;
    }
    const size_t scratchSize = std::max<size_t>((size_t)2 << 20,
                                                qbuf.size() * 2 + (1u << 20));
    return selectQnameLayoutFromColumn(qbuf.data(), npos, analysis, fieldTabs, headEndLine,
                                       scratchSize, SAM, UINT32_MAX, info);
}

/* Reader-thread second stage: try both layouts on a few lines from later blocks and
   switch only when the cumulative evidence is clear. Called before the block is
   enqueued, so all workers see the same verdict for it. */
bool CodecSelector::confirmQnameLayout(RoughIOBlock* block, PreprocessInfo& info)
{
    if (block == nullptr || info.qnameConfirmed) {
        return false;
    }
    if (info.qnameInitialBlockId == (uint32_t)block->getBlockId()) {
        return false;   /* already measured as the first sample */
    }
    IdSplitAnalysis analysis;
    std::vector<LineTabs> fieldTabs;
    size_t headEndLine = 0;
    if (!collectQnameColumn(block, analysis, fieldTabs, headEndLine)) {
        return false;   /* header/raw/unsplittable block: a later one may still qualify */
    }
    const uint32_t limit =
        (uint32_t)std::min<size_t>(fieldTabs.size(), QNAME_CONFIRM_LINES);
    if (limit == 0) {
        return false;
    }

    const uint32_t scratchSize =
        (uint32_t)std::min<size_t>(block->getBufferSize(), 4u << 20);
    RoughIOBlock scratch(scratchSize);
    scratch.setBlockType(block->getBlockType());
    coder_err_sink sink;
    QnameColumnInput in;
    in.buffer = block->getBuffer();
    in.npos = &block->getNpos();
    in.headEndLine = (int64_t)headEndLine;
    in.fieldTabs = &fieldTabs;

    Json::Value metaAffix;
    Json::Value metaQname;
    Json::Value metaDedup;
    uint32_t srcAffix = 0;
    uint32_t srcQname = 0;
    uint32_t srcDedup = 0;
    int32_t lenAffix = -1;
    int32_t lenQname = -1;
    int32_t lenDedup = -1;
    try {
        lenAffix = encodeQnameSplit(in, analysis, &scratch, &sink, limit, metaAffix, srcAffix);
        scratch.setDataLen(0);
        lenQname = encodeQnameByQname(in, &scratch, &sink, limit, metaQname, srcQname);
        scratch.setDataLen(0);
        lenDedup = encodeQnameDedup(in, analysis, &scratch, &sink, limit, metaDedup, srcDedup);
        scratch.setDataLen(0);
    } catch (const std::exception& e) {
        LOG_WARNING("QNAME confirmation trial failed: %s", e.what());
    } catch (...) {
        /* A malformed block will be rejected by pre-analysis and stored as binary. */
    }
    if (lenAffix < 0 || lenQname < 0 || lenDedup < 0) {
        /* One layout cannot address this block; keep the current verdict. */
        info.qnameConfirmed = true;
        return false;
    }

    info.qnameAffixSize += lenAffix;
    info.qnameQnameSize += lenQname;
    info.qnameDedupSize += lenDedup;
    info.qnameTrialBytes += srcAffix;
    info.qnameTrialLines += limit;
    ++info.qnameConfirmBlocks;
    if (info.qnameTrialLines < QNAME_TRIAL_LINES &&
        info.qnameConfirmBlocks < QNAME_CONFIRM_BLOCKS) {
        return true;
    }

    /* Layout indices: 0 = qname, 1 = affix, 2 = dedup. Switch only when the best
       alternative wins by QNAME_SWITCH_MARGIN percent. */
    const int32_t cur = info.qnameUseAffix.load(std::memory_order_relaxed);
    const int64_t sizes[3] = {info.qnameQnameSize, info.qnameAffixSize, info.qnameDedupSize};
    int best = -1;
    int64_t bestSize = 0;
    for (int i = 0; i < 3; ++i) {
        if (sizes[i] > 0 && (best < 0 || sizes[i] < bestSize)) {
            best = i;
            bestSize = sizes[i];
        }
    }
    bool changed = false;
    if (best >= 0 && best != cur &&
        (cur < 0 || cur > 2 || sizes[cur] <= 0 ||
         bestSize * 100 < sizes[cur] * (100 - QNAME_SWITCH_MARGIN))) {
        info.setQnameUseAffix(best);
        changed = true;
    }
    static const char* const kLayoutNames[3] = {"qname", "affix", "dedup"};
    const int shown = (best >= 0) ? best : ((cur >= 0 && cur < 3) ? cur : 1);
    LOG_INFO("QNAME layout %s after %u lines/%u blocks: affix=%lld qname=%lld dedup=%lld -> %s",
             changed ? "switched" : "confirmed", info.qnameTrialLines, info.qnameConfirmBlocks,
             (long long)info.qnameAffixSize, (long long)info.qnameQnameSize,
             (long long)info.qnameDedupSize, kLayoutNames[shown]);
    info.qnameConfirmed = true;
    return true;
}

/* Structured-BAM QNAME confirmation: extract QNAME-only lines straight from the raw
   record stream (the same QNAME-only sample the old reader-side helper built; no full
   SAM record render), then run the regular second-stage layout confirmation. */
bool CodecSelector::confirmBamQnameLayout(RoughIOBlock* block, PreprocessInfo& info)
{
    if (block == nullptr || info.qnameConfirmed) {
        return false;
    }
    const BamColumns* cols = block->getBamColumns().get();
    const size_t off = (cols != nullptr) ? (size_t)cols->recordStreamOffset : 0;
    const size_t len = (size_t)block->getDataLen();
    if (off > len) {
        return false;
    }
    const uint8_t* recordStream = block->getBuffer() + off;
    const size_t streamLen = len - off;
    if (recordStream == nullptr || streamLen == 0) {
        return false;
    }

    RoughIOBlock qnameSample((size_t)16 << 20);
    uint8_t* out = qnameSample.getBuffer();
    const size_t cap = qnameSample.getBufferSize();
    size_t pos = 0;
    size_t outLen = 0;
    uint32_t n = 0;
    uint32_t maxLine = 0;
    const uint32_t maxRecords = 20000;
    while (pos + 4 <= streamLen && n < maxRecords) {
        int32_t recSize = 0;
        memcpy(&recSize, recordStream + pos, sizeof(recSize));
        if (recSize <= 0 || pos + 4 + (size_t)recSize > streamLen) {
            break;
        }
        const uint8_t* rec = recordStream + pos + 4;
        if (recSize < 33) {
            pos += 4 + (size_t)recSize;
            continue;
        }
        const uint8_t lReadName = rec[8];
        if (lReadName > 1 && (size_t)lReadName <= (size_t)recSize - 32) {
            const size_t qn = (size_t)lReadName - 1;   /* strip the trailing NUL */
            if (outLen + qn + 2 > cap) {
                break;
            }
            memcpy(out + outLen, rec + 32, qn);
            outLen += qn;
            out[outLen++] = '\t';
            qnameSample.getNpos().push_back(outLen);
            out[outLen++] = '\n';
            if (qn + 1 > maxLine) {
                maxLine = (uint32_t)qn + 1;
            }
            ++n;
        }
        pos += 4 + (size_t)recSize;
    }
    if (outLen == 0) {
        return false;
    }
    qnameSample.setDataLen((int64_t)outLen);
    qnameSample.setBlockType(SAM);
    if (maxLine > 0) {
        qnameSample.setMaxLineLen(maxLine);
    }
    qnameSample.setBlockId(block->getBlockId());
    return confirmQnameLayout(&qnameSample, info);
}

/* Reader-thread QUAL confirmation. The first-block trial can settle on a coder that is
   best on its (prefix) sample but not on the rest of the file; this later check samples a
   segment from the middle of each block and only switches after two blocks of evidence. */
bool CodecSelector::confirmQualCoder(RoughIOBlock* block, PreprocessInfo& info,
                                     uint8_t compressLevel)
{
    if (block == nullptr || info.qualConfirmDone) {
        return false;
    }
    const FieldCodecSelection* sel = info.getField(SAM_QUAL);
    if (sel == nullptr || sel->status != FieldStatus::SELECTED) {
        info.qualConfirmDone = true;
        return false;
    }
    /* Switching policy by speed:
         - slow -> fast (QCM -> QUAL): switch as soon as the fast coder wins at all,
           since it improves size and speed together;
         - fast -> slow (QUAL -> QCM): only with a clear size margin (2%), so a noisy
           sample cannot trade a large speed loss for a negligible size gain. */
    const CoderType incumbent = sel->selectedCoder;
    if (incumbent != CoderType::QCM && incumbent != CoderType::QUAL) {
        info.qualConfirmDone = true;
        return false;
    }
    const bool slowToFast = (incumbent == CoderType::QCM);
    const CoderType challenger = slowToFast ? CoderType::QUAL : CoderType::QCM;

    /* Collect the block's QUAL records, then keep a 2 MB window from the middle: the
       first-block sample already covered the prefix, so the confirmation must not reuse it. */
    std::vector<QualSampleRecord> records;
    std::vector<uint32_t> freqByByte(256, 0);
    uint64_t collected = 0;
    /* 512 KB from the middle: same verdict as the whole block on the files measured
       (ERR11512181 l8: 217.59 MB either way), at a fraction of the copy/trial cost. */
    /* 2 MB (the confirmation then trials the middle half, ~1 MB).  Swept on the
       QUAL-sensitive files: 128 KB and >=1 MB reproduce the full-window verdict
       (K27ac_R2 l8: 225,222,304), 256-768 KB flip it (226,491,346); 2 MB is the
       smallest tested-safe point and 8x smaller than the old 16 MB window, though the
       measured time difference is negligible (READ_dispatch 9161 vs 9178 ms on
       ERR11512181 l8). */
    uint64_t budget = std::min<uint64_t>((uint64_t)block->getDataLen(), 2u << 20);
    collectQualSamplesInto(block, records, freqByByte, (uint32_t)budget, budget, collected);
    const size_t n = records.size();
    if (n < 2) {
        info.qualConfirmDone = true;
        return false;
    }

    std::vector<QualSampleRecord> sample;
    std::vector<uint32_t> sampleFreq(256, 0);
    uint64_t sampleBytes = 0;
    for (size_t i = n / 2; i < n && sampleBytes < budget; ++i) {
        sampleBytes += records[i].qual.size();
        for (uint8_t ch : records[i].qual) {
            ++sampleFreq[ch];
        }
        sample.push_back(std::move(records[i]));
    }
    if (sample.empty()) {
        info.qualConfirmDone = true;
        return false;
    }

    const std::vector<CoderType> candidates = {CoderType::QCM, CoderType::QUAL};
    const FieldCodecSelection verdict =
        QualSelector::select(sample, sampleFreq, compressLevel, candidates, false, false);
    uint32_t incumbentLen = 0;
    uint32_t challengerLen = 0;
    for (uint32_t t = 0; t < verdict.trialCount; ++t) {
        if (verdict.trialCoder[t] == incumbent) {
            incumbentLen = verdict.trialLen[t];
        } else if (verdict.trialCoder[t] == challenger) {
            challengerLen = verdict.trialLen[t];
        }
    }
    if (incumbentLen == 0 || challengerLen == 0) {
        info.qualConfirmDone = true;
        return false;
    }

    ++info.qualConfirmBlocks;
    info.qualConfirmIncumbent += incumbentLen;
    info.qualConfirmChallenger += challengerLen;
    LOG_INFO("QUAL coder confirm block %lld: %s=%u %s=%u (total %llu vs %llu, %u blocks)",
             (long long)block->getBlockId(),
             coderTypeToMagic(incumbent), incumbentLen,
             coderTypeToMagic(challenger), challengerLen,
             (unsigned long long)info.qualConfirmIncumbent,
             (unsigned long long)info.qualConfirmChallenger,
             info.qualConfirmBlocks);

    /* Slow -> fast: one block with any win. Fast -> slow: two blocks and a 2% win. */
    const bool enough = slowToFast ? (info.qualConfirmBlocks >= 1)
                                   : (info.qualConfirmBlocks >= 2);
    const uint32_t slowMarginPct = 2;
    const bool challengerWins =
        slowToFast
            ? ((uint64_t)info.qualConfirmChallenger < (uint64_t)info.qualConfirmIncumbent)
            : ((uint64_t)info.qualConfirmChallenger * 100ull <
               (uint64_t)info.qualConfirmIncumbent * (100ull - slowMarginPct));
    if (enough && challengerWins) {
        info.setQualCoder((int32_t)challenger);
        info.qualConfirmDone = true;
        LOG_INFO("QUAL coder switched after %u blocks: %s -> %s",
                 info.qualConfirmBlocks, coderTypeToMagic(incumbent),
                 coderTypeToMagic(challenger));
        return true;
    }
    if (info.qualConfirmBlocks >= 4) {
        info.qualConfirmDone = true;
    }
    return false;
}


namespace {

/* One BAM record rendered as its SAM field texts, used only to build per-field trial
   samples.  This is deliberately not one concatenated SAM record line: each field keeps
   its own bytes and the line length is computed for the sampling cutoff. */
struct BamFormattedRecord {
    std::string field[SAM_FIELD_COUNT_SELECT];
    std::string tags;       /* renderBamTags output: "\tTAG:TYPE:VALUE"... */
    bool hasOption = false; /* true when at least one tag token was rendered */

    void clear()
    {
        for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
            field[f].clear();
        }
        tags.clear();
        hasOption = false;
    }
};

/* Sequential formatter over BamColumns; the cursor advances with the record index, just
   like the old rendered-sample offsets did. */
class BamFieldFormatter {
public:
    explicit BamFieldFormatter(const BamColumns& cols)
        : cols_(cols), allChr_(SamInfo::getInstance().getAllChromosomeInfo()) {}

    void format(uint32_t r, BamFormattedRecord& out)
    {
        out.clear();
        const uint32_t lSeq = (cols_.lSeq[r] > 0) ? (uint32_t)cols_.lSeq[r] : 0;
        const uint32_t nQ = cols_.qnameLen[r];
        const uint32_t nOps = cols_.cigarLen[r];
        const uint32_t nTags = cols_.tagsLen[r];

        out.field[SAM_QNAME].assign((const char*)cols_.qname.data() + qOff_, nQ);
        qOff_ += nQ;
        out.field[SAM_FLAG] = std::to_string(cols_.flag[r]);
        if (cols_.refId[r] >= 0 && (size_t)cols_.refId[r] < allChr_.size()) {
            out.field[SAM_RNAME] = allChr_[cols_.refId[r]].name;
        } else {
            out.field[SAM_RNAME] = "*";
        }
        out.field[SAM_POS] = (cols_.pos[r] < 0) ? "0" : std::to_string(cols_.pos[r] + 1);
        out.field[SAM_MAPQ] = std::to_string(cols_.mapq[r]);
        if (nOps == 0) {
            out.field[SAM_CIGAR] = "*";
        } else {
            for (uint32_t i = 0; i < nOps; ++i) {
                bamfmt::cigarOpText(cols_.cigar[cOff_ + i], out.field[SAM_CIGAR]);
            }
        }
        cOff_ += nOps;
        if (cols_.nextRefId[r] < 0) {
            out.field[SAM_RNEXT] = "*";
        } else if (cols_.nextRefId[r] == cols_.refId[r]) {
            out.field[SAM_RNEXT] = "=";
        } else if ((size_t)cols_.nextRefId[r] < allChr_.size()) {
            out.field[SAM_RNEXT] = allChr_[cols_.nextRefId[r]].name;
        } else {
            out.field[SAM_RNEXT] = "*";
        }
        out.field[SAM_PNEXT] = (cols_.nextPos[r] < 0) ? "0" : std::to_string(cols_.nextPos[r] + 1);
        out.field[SAM_TLEN] = std::to_string(cols_.tlen[r]);
        if (lSeq > 0) {
            out.field[SAM_SEQ].assign((const char*)cols_.seq.data() + sOff_, lSeq);
        } else {
            out.field[SAM_SEQ] = "*";
        }
        sOff_ += lSeq;
        if (lSeq > 0) {
            out.field[SAM_QUAL].assign((const char*)cols_.qual.data() + qQualOff_, lSeq);
        } else {
            out.field[SAM_QUAL] = "*";
        }
        qQualOff_ += lSeq;
        if (nTags > 0) {
            bamfmt::renderTags(cols_.tags.data() + tagOff_,
                               cols_.tags.data() + tagOff_ + nTags, out.tags);
            out.hasOption = !out.tags.empty();
        }
        tagOff_ += nTags;
    }

    uint32_t lineSize(const BamFormattedRecord& rec) const
    {
        size_t n = SAM_FIELD_COUNT - 1;   /* tab separators between the 11 mandatory fields */
        for (uint32_t f = 0; f < SAM_FIELD_COUNT; ++f) {
            n += rec.field[f].size();
        }
        n += rec.tags.size();
        return (uint32_t)n;
    }

private:
    const BamColumns& cols_;
    const std::vector<ChromosomeInfo>& allChr_;
    size_t qOff_ = 0, sOff_ = 0, qQualOff_ = 0, cOff_ = 0, tagOff_ = 0;
};

struct BamSampleInfo {
    uint32_t records = 0;
    uint64_t renderedLen = 0;   /* bytes with one '\n' per record, as the old sample block had */
    std::vector<uint32_t> lineLens;   /* rendered line length excluding '\n' */
};

/* Reproduce the old BAM-to-SAM sample's cap cutoff and per-line lengths without
   building the SAM text.  RoughIOBlock doubles its constructor argument, so the old sample's
   buffer size was 2 * max(64 MB, rawBlockLen * 2 + 1 MB). */
static BamSampleInfo computeBamSampleInfo(const BamColumns& cols, uint64_t rawBlockDataLen)
{
    BamSampleInfo sample;
    const size_t argCap = std::max<size_t>((size_t)64 << 20,
                                           (size_t)rawBlockDataLen * 2 + (1u << 20));
    const size_t cap = argCap * 2;
    BamFieldFormatter fmt(cols);
    BamFormattedRecord rec;
    size_t outLen = 0;
    for (uint32_t r = 0; r < cols.nRecords; ++r) {
        fmt.format(r, rec);
        const size_t lineSize = fmt.lineSize(rec);
        if (outLen + lineSize + 1 > cap) {
            break;
        }
        sample.lineLens.push_back((uint32_t)lineSize);
        outLen += lineSize + 1;
        ++sample.records;
    }
    sample.renderedLen = outLen;
    return sample;
}

struct BamFieldSamples {
    std::vector<std::string> fieldBufs;
    std::vector<std::string> lineBufs;
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> lineRanges;
    std::vector<std::vector<LineSample>> fieldLines;
};

/* Direct BAM twin of extractSamFieldSamples: build the same per-field byte streams and
   line views from the columns, honoring the same 4 MB scanned-byte cutoff. */
static uint32_t extractBamFieldSamples(const BamColumns& cols, const BamSampleInfo& sample,
                                       uint8_t mode, uint32_t sampleBudget,
                                       BamFieldSamples& out)
{
    out.fieldBufs.assign(SAM_FIELD_COUNT_SELECT, std::string());
    out.lineBufs.assign(SAM_FIELD_COUNT_SELECT, std::string());
    out.lineRanges.assign(SAM_FIELD_COUNT_SELECT,
                          std::vector<std::pair<uint32_t, uint32_t>>());
    out.fieldLines.assign(SAM_FIELD_COUNT_SELECT, std::vector<LineSample>());

    bool needLine[SAM_FIELD_COUNT_SELECT];
    for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
        needLine[f] = bamFieldNeedsLineSample(f, mode) ||
                      f == (uint32_t)SAM_POS || f == (uint32_t)SAM_RNAME;
    }

    BamFieldFormatter fmt(cols);
    BamFormattedRecord rec;
    uint32_t scanned = 0;
    for (uint32_t r = 0; r < sample.records; ++r) {
        fmt.format(r, rec);
        const uint32_t lineLen = sample.lineLens[r];
        scanned += lineLen + 1;
        if (scanned >= sampleBudget) {
            break;
        }
        if (lineLen == 0 ||
            (!rec.field[SAM_QNAME].empty() && rec.field[SAM_QNAME][0] == '@')) {
            continue;
        }

        for (uint32_t f = 0; f < SAM_FIELD_COUNT; ++f) {
            out.fieldBufs[f].append(rec.field[f]);
            if (needLine[f]) {
                const uint32_t off = (uint32_t)out.lineBufs[f].size();
                out.lineBufs[f].append(rec.field[f]);
                char delim = '\t';
                if (f == (uint32_t)SAM_QUAL && !rec.hasOption) {
                    delim = '\n';
                }
                out.lineBufs[f].push_back(delim);
                out.lineRanges[f].emplace_back(off, (uint32_t)out.lineBufs[f].size() - off);
            }
        }
        if (rec.hasOption) {
            const size_t next = rec.tags.find('\t', 1);
            const char* tok = rec.tags.data() + 1;
            const uint32_t tokLen =
                (uint32_t)((next == std::string::npos) ? rec.tags.size() - 1 : next - 1);
            out.fieldBufs[SAM_FIELD_COUNT].append(tok, tokLen);
            if (needLine[SAM_FIELD_COUNT]) {
                const uint32_t off = (uint32_t)out.lineBufs[SAM_FIELD_COUNT].size();
                out.lineBufs[SAM_FIELD_COUNT].append(tok, tokLen);
                out.lineBufs[SAM_FIELD_COUNT].push_back(next == std::string::npos ? '\n' : '\t');
                out.lineRanges[SAM_FIELD_COUNT].emplace_back(
                    off, (uint32_t)out.lineBufs[SAM_FIELD_COUNT].size() - off);
            }
        }
    }

    for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
        out.fieldLines[f].reserve(out.lineRanges[f].size());
        const uint8_t* base = (const uint8_t*)out.lineBufs[f].data();
        for (const auto& range : out.lineRanges[f]) {
            LineSample ls;
            ls.data = base + range.first;
            ls.len = range.second;
            out.fieldLines[f].push_back(ls);
        }
    }
    return scanned;
}

/* Direct BAM twin of samSampleTargetLike over the same rendered-line budget. */
static bool bamSampleTargetLike(const BamColumns& cols, const BamSampleInfo& sample,
                                uint32_t sampleBudget)
{
    uint64_t records = 0;
    uint64_t unmapped = 0;
    uint32_t maxSeq = 0;
    uint64_t scanned = 0;
    size_t qOff = 0;
    for (uint32_t r = 0; r < sample.records; ++r) {
        const uint32_t nQ = cols.qnameLen[r];
        const bool header = (nQ > 0 && cols.qname[qOff] == (uint8_t)'@');
        qOff += nQ;
        scanned += (uint64_t)sample.lineLens[r] + 1;
        if (scanned >= sampleBudget) {
            break;
        }
        if (header) {
            continue;
        }
        const uint32_t lSeq = (uint32_t)cols.lSeq[r];
        const uint32_t seqLen = (lSeq > 0) ? lSeq : 0;   /* rendered '*' parses as 0 */
        if (seqLen == 0) {
            continue;
        }
        ++records;
        if ((cols.flag[r] & 4u) != 0) {
            ++unmapped;
        }
        if (seqLen > maxSeq) {
            maxSeq = seqLen;
        }
    }
    return records > 0 && unmapped == records && maxSeq > 0 && maxSeq <= 512;
}

/* Direct BAM twin of the rendered-sample QUAL extractor used by analyzeSam's first
   trial: sampleBudget is the full rendered sample length (so, as before, the final line
   is skipped when the cumulative scan reaches it), qualBudget caps collected QUAL bytes. */
static void extractBamInitialQualSamples(const BamColumns& cols, const BamSampleInfo& sample,
                                         uint32_t sampleBudget, uint64_t qualBudget,
                                         std::vector<QualSampleRecord>& records,
                                         std::vector<uint32_t>& freqByByte)
{
    records.clear();
    freqByByte.assign(256, 0);
    uint64_t collected = 0;
    uint64_t scanned = 0;
    size_t qOff = 0, sOff = 0;
    for (uint32_t r = 0; r < sample.records; ++r) {
        const uint32_t nQ = cols.qnameLen[r];
        const bool header = (nQ > 0 && cols.qname[qOff] == (uint8_t)'@');
        qOff += nQ;
        scanned += (uint64_t)sample.lineLens[r] + 1;
        if (scanned >= sampleBudget) {
            break;
        }
        const uint32_t lSeq = (cols.lSeq[r] > 0) ? (uint32_t)cols.lSeq[r] : 0;
        if (header) {
            sOff += lSeq;
            continue;
        }
        if (lSeq == 0) {
            continue;
        }
        const uint8_t* seq = cols.seq.data() + sOff;
        const uint8_t* qual = cols.qual.data() + sOff;
        sOff += lSeq;
        /* A one-byte '*' in the rendered QUAL field means missing quality. */
        if (lSeq == 1 && qual[0] == '*') {
            continue;
        }
        if (collected + lSeq > qualBudget) {
            continue;
        }
        for (uint32_t p = 0; p < lSeq; ++p) {
            freqByByte[qual[p]]++;
        }
        QualSampleRecord rec;
        rec.qual.assign((const char*)qual, lSeq);
        rec.seq.assign((const char*)seq, lSeq);
        rec.rev = (cols.flag[r] & 16u) != 0;
        records.push_back(std::move(rec));
        collected += lSeq;
    }
}

/* Direct BAM twin of the POS trial: rebuild the same delta-varint samples as
   extractPosDeltaSamples/fieldLines would have supplied, without materializing text. */
static FieldCodecSelection selectBamPosDeltaCoder(const BamColumns& cols,
                                                  const BamSampleInfo& sample,
                                                  uint32_t sampledPosLines,
                                                  uint32_t maxLines,
                                                  std::vector<uint64_t>* varintCounts,
                                                  uint8_t compressLevel)
{
    if (varintCounts != nullptr) {
        varintCounts->assign(256, 0);
    }
    const auto& allChr = SamInfo::getInstance().getAllChromosomeInfo();

    uint32_t nonHeader = 0;
    size_t qOff = 0;
    for (uint32_t r = 0; r < sample.records; ++r) {
        const uint32_t nQ = cols.qnameLen[r];
        if (!(nQ > 0 && cols.qname[qOff] == (uint8_t)'@')) {
            ++nonHeader;
        }
        qOff += nQ;
    }
    const uint32_t posLinesCount = std::min(maxLines, nonHeader);
    const uint32_t count = std::min(nonHeader, std::max(posLinesCount, sampledPosLines));

    std::vector<uint8_t> varint;
    int64_t prevPos = 0;
    std::string prevChr;
    std::string chr;
    uint32_t taken = 0;
    qOff = 0;
    for (uint32_t r = 0; r < sample.records && taken < count; ++r) {
        const uint32_t nQ = cols.qnameLen[r];
        const bool header = (nQ > 0 && cols.qname[qOff] == (uint8_t)'@');
        qOff += nQ;
        if (header) {
            continue;
        }
        if (cols.refId[r] >= 0 && (size_t)cols.refId[r] < allChr.size()) {
            chr = allChr[cols.refId[r]].name;
        } else {
            chr = "*";
        }
        if (taken > 0 && !prevChr.empty() && chr != prevChr) {
            prevPos = 0;
        }
        prevChr = chr;
        const int64_t pos = (cols.pos[r] < 0) ? 0 : (int64_t)cols.pos[r] + 1;
        const int64_t delta = pos - prevPos;
        prevPos = pos;
        appendPosVarint(varint, varintCounts, delta);
        ++taken;
    }
    return finishPosDeltaSelection(varint, compressLevel);
}

}  // namespace

int32_t CodecSelector::analyzeSam(RoughIOBlock* block, uint64_t inputTotalBytes, PreprocessInfo& info,
                                  uint8_t compressLevel, uint8_t mode, Reference* reference,
                                  const std::vector<ChromosomeInfo>* headerChrs)
{
    std::vector<std::string> fieldBufs;
    std::vector<std::vector<LineSample>> fieldLines;
    info.scannedBytes = extractSamFieldSamples(block, fieldBufs, fieldLines, trialSampleTarget(), mode);

    /* Decided before the trials: when the QUAL prior is written it also defines the
       fcv2 Huffman tree, so the QUAL trial must use the same tree as the encoder. */
    const bool qualPriorExpected = qualPriorPaysOff(fieldBufs[SAM_QUAL].size(),
                                                    info.scannedBytes, inputTotalBytes);
    /* Target scenario: short reads, every sampled read unmapped. */
    const bool samTargetLike = samSampleTargetLike(block, trialSampleTarget());

    info.fields.resize(SAM_FIELD_COUNT_SELECT);
    uint64_t totalSample = 0;

    /* Three phases: build one trial per field, run them in parallel, then apply the
       file-level consequences (QUAL/POS prior) serially. */
    std::vector<std::function<void()>> trials;
    std::vector<uint64_t> posCounts;
    uint64_t posSampleBytes = 0;
    bool qualSelectedFcv2 = false;

    for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
        const std::string& buf = fieldBufs[f];
        totalSample += buf.size();

        /* With a reference, SEQ is trialled on the match payload rather than its raw
           text; this trial also settles the N-position form. Falls back to the raw-text
           trial when it can take no verdict. */
        if (f == (uint32_t)SAM_SEQ && reference != nullptr) {
            const uint8_t* sampleData = (const uint8_t*)buf.data();
            const uint32_t sampleLen = (uint32_t)buf.size();
            const std::vector<LineSample>* sampleLines = &fieldLines[f];
            std::vector<CoderType> seqCandidates = eligibleCandidates(f, mode, compressLevel);
            trials.push_back([block, reference, headerChrs, compressLevel, mode, &info, f,
                              sampleData, sampleLen, sampleLines, seqCandidates]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + f);
                if (selectSeqReferenceCoder(block, reference, compressLevel, mode, info,
                                            headerChrs)) {
                    return;
                }
                if (seqCandidates.empty()) {
                    info.fields[f].status = FieldStatus::SKIPPED;
                    info.fields[f].sampleLen = sampleLen;
                } else {
                    info.fields[f] = selectCoder(sampleData, sampleLen, sampleLines, seqCandidates,
                                                 compressLevel);
                }
            });
            continue;
        }

        /* QNAME is never written as raw text but as one of two layouts; the layout
           trial replaces the raw-text one and falls back to it on no verdict. */
        if (f == (uint32_t)SAM_QNAME) {
            const uint8_t* sampleData = (const uint8_t*)buf.data();
            const uint32_t sampleLen = (uint32_t)buf.size();
            const std::vector<LineSample>* sampleLines = &fieldLines[f];
            std::vector<CoderType> qnameCandidates = eligibleCandidates(f, mode, compressLevel);
            trials.push_back([block, mode, compressLevel, &info, f, sampleData, sampleLen,
                              sampleLines, qnameCandidates]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + f);
                /* Fast mode has one coder for QNAME: skip the affix/qname layout trial. */
                if (mode == PBGZ_MODE_FAST) {
                    info.fields[f] = fixedSelection(CoderType::RANS, sampleLen);
                    info.setQnameUseAffix(0);
                    return;
                }
                if (selectQnameLayout(block, info)) {
                    return;
                }
                if (qnameCandidates.empty()) {
                    info.fields[f].status = FieldStatus::SKIPPED;
                    info.fields[f].sampleLen = sampleLen;
                } else {
                    info.fields[f] = selectCoder(sampleData, sampleLen, sampleLines, qnameCandidates,
                                                 compressLevel);
                }
            });
            continue;
        }

        /* POS is exempt from the raw-text threshold (its varint stream is ~1/4 of the
           column); the POS trial re-checks on MIN_POS_DELTA_SAMPLE. */
        if (buf.size() < MIN_SELECT_SAMPLE && f != (uint32_t)SAM_POS) {
            info.fields[f].status = FieldStatus::SKIPPED;
            info.fields[f].sampleLen = (uint32_t)buf.size();
            continue;
        }

        if (f == (uint32_t)SAM_QUAL) {
            /* QUAL uses its dedicated record-level path (coder_qual/fcv2).  One block's
               QUAL is enough to rank the coders; capping it keeps the serial
               file-level trial short (coder_qcm runs at a few MB/s). */
            /* The whole first block: any smaller or re-spread sample flips the verdict
               for some files (ctvt_5T1 l8 needs the full ~15 MB to pick fcv2; OG38 l8
               needs the plain prefix to pick its coder).  It runs once per file. */
            /* Two-stage, per-file: rank the coders on a cheap 2 MB prefix first.  The
               prefix verdict is only trusted when the top two coders are >=3% apart;
               closer than that the ranking flips with the sample size (OG38 l8: 0.27%
               at 2 MB, fcv2 wins on the block; ctvt_5T1 l8: 2.3% at 2 MB, fcv2 wins on
               the ~15 MB block), so those files pay for the full-block trial once. */
            const uint32_t qualBudget = (uint32_t)block->getDataLen();
            const uint64_t bufSize = buf.size();
            trials.push_back([block, qualBudget, compressLevel, mode, &info, &qualSelectedFcv2,
                              bufSize, qualPriorExpected, samTargetLike]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + SAM_QUAL);
                /* Fast mode uses coder_rans for QUAL; the dedicated QUAL trial only
                   chooses among default-profile coders (qual/fcv2/qcm). */
                if (mode == PBGZ_MODE_FAST) {
                    info.fields[SAM_QUAL] =
                        fixedSelection(CoderType::RANS, (uint32_t)bufSize);
                    qualSelectedFcv2 = false;
                    return;
                }
                std::vector<QualSampleRecord> qualRecs;
                std::vector<uint32_t> qualFreq;
                {
                    PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_QUAL_EXTRACT);
                    extractQualSamples(block, qualRecs, qualFreq, qualBudget, QUAL_TRIAL_MAX);
                }
                {
                    PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_QUAL_SELECT);
                    info.fields[SAM_QUAL] = QualSelector::select(qualRecs, qualFreq, compressLevel,
                                                                 qualPriorExpected, samTargetLike);
                }
                qualSelectedFcv2 = (info.fields[SAM_QUAL].status == FieldStatus::SELECTED &&
                                    info.fields[SAM_QUAL].selectedCoder == CoderType::FCV2);
            });
            continue;
        }

        /* POS has its own trial on the rebuilt delta-varint stream
           (selectPosDeltaCoder), not on raw text. */
        if (f == (uint32_t)SAM_POS) {
            const uint32_t posSampleLen = (uint32_t)fieldBufs[SAM_POS].size();
            trials.push_back([block, compressLevel, mode, posSampleLen, &info, &fieldLines,
                              &posCounts, &posSampleBytes]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + SAM_POS);
                /* Fast mode has no POS candidate trial: the delta stream is coded with rans. */
                if (mode == PBGZ_MODE_FAST) {
                    info.fields[SAM_POS] =
                        fixedSelection(CoderType::RANS, posSampleLen);
                    posSampleBytes = posSampleLen;
                    return;
                }
                std::vector<LineSample> posLines, chrLines;
                uint32_t posTrialLines = BlockFactory::samReadsPerBlockOfLevel(compressLevel);
                /* Trial at block granularity, but cap the trial cost (see POS_TRIAL_MAX_LINES). */
                if (posTrialLines > POS_TRIAL_MAX_LINES) {
                    posTrialLines = POS_TRIAL_MAX_LINES;
                }
                extractPosDeltaSamples(block, posLines, chrLines, posTrialLines);
                if (posLines.size() > fieldLines[SAM_POS].size()) {
                    info.fields[SAM_POS] = selectPosDeltaCoder(posLines, chrLines, &posCounts,
                                                               compressLevel);
                } else {
                    /* Small file: the generic sampler's views already cover the whole block. */
                    info.fields[SAM_POS] = selectPosDeltaCoder(fieldLines[SAM_POS],
                                                               fieldLines[SAM_RNAME], &posCounts,
                                                               compressLevel);
                }
                posSampleBytes = info.fields[SAM_POS].sampleLen;
            });
            continue;
        }

        /* Candidate list captured by value; the trials run after this loop, in parallel. */
        const std::vector<CoderType> trialCandidates = eligibleCandidates(f, mode, compressLevel);

        if (trialCandidates.empty()) {
            info.fields[f].status = FieldStatus::SKIPPED;
            info.fields[f].sampleLen = (uint32_t)buf.size();
            continue;
        }

        const uint8_t* sampleData = (const uint8_t*)buf.data();
        const uint32_t sampleLen = (uint32_t)buf.size();
        const std::vector<LineSample>* sampleLines = &fieldLines[f];
        trials.push_back([&info, f, sampleData, sampleLen, sampleLines, trialCandidates,
                          compressLevel]() {
            PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + f);
            info.fields[f] = selectCoder(sampleData, sampleLen, sampleLines, trialCandidates,
                                         compressLevel);
        });
    }

    runTrialsInParallel(trials);

    /* Record the prior request only; training is deferred to CompressEngine. */
    if (qualSelectedFcv2 && qualPriorExpected) {
        info.setQualPriorRequested(true);
    }

    /* The prior only helps the arith backend; write it only when arith won POS and
       the estimated whole-file varint volume covers the ~512-byte prior. */
    if (info.fields[SAM_POS].status == FieldStatus::SELECTED &&
        info.fields[SAM_POS].selectedCoder == CoderType::ARITH && !posCounts.empty()) {
        uint64_t estimated = 0;
        if (inputTotalBytes > 0 && info.scannedBytes > 0) {
            estimated = (posSampleBytes * inputTotalBytes) / info.scannedBytes;
        } else {
            /* Unknown input size: conservatively assume the sample covers a small share. */
            estimated = posSampleBytes * 16;
        }
        if (estimated >= POS_PRIOR_MIN_ESTIMATED) {
            info.setPosPrior(packPosPriorBlob(posCounts));
            LOG_DEBUG("Preprocess SAM field %u: write POS prior (sample %llu varint bytes, est. total %llu)",
                      (uint32_t)SAM_POS, (unsigned long long)posSampleBytes,
                      (unsigned long long)estimated);
        }
    }

    for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
        LOG_DEBUG("Preprocess SAM field %u: sample=%u, coder=%s, comp=%u (%.2f%%)",
                  f, info.fields[f].sampleLen, coderTypeToMagic(info.fields[f].selectedCoder),
                  info.fields[f].bestCompLen, info.fields[f].ratio() * 100.0);
    }

    info.sampleBytes = (uint32_t)totalSample;
    return 0;
}

int32_t CodecSelector::analyzeBam(RoughIOBlock* block, uint64_t inputTotalBytes,
                                  PreprocessInfo& info, uint8_t compressLevel, uint8_t mode,
                                  Reference* reference,
                                  const std::vector<ChromosomeInfo>* headerChrs)
{
    if (block == nullptr) {
        return -1;
    }
    std::shared_ptr<BamColumns> colsPtr = block->getBamColumns();
    if (colsPtr == nullptr) {
        /* No structured columns: not a BAM column block. */
        return analyze(block, inputTotalBytes, info, compressLevel, mode, reference);
    }
    BamColumns* cols = colsPtr.get();
    if (!cols->columnsBuilt) {
        const size_t off = (size_t)cols->recordStreamOffset;
        const size_t len = (size_t)block->getDataLen();
        if (off > len ||
            bamcol::parseRecordStream(block->getBuffer() + off, len - off, *cols) != 0) {
            cols->clear();
        }
    }

    info.reset(BAM);
    BamSampleInfo sample = computeBamSampleInfo(*cols, (uint64_t)block->getDataLen());
    BamFieldSamples samples;
    info.scannedBytes = extractBamFieldSamples(*cols, sample, mode, trialSampleTarget(), samples);
    const std::vector<std::string>& fieldBufs = samples.fieldBufs;
    const std::vector<std::vector<LineSample>>& fieldLines = samples.fieldLines;

    /* Same pre-trial decisions as analyzeSam, now derived directly from the columns. */
    const bool qualPriorExpected = qualPriorPaysOff(fieldBufs[SAM_QUAL].size(),
                                                    info.scannedBytes, inputTotalBytes);
    const bool bamTargetLike = bamSampleTargetLike(*cols, sample, trialSampleTarget());

    info.fields.resize(SAM_FIELD_COUNT_SELECT);
    uint64_t totalSample = 0;
    std::vector<std::function<void()>> trials;
    std::vector<uint64_t> posCounts;
    uint64_t posSampleBytes = 0;
    bool qualSelectedFcv2 = false;

    for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
        const std::string& buf = fieldBufs[f];
        totalSample += buf.size();

        /* SEQ with a reference is trialled on the BAM-derived match payload. */
        if (f == (uint32_t)SAM_SEQ && reference != nullptr) {
            const uint8_t* sampleData = (const uint8_t*)buf.data();
            const uint32_t sampleLen = (uint32_t)buf.size();
            const std::vector<LineSample>* sampleLines = &fieldLines[f];
            std::vector<CoderType> seqCandidates = eligibleBamCandidates(f, mode, compressLevel);
            trials.push_back([cols, &sample, reference, headerChrs, compressLevel, mode, &info, f,
                              sampleData, sampleLen, sampleLines, seqCandidates]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + f);
                if (selectBamSeqReferenceCoder(*cols, sample.records, reference, compressLevel,
                                               mode, info, headerChrs)) {
                    return;
                }
                if (seqCandidates.empty()) {
                    info.fields[f].status = FieldStatus::SKIPPED;
                    info.fields[f].sampleLen = sampleLen;
                } else {
                    info.fields[f] = selectCoder(sampleData, sampleLen, sampleLines, seqCandidates,
                                                 compressLevel);
                }
            });
            continue;
        }

        /* QNAME uses the same three-layout trial on a QNAME-only sample. */
        if (f == (uint32_t)SAM_QNAME) {
            const uint8_t* sampleData = (const uint8_t*)buf.data();
            const uint32_t sampleLen = (uint32_t)buf.size();
            const std::vector<LineSample>* sampleLines = &fieldLines[f];
            std::vector<CoderType> qnameCandidates = eligibleBamCandidates(f, mode, compressLevel);
            trials.push_back([cols, &sample, mode, compressLevel, &info, f, sampleData, sampleLen,
                              sampleLines, qnameCandidates]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + f);
                if (mode == PBGZ_MODE_FAST) {
                    info.fields[f] = fixedSelection(CoderType::RANS, sampleLen);
                    info.setQnameUseAffix(0);
                    return;
                }
                if (selectBamQnameLayout(*cols, sample.records, info)) {
                    return;
                }
                if (qnameCandidates.empty()) {
                    info.fields[f].status = FieldStatus::SKIPPED;
                    info.fields[f].sampleLen = sampleLen;
                } else {
                    info.fields[f] = selectCoder(sampleData, sampleLen, sampleLines, qnameCandidates,
                                                 compressLevel);
                }
            });
            continue;
        }

        if (buf.size() < MIN_SELECT_SAMPLE && f != (uint32_t)SAM_POS) {
            info.fields[f].status = FieldStatus::SKIPPED;
            info.fields[f].sampleLen = (uint32_t)buf.size();
            continue;
        }

        if (f == (uint32_t)SAM_QUAL) {
            const uint32_t qualSampleBudget = (uint32_t)sample.renderedLen;
            const uint64_t bufSize = buf.size();
            trials.push_back([cols, &sample, qualSampleBudget, compressLevel, mode, &info,
                              &qualSelectedFcv2, bufSize, qualPriorExpected, bamTargetLike]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + SAM_QUAL);
                if (mode == PBGZ_MODE_FAST) {
                    info.fields[SAM_QUAL] =
                        fixedSelection(CoderType::RANS, (uint32_t)bufSize);
                    qualSelectedFcv2 = false;
                    return;
                }
                std::vector<QualSampleRecord> qualRecs;
                std::vector<uint32_t> qualFreq;
                {
                    PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_QUAL_EXTRACT);
                    extractBamInitialQualSamples(*cols, sample, qualSampleBudget, QUAL_TRIAL_MAX,
                                                 qualRecs, qualFreq);
                }
                {
                    PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_QUAL_SELECT);
                    std::vector<CoderType> qualCandidates =
                        bamFieldCandidates(SAM_QUAL, PBGZ_MODE_DEFAULT);
                    const std::vector<CoderType> qualExtra =
                        bamFieldExtremeCandidates(SAM_QUAL, PBGZ_MODE_DEFAULT, compressLevel);
                    qualCandidates.insert(qualCandidates.end(), qualExtra.begin(), qualExtra.end());
                    info.fields[SAM_QUAL] = QualSelector::select(qualRecs, qualFreq, compressLevel,
                                                                 qualCandidates, qualPriorExpected,
                                                                 bamTargetLike);
                }
                qualSelectedFcv2 = (info.fields[SAM_QUAL].status == FieldStatus::SELECTED &&
                                    info.fields[SAM_QUAL].selectedCoder == CoderType::FCV2);
            });
            continue;
        }

        if (f == (uint32_t)SAM_POS) {
            const uint32_t posSampleLen = (uint32_t)fieldBufs[SAM_POS].size();
            const uint32_t sampledPosLines = (uint32_t)fieldLines[SAM_POS].size();
            trials.push_back([cols, &sample, sampledPosLines, compressLevel, mode, posSampleLen,
                              &info, &posCounts, &posSampleBytes]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + SAM_POS);
                if (mode == PBGZ_MODE_FAST) {
                    info.fields[SAM_POS] = fixedSelection(CoderType::RANS, posSampleLen);
                    posSampleBytes = posSampleLen;
                    return;
                }
                uint32_t posTrialLines = BlockFactory::samReadsPerBlockOfLevel(compressLevel);
                if (posTrialLines > POS_TRIAL_MAX_LINES) {
                    posTrialLines = POS_TRIAL_MAX_LINES;
                }
                info.fields[SAM_POS] = selectBamPosDeltaCoder(
                    *cols, sample, sampledPosLines, posTrialLines, &posCounts, compressLevel);
                posSampleBytes = info.fields[SAM_POS].sampleLen;
            });
            continue;
        }

        const std::vector<CoderType> trialCandidates =
            eligibleBamCandidates(f, mode, compressLevel);
        if (trialCandidates.empty()) {
            info.fields[f].status = FieldStatus::SKIPPED;
            info.fields[f].sampleLen = (uint32_t)buf.size();
            continue;
        }
        const uint8_t* sampleData = (const uint8_t*)buf.data();
        const uint32_t sampleLen = (uint32_t)buf.size();
        const std::vector<LineSample>* sampleLines = &fieldLines[f];
        trials.push_back([&info, f, sampleData, sampleLen, sampleLines, trialCandidates,
                          compressLevel]() {
            PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + f);
            info.fields[f] = selectCoder(sampleData, sampleLen, sampleLines, trialCandidates,
                                         compressLevel);
        });
    }

    runTrialsInParallel(trials);

    if (qualSelectedFcv2 && qualPriorExpected) {
        info.setQualPriorRequested(true);
    }

    if (info.fields[SAM_POS].status == FieldStatus::SELECTED &&
        info.fields[SAM_POS].selectedCoder == CoderType::ARITH && !posCounts.empty()) {
        uint64_t estimated = 0;
        if (inputTotalBytes > 0 && info.scannedBytes > 0) {
            estimated = (posSampleBytes * inputTotalBytes) / info.scannedBytes;
        } else {
            estimated = posSampleBytes * 16;
        }
        if (estimated >= POS_PRIOR_MIN_ESTIMATED) {
            info.setPosPrior(packPosPriorBlob(posCounts));
            LOG_DEBUG("Preprocess BAM field %u: write POS prior (sample %llu varint bytes, est. total %llu)",
                      (uint32_t)SAM_POS, (unsigned long long)posSampleBytes,
                      (unsigned long long)estimated);
        }
    }

    for (uint32_t f = 0; f < SAM_FIELD_COUNT_SELECT; ++f) {
        LOG_DEBUG("Preprocess BAM field %u: sample=%u, coder=%s, comp=%u (%.2f%%)",
                  f, info.fields[f].sampleLen, coderTypeToMagic(info.fields[f].selectedCoder),
                  info.fields[f].bestCompLen, info.fields[f].ratio() * 100.0);
    }

    info.sampleBytes = (uint32_t)totalSample;
    return 0;
}

int32_t CodecSelector::analyzeFastq(RoughIOBlock* block, uint64_t inputTotalBytes,
                                    PreprocessInfo& info, uint8_t compressLevel, uint8_t mode)
{
    std::vector<std::string> fieldBufs;
    std::vector<std::vector<LineSample>> fieldLines;
    std::vector<QualSampleRecord> qualRecords;
    std::vector<uint32_t> qualFreq;
    info.scannedBytes = extractFastqFieldSamples(block, fieldBufs, fieldLines, qualRecords,
                                                 qualFreq, trialSampleTarget(), QUAL_PRIOR_TRAIN_MAX);

    /* Same pre-trial prior decision as the SAM side: the prior defines the fcv2 tree. */
    const bool qualPriorExpected = qualPriorPaysOff(fieldBufs[FQ_QUAL].size(),
                                                    info.scannedBytes, inputTotalBytes);

    info.fields.resize(FQ_FIELD_COUNT);
    uint64_t totalSample = 0;
    bool qualSelectedFcv2 = false;

    std::vector<std::function<void()>> trials;

    for (uint32_t f = 0; f < FQ_FIELD_COUNT; ++f) {
        const std::string& buf = fieldBufs[f];
        totalSample += buf.size();

        /* QUAL uses its dedicated record-level path, as on the SAM side; it needs the
           read bases and record length, so it is not trialled as a byte stream. */
        if (f == (uint32_t)FQ_QUAL) {
            const uint64_t bufSize = buf.size();
            if (bufSize < MIN_SELECT_SAMPLE) {
                info.fields[f].status = FieldStatus::SKIPPED;
                info.fields[f].sampleLen = (uint32_t)buf.size();
                continue;
            }
            std::vector<CoderType> qualCandidates = fastqFieldCandidates(FQ_QUAL, mode);
            const std::vector<CoderType> qualExtra =
                fastqFieldExtremeCandidates(FQ_QUAL, mode, compressLevel);
            qualCandidates.insert(qualCandidates.end(), qualExtra.begin(), qualExtra.end());
            if (qualCandidates.empty()) {
                /* The mode's QUAL row lists no coder: nothing to compare, so mark it
                   skipped and let the row default apply. */
                info.fields[f].status = FieldStatus::SKIPPED;
                info.fields[f].sampleLen = (uint32_t)buf.size();
                continue;
            }
            trials.push_back([&qualRecords, &qualFreq, compressLevel, &info, &qualSelectedFcv2,
                              qualCandidates, qualPriorExpected]() {
                PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + FQ_QUAL);
                info.fields[FQ_QUAL] = QualSelector::select(qualRecords, qualFreq, compressLevel,
                                                            qualCandidates, qualPriorExpected, false);
                qualSelectedFcv2 = (info.fields[FQ_QUAL].status == FieldStatus::SELECTED &&
                                    info.fields[FQ_QUAL].selectedCoder == CoderType::FCV2);
            });
            continue;
        }

        if (buf.size() < MIN_SELECT_SAMPLE) {
            info.fields[f].status = FieldStatus::SKIPPED;
            info.fields[f].sampleLen = (uint32_t)buf.size();
            continue;
        }

        const std::vector<CoderType> trialCandidates = eligibleFastqCandidates(f, mode, compressLevel);
        if (trialCandidates.empty()) {
            info.fields[f].status = FieldStatus::SKIPPED;
            info.fields[f].sampleLen = (uint32_t)buf.size();
            continue;
        }

        const uint8_t* sampleData = (const uint8_t*)buf.data();
        const uint32_t sampleLen = (uint32_t)buf.size();
        const std::vector<LineSample>* sampleLines = &fieldLines[f];
        trials.push_back([&info, f, sampleData, sampleLen, sampleLines, trialCandidates,
                          compressLevel]() {
            PBGZ_PROF_SCOPE(pbgzprof::READ_TRIAL_BASE + f);
            info.fields[f] = selectCoder(sampleData, sampleLen, sampleLines, trialCandidates,
                                         compressLevel);
        });
    }

    runTrialsInParallel(trials);

    /* Same QUAL prior trade-off as the SAM side. */
    if (qualSelectedFcv2 && qualPriorExpected) {
        info.setQualPriorRequested(true);
    }

    for (uint32_t f = 0; f < FQ_FIELD_COUNT; ++f) {
        LOG_DEBUG("Preprocess FASTQ field %u: sample=%u, coder=%s, comp=%u (%.2f%%)",
                  f, info.fields[f].sampleLen, coderTypeToMagic(info.fields[f].selectedCoder),
                  info.fields[f].bestCompLen, info.fields[f].ratio() * 100.0);
    }

    info.sampleBytes = (uint32_t)totalSample;
    return 0;
}

int32_t CodecSelector::analyze(RoughIOBlock* block, uint64_t inputTotalBytes, PreprocessInfo& info,
                               uint8_t compressLevel, uint8_t mode, Reference* reference,
                               const std::vector<ChromosomeInfo>* headerChrs)
{
    if (block == nullptr) {
        return -1;
    }
    BlockType type = block->getBlockType();
    if (block->getBamColumns() != nullptr) {
        return analyzeBam(block, inputTotalBytes, info, compressLevel, mode, reference,
                          headerChrs);
    }
    info.reset(type);

    if (BlockUtil::isSAMBlock(type)) {
        return analyzeSam(block, inputTotalBytes, info, compressLevel, mode, reference,
                          headerChrs);
    }
    if (BlockUtil::isFastqBlock(type)) {
        return analyzeFastq(block, inputTotalBytes, info, compressLevel, mode);
    }

    /* Unsupported type: leave info empty; actuators use their defaults. */
    return 0;
}
