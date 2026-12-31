/*
 * bam_actuator.cpp - column-wise BAM compression without SAM text. See bam_actuator.h.
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <algorithm>
#include <array>
#include <cstdlib>
#include <map>
#include <tuple>
#include <unordered_map>
#include "bam_actuator.h"

#include <string.h>

#include "bam_record.h"

#include <string>
#include <string_view>
#include <vector>

#include "coder/coder_fc.h"
#include "coder/coder_arith.h"
#include "coder/coder_json.h"
#include "coder/id_int_model.h"
#include "block_wrapper.h"
#include "compress_engine.h"
#include "pbgz_stat.h"
#include "coder_factory.h"
#include "sam_field_rules.h"
#include "sam_info.h"
#include "genomic_region.h"
#include "pbgz_index.h"
#include "sam_qname_column.h"
#include "sam_seq_payload.h"
#include "seq_consensus.h"
#include "seq_coder_probe.h"
#include "seq_stream_util.h"
#include "log/logger.h"
#include "preprocess_info.h"
#include "profile_stats.h"
#include "utils/checksum.h"

namespace {

/* Value-layout class for aux tags: integer widths share one column (SAM text always
   reports them as 'i'), strings/blobs stay separate because their stream form differs. */
static inline void appendDecimal(std::vector<uint8_t>& out, int64_t v)
{
    char buf[24];
    int n = 0;
    uint64_t u = (v < 0) ? (uint64_t)(-(v + 1)) + 1 : (uint64_t)v;
    if (u == 0) {
        buf[n++] = '0';
    }
    while (u != 0) {
        buf[n++] = (char)('0' + (u % 10));
        u /= 10;
    }
    if (v < 0) {
        buf[n++] = '-';
    }
    while (n > 0) {
        out.push_back((uint8_t)buf[--n]);
    }
}

static inline char bamTagClass(uint8_t type)
{
    switch (type) {
        case 'c': case 'C': case 's': case 'S': case 'i': case 'I': return 'I';
        case 'Z': case 'H': return 'S';
        case 'A': return 'A';
        case 'f': case 'B': return 'B';
        default: return 'X';
    }
}

/* Append v as n little-endian bytes. */
void appendLe(std::vector<uint8_t>& out, uint32_t v, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        out.push_back((uint8_t)((v >> (8 * i)) & 0xff));
    }
}

/* Narrowest BAM integer aux subtype holding v, in signed-first order
   (the historical htslib encoder rule).  Used to recover the exact on-disk
   subtype from the decoded value when every record in a block follows it. */
static inline char canonicalBamIntType(int64_t v)
{
    if (v >= -128 && v <= 127) return 'c';
    if (v >= 0 && v <= 255) return 'C';
    if (v >= -32768 && v <= 32767) return 's';
    if (v >= 0 && v <= 65535) return 'S';
    if (v >= INT32_MIN && v <= INT32_MAX) return 'i';
    return 'I';
}

static inline void appendCanonicalBamInt(std::vector<uint8_t>& out, int64_t v)
{
    const char t = canonicalBamIntType(v);
    out.push_back((uint8_t)t);
    switch (t) {
        case 'c': appendLe(out, (uint32_t)(uint8_t)(int8_t)v, 1); break;
        case 'C': appendLe(out, (uint32_t)(uint8_t)v, 1); break;
        case 's': appendLe(out, (uint32_t)(uint16_t)(int16_t)v, 2); break;
        case 'S': appendLe(out, (uint32_t)(uint16_t)v, 2); break;
        case 'i': appendLe(out, (uint32_t)(int32_t)v, 4); break;
        default:  appendLe(out, (uint32_t)(uint32_t)v, 4); break;
    }
}

/* BAM columns use the SAM field ids, so the -s report has the same rows as the text path. */
uint16_t bamStatObjectId(uint32_t fieldIdx)
{
    switch (fieldIdx) {
        case SAM_QNAME: return StatObjectId::SAM_QNAME;
        case SAM_FLAG: return StatObjectId::SAM_FLAG;
        case SAM_RNAME: return StatObjectId::SAM_RNAME;
        case SAM_POS: return StatObjectId::SAM_POS;
        case SAM_MAPQ: return StatObjectId::SAM_MAPQ;
        case SAM_CIGAR: return StatObjectId::SAM_CIGAR;
        case SAM_RNEXT: return StatObjectId::SAM_RNEXT;
        case SAM_PNEXT: return StatObjectId::SAM_PNEXT;
        case SAM_TLEN: return StatObjectId::SAM_TLEN;
        case SAM_SEQ: return StatObjectId::SAM_SEQ;
        case SAM_QUAL: return StatObjectId::SAM_QUAL;
        case SAM_FIELD_COUNT: return StatObjectId::SAM_OPTION;
        default: return 0;
    }
}

void recordBamFieldStats(PbgzEngine* engine, uint32_t fieldIdx, uint32_t srcLen, uint32_t dstLen)
{
    /* Statistics are only collected for -s; without it this must cost nothing. */
    if (engine == nullptr || !engine->getParameter().showStat) {
        return;
    }
    auto compressEngine = dynamic_cast<CompressEngine*>(engine);
    if (compressEngine == nullptr || compressEngine->getStats() == nullptr) {
        return;
    }
    auto samStat = dynamic_cast<SamStat*>(compressEngine->getStats());
    if (samStat == nullptr) {
        return;
    }
    const uint16_t objectId = bamStatObjectId(fieldIdx);
    if (objectId != 0) {
        samStat->addMetricValue(StatUnitIds::COMPRESSION_RATIO, objectId,
                                StatMetricIds::ORIGINAL_SIZE, srcLen);
        samStat->addMetricValue(StatUnitIds::COMPRESSION_RATIO, objectId,
                                StatMetricIds::COMPRESSED_SIZE, dstLen);
    }
}

/* Accumulate one column's payload hash for the block-level aggregate.  The
   individual hash is not written to the file; keeping only the aggregate is
   what makes this one checksum per block. */
void appendColumnChecksum(std::string& accum, const char* name, const uint8_t* data,
                          size_t size, int64_t encodedLen)
{
    if (encodedLen <= 0) {
        return;
    }
    accum += name;
    accum += ':';
    accum += checksumHex(ChecksumType::FarmHash128, data, size);
    accum += '\n';
}

/* ---------------------------------------------------------------------------
   Column-native decoder for the SAM archive QNAME layouts.
   The encoder is the same one SamActuator uses (sam_qname_column.cpp); this
   decodes its sub-streams straight into per-record names, without rebuilding
   a SAM line.  Layouts: legacy text, numeric, counter, value model, uniform
   range, dictionary, fixed alphabet, constant, and the dedup repeat stream.
   ------------------------------------------------------------------------- */
struct BamQnameSubStream {
    std::string mode;
    uint8_t sep = 0;
    uint32_t padw = 0;

    /* Text and numeric sub-streams keep their coder and its io alive. */
    std::shared_ptr<coder_io> io;
    std::shared_ptr<coder> dec;

    /* numeric/cnt (varint values) and dict (absolute index varints). */
    std::vector<uint8_t> buf;
    uint32_t bufPos = 0;
    uint64_t acc = 0;

    /* intd/intu model, and hexd/dict range-coded state. */
    RangeCoder rc;
    id_int::Model model;
    bool modelActive = false;

    std::vector<std::string> dict;
    id_int::Counter counter;
    uint32_t counterLeft = 0;
    int64_t counterAcc = 0;

    std::string alpha;
    uint32_t minLen = 0;
    uint32_t maxLen = 0;

    std::string constText;
    /* coder_affix_match keeps the previous line as its context; the output must
       not alias it, so alternate between two buffers. */
    std::vector<uint8_t> textBuf[2];
    uint32_t textNext = 0;
};

static bool bamQnameAppendValue(std::string& out, uint64_t v, uint32_t padw)
{
    char tmp[32];
    const int n = (padw > 0 && padw < sizeof(tmp))
                      ? snprintf(tmp, sizeof(tmp), "%0*llu", (int)padw,
                                 (unsigned long long)v)
                      : snprintf(tmp, sizeof(tmp), "%llu", (unsigned long long)v);
    if (n <= 0) {
        return false;
    }
    out.append(tmp, (size_t)n);
    return true;
}

/* "cnt": the counter's deltas expanded into the numeric layout's zigzag varints. */
static bool bamQnameExpandCounter(const uint8_t* payload, uint32_t payloadLen,
                                  const Json::Value& meta, std::vector<uint8_t>& out)
{
    RangeCoder rc;
    rc.input((char*)payload, (char*)(payload + payloadLen));
    rc.StartDecode();
    if (rc.err != 0) {
        return false;
    }
    const uint32_t numValues = meta["numv"].asUInt();
    id_int::Counter counter;
    counter.reset(meta["intw"].asUInt(), meta["intk"].asUInt());
    out.clear();
    out.reserve((size_t)numValues * 5 + 8);
    for (uint32_t k = 0; k < numValues; ++k) {
        const int64_t d = counter.decode(rc);
        if (rc.err != 0) {
            return false;
        }
        const uint64_t mag = (d >= 0) ? (uint64_t)d : (uint64_t)(-d);
        const uint32_t zz = (uint32_t)((d >= 0) ? (mag << 1) : ((mag << 1) | 1u));
        uint8_t tmp[10];
        const uint32_t n = writeVarint(tmp, zz);
        out.insert(out.end(), tmp, tmp + n);
    }
    return true;
}

static bool bamQnameInitStreams(const Json::Value& splitMeta, const uint8_t*& cur,
                                const uint8_t* end, std::vector<BamQnameSubStream>& subs,
                                const std::string& symbols)
{
    const Json::Value& streams = splitMeta["streams"];
    if (!streams.isArray() || streams.size() != symbols.size()) {
        LOG_ERROR("BAM QNAME: %u streams for %zu split symbols",
                  (unsigned)streams.size(), symbols.size());
        return false;
    }
    subs.clear();
    subs.resize(streams.size());
    for (Json::ArrayIndex i = 0; i < streams.size(); ++i) {
        const Json::Value& m = streams[i];
        BamQnameSubStream& s = subs[i];
        s.mode = m.isMember("mode") ? m["mode"].asString() : std::string();
        s.sep = (uint8_t)symbols[i];
        s.padw = m.isMember("padw") ? m["padw"].asUInt() : 0;
        const uint32_t dst = m["dstlen"].asUInt();
        if ((size_t)(end - cur) < dst) {
            LOG_ERROR("BAM QNAME: sub-stream %u truncated", (unsigned)i);
            return false;
        }
        const uint8_t* payload = cur;
        cur += dst;

        if (s.mode == "const") {
            s.constText.assign((const char*)payload, dst);
        } else if (s.mode == "numeric") {
            const uint32_t src = m["srclen"].asUInt();
            s.io = std::make_shared<coder_io>((uint8_t*)payload, (int32_t)dst);
            s.io->meta = m["coder"];
            FieldDecoderArgs args;
            if (m["coder"].isMember("level")) {
                args.level = m["coder"]["level"].asInt();
            }
            s.dec = CoderFactory::makeFieldDecoder(m["coder"]["magic"].asString(),
                                                   s.io.get(), args);
            if (s.dec == nullptr) {
                LOG_ERROR("BAM QNAME: no decoder for numeric sub-stream %u", (unsigned)i);
                return false;
            }
            s.buf.resize((size_t)src + 8);
            const int32_t got = s.dec->decode_line(s.buf.data(), src, UINT8_MAX, false);
            if (got < 0) {
                LOG_ERROR("BAM QNAME: numeric sub-stream %u decode failed", (unsigned)i);
                return false;
            }
            if ((uint32_t)got != src) {
                LOG_ERROR("BAM QNAME: numeric sub-stream %u plaintext %d != srclen %u",
                          (unsigned)i, got, src);
            }
            s.buf.resize((size_t)got);
        } else if (s.mode == "cnt") {
            if (!bamQnameExpandCounter(payload, dst, m, s.buf)) {
                LOG_ERROR("BAM QNAME: counter sub-stream %u decode failed", (unsigned)i);
                return false;
            }
        } else if (s.mode == "intd" || s.mode == "intu") {
            if (s.mode == "intu") {
                s.model.resetUniform(m["intb"].asUInt(), m["intn"].asUInt());
            } else {
                s.model.reset(m["intw"].asUInt(), m["intk"].asUInt());
            }
            s.rc.input((char*)payload, (char*)(payload + dst));
            s.rc.StartDecode();
            if (s.rc.err != 0) {
                return false;
            }
            s.modelActive = true;
        } else if (s.mode == "dict") {
            uint32_t pos = 0;
            uint32_t num = 0;
            if (!readVarint(payload, dst, pos, num) || num < 2 || num > kMaxDictEntries) {
                LOG_ERROR("BAM QNAME: dictionary sub-stream %u has a bad entry count", (unsigned)i);
                return false;
            }
            s.dict.reserve(num);
            for (uint32_t e = 0; e < num; ++e) {
                uint32_t len = 0;
                if (!readVarint(payload, dst, pos, len) || len > dst - pos) {
                    LOG_ERROR("BAM QNAME: dictionary sub-stream %u is truncated", (unsigned)i);
                    return false;
                }
                s.dict.emplace_back((const char*)payload + pos, len);
                pos += len;
            }
            const uint32_t ilen = dst - pos;
            s.rc.input((char*)(payload + pos), (char*)(payload + pos + ilen));
            s.rc.StartDecode();
            if (s.rc.err != 0) {
                return false;
            }
            s.counter.reset(m["intw"].asUInt(), m["intk"].asUInt());
            s.counterLeft = m["numv"].asUInt();
        } else if (s.mode == "sparsed") {
            uint32_t pos = 0;
            uint32_t num = 0;
            if (!readVarint(payload, dst, pos, num) || num < 2 || num > kMaxSparseEntries) {
                LOG_ERROR("BAM QNAME: sparse sub-stream %u has a bad dictionary count", (unsigned)i);
                return false;
            }
            if (s.padw >= 24) {
                return false;
            }
            uint64_t acc = 0;
            s.dict.reserve(num);
            for (uint32_t e = 0; e < num; ++e) {
                uint64_t delta = 0;
                if (!readVarint64(payload, dst, pos, delta) || acc > UINT64_MAX - delta) {
                    LOG_ERROR("BAM QNAME: sparse sub-stream %u has a truncated dictionary", (unsigned)i);
                    return false;
                }
                acc += delta;
                std::string text;
                if (!bamQnameAppendValue(text, acc, s.padw)) {
                    return false;
                }
                text.push_back((char)s.sep);
                s.dict.push_back(std::move(text));
            }
            if (pos > dst || dst - pos < 8) {
                return false;
            }
            const uint32_t intw = m["intw"].asUInt();
            const uint32_t intk = m["intk"].asUInt();
            if (intk != 0 || intw < 1 || intw > 13) {
                return false;
            }
            s.rc.input((char*)(payload + pos), (char*)(payload + dst));
            s.rc.StartDecode();
            if (s.rc.err != 0) {
                return false;
            }
            s.model.reset(intw, intk);
            s.modelActive = true;
        } else if (s.mode == "hexd") {
            s.alpha = m["hexa"].asString();
            s.minLen = m["hexn"].asUInt();
            s.maxLen = m["hexm"].asUInt();
            if (s.alpha.size() < 2 || s.maxLen < s.minLen || s.maxLen > kMaxHexLen) {
                LOG_ERROR("BAM QNAME: fixed-alphabet sub-stream %u has a bad alphabet", (unsigned)i);
                return false;
            }
            s.rc.input((char*)payload, (char*)(payload + dst));
            s.rc.StartDecode();
            if (s.rc.err != 0) {
                return false;
            }
        } else {
            /* Legacy textual layout: coder_affix_match, one line per segment. */
            s.io = std::make_shared<coder_io>((uint8_t*)payload, (int32_t)dst);
            s.io->meta = m["coder"];
            FieldDecoderArgs args;
            if (m["coder"].isMember("level")) {
                args.level = m["coder"]["level"].asInt();
            }
            s.dec = CoderFactory::makeFieldDecoder(m["coder"]["magic"].asString(),
                                                   s.io.get(), args);
            if (s.dec == nullptr) {
                LOG_ERROR("BAM QNAME: no decoder for sub-stream %u", (unsigned)i);
                return false;
            }
            s.textBuf[0].resize(1u << 16);
            s.textBuf[1].resize(1u << 16);
        }
    }
    return true;
}

static bool bamQnameDecodeSegment(BamQnameSubStream& s, std::string& out)
{
    if (s.mode == "const") {
        out += s.constText;
        return true;
    }
    if (s.mode == "numeric" || s.mode == "cnt") {
        uint32_t zz = 0;
        if (!readVarint(s.buf.data(), (uint32_t)s.buf.size(), s.bufPos, zz)) {
            return false;
        }
        const uint32_t mag = zz >> 1;
        s.acc = (zz & 1u) ? (s.acc - mag) : (s.acc + mag);
        if (!bamQnameAppendValue(out, s.acc, s.padw)) {
            return false;
        }
        out.push_back((char)s.sep);
        return true;
    }
    if (s.mode == "sparsed") {
        if (!s.modelActive) {
            return false;
        }
        const uint64_t idx = s.model.decode(s.rc);
        if (s.rc.err != 0 || idx >= s.dict.size()) {
            return false;
        }
        out += s.dict[(size_t)idx];
        return true;
    }
    if (s.mode == "intd" || s.mode == "intu") {
        if (!s.modelActive) {
            return false;
        }
        const uint64_t v = s.model.decode(s.rc);
        if (s.rc.err != 0) {
            return false;
        }
        if (!bamQnameAppendValue(out, v, s.padw)) {
            return false;
        }
        out.push_back((char)s.sep);
        return true;
    }
    if (s.mode == "dict") {
        if (s.counterLeft == 0) {
            return false;
        }
        const int64_t d = s.counter.decode(s.rc);
        if (s.rc.err != 0) {
            return false;
        }
        --s.counterLeft;
        s.counterAcc += d;
        if (s.counterAcc < 0 || (size_t)s.counterAcc >= s.dict.size()) {
            return false;
        }
        out += s.dict[(size_t)s.counterAcc];
        return true;
    }
    if (s.mode == "hexd") {
        uint32_t len = s.minLen;
        if (s.maxLen > len) {
            const uint32_t range = s.maxLen - len + 1;
            const uint32_t v = s.rc.GetFreq(range);
            s.rc.Decode(v, 1);
            len += v;
        }
        if (s.rc.err != 0 || len == 0 || len > 256) {
            return false;
        }
        for (uint32_t c = 0; c < len; ++c) {
            const uint32_t v = s.rc.GetFreq((uint32_t)s.alpha.size());
            s.rc.Decode(v, 1);
            if (s.rc.err != 0 || v >= s.alpha.size()) {
                return false;
            }
            out.push_back(s.alpha[v]);
        }
        out.push_back((char)s.sep);
        return true;
    }
    if (!s.dec) {
        return false;
    }
    if (s.textBuf[0].empty()) {
        s.textBuf[0].resize(1u << 16);
        s.textBuf[1].resize(1u << 16);
    }
    /* The coder's `last` points at the previous call's buffer, so never decode
       into that same buffer. */
    std::vector<uint8_t>& dst = s.textBuf[s.textNext];
    s.textNext ^= 1u;
    const int32_t n = s.dec->decode_line(dst.data(), (uint32_t)dst.size(), s.sep, false);
    if (n < 0 || n > 255) {
        LOG_ERROR("BAM QNAME: text stream produced %d bytes for a name segment", n);
        return false;
    }
    out.append((const char*)dst.data(), (size_t)n);
    return true;
}

static bool bamQnameDecodeColumn(const Json::Value& qmeta, const uint8_t* base,
                                 size_t avail, uint32_t nRec,
                                 std::vector<std::string>& names)
{
    names.clear();
    names.reserve(nRec);
    const uint8_t* cur = base;
    const uint8_t* end = base + avail;
    const bool dedup = qmeta.isMember("qnameDedup") && qmeta["qnameDedup"].asUInt() >= 2;
    const Json::Value& splitMeta = dedup ? qmeta["newnames"] : qmeta;
    const std::string symbols = splitMeta["splitsym"].asString();

    std::vector<BamQnameSubStream> subs;
    if (!bamQnameInitStreams(splitMeta, cur, end, subs, symbols)) {
        return false;
    }

    auto decodeOne = [&](std::string& name) -> bool {
        name.clear();
        for (size_t si = 0; si < subs.size(); ++si) {
            BamQnameSubStream& s = subs[si];
            if (!bamQnameDecodeSegment(s, name)) {
                LOG_ERROR("BAM QNAME: split stream %zu mode=%s sep=%u failed (buf %zu/%u, "
                          "counterLeft=%u, acc=%lld)",
                          si, s.mode.empty() ? "text" : s.mode.c_str(), (unsigned)s.sep,
                          s.bufPos, (unsigned)s.buf.size(), s.counterLeft,
                          (long long)s.counterAcc);
                return false;
            }
        }
        if (!name.empty() && name.back() == '\t') {
            name.pop_back();
        }
        return true;
    };

    if (!dedup) {
        for (uint32_t r = 0; r < nRec; ++r) {
            std::string name;
            if (!decodeOne(name)) {
                LOG_ERROR("BAM QNAME: record %u decode failed", r);
                return false;
            }
            names.push_back(std::move(name));
        }
        return true;
    }

    const Json::Value& dupMeta = qmeta["dup"];
    const uint32_t dupSrc = dupMeta["srclen"].asUInt();
    const uint32_t lines = qmeta["lines"].asUInt();
    const uint32_t reps = dupMeta["reps"].asUInt();
    const uint32_t dupDst = dupMeta["dstlen"].asUInt();
    if (lines != nRec || (uint64_t)lines + (uint64_t)reps * 3 != (uint64_t)dupSrc ||
        (size_t)(end - cur) < dupDst) {
        LOG_ERROR("BAM QNAME: dedup metadata is inconsistent");
        return false;
    }
    std::vector<uint8_t> flagsDists((size_t)dupSrc + 1);
    {
        std::shared_ptr<coder_io> io =
            std::make_shared<coder_io>((uint8_t*)cur, (int32_t)dupDst);
        io->meta = dupMeta;
        FieldDecoderArgs args;
        if (dupMeta["coder"].isMember("level")) {
            args.level = dupMeta["coder"]["level"].asInt();
        }
        std::shared_ptr<coder> dec =
            CoderFactory::makeFieldDecoder(dupMeta["coder"]["magic"].asString(),
                                           io.get(), args);
        if (dec == nullptr) {
            LOG_ERROR("BAM QNAME: no decoder for the dedup stream");
            return false;
        }
        const int32_t got = dec->decode_line(flagsDists.data(), dupSrc, UINT8_MAX, false);
        if (got != (int32_t)dupSrc) {
            LOG_ERROR("BAM QNAME: dedup stream decode failed (%d/%u)", got, dupSrc);
            return false;
        }
    }
    const uint8_t* flags = flagsDists.data();
    const uint8_t* dists = flagsDists.data() + lines;
    uint32_t repPos = 0;
    for (uint32_t r = 0; r < lines; ++r) {
        if (flags[r]) {
            if (repPos >= reps) {
                LOG_ERROR("BAM QNAME: dedup repeat stream exhausted at line %u", r);
                return false;
            }
            const uint32_t k = repPos++;
            const uint32_t dist = (uint32_t)dists[k] |
                                  ((uint32_t)dists[reps + k] << 8) |
                                  ((uint32_t)dists[2 * reps + k] << 16);
            if (dist == 0 || dist > r || names.size() != r) {
                LOG_ERROR("BAM QNAME: dedup distance %u invalid at line %u", dist, r);
                return false;
            }
            names.push_back(names[r - dist]);
        } else {
            std::string name;
            if (!decodeOne(name)) {
                LOG_ERROR("BAM QNAME: new name %u decode failed", r);
                return false;
            }
            names.push_back(std::move(name));
        }
    }
    return true;
}

}  // namespace

namespace {

static const char kBamRefActg4[4] = {'A', 'C', 'T', 'G'};

/* 2-bit base code, in the same A/C/T/G order as kBamRefActg4. */
static inline uint8_t bamActgCode(uint8_t ch) { return (uint8_t)((ch >> 1) & 0x3); }

/* A base the 2-bit path can carry; anything else travels as its ASCII byte. */
static inline bool bamIsActg(uint8_t ch)
{
    return ch == 'A' || ch == 'C' || ch == 'T' || ch == 'G';
}

/* Table form for the per-base reference-diff hot loop: 0..3 is the ACTG base
   code, 0xFF marks a non-ACTG byte that must travel as an exception. */
static const std::array<uint8_t, 256> kBamActgCodeTable = []() {
    std::array<uint8_t, 256> t{};
    t.fill(0xFF);
    t[(uint8_t)'A'] = 0;
    t[(uint8_t)'C'] = 1;
    t[(uint8_t)'T'] = 2;
    t[(uint8_t)'G'] = 3;
    return t;
}();

static inline uint32_t cigLen(uint32_t v) { return v >> 4; }
static inline uint32_t cigOp(uint32_t v) { return v & 0xf; }
static inline void appendDecimalU32(std::string& out, uint32_t v)
{
    char buf[10];
    int n = 0;
    do {
        buf[n++] = (char)('0' + (v % 10u));
        v /= 10u;
    } while (v != 0);
    while (n > 0) {
        out.push_back(buf[--n]);
    }
}

/* coder_fc rejects some very small inputs even above its advertised FC_MIN_LEN
   (fc_encode fails on e.g. 34 bytes); BAM streams use this safer floor. */
static constexpr size_t kBamFcMin = 256;

/* BAM is BGZF-compressed binary data: the same records as SAM text are about half
   the byte size.  Scale BAM input bytes before applying SAM's 8 GiB large-file tier
   in seqDecideCoder so both formats use the same effective data-size threshold. */
static constexpr uint64_t kBamToSamSizeScale = 2;

/* Byte length of one BAM aux value at p, or false when the type/length is bad. */
static bool bamAuxValueLen(const uint8_t* p, const uint8_t* end, uint8_t type, size_t& len)
{
    const size_t avail = (size_t)(end - p);
    size_t n = 0;
    switch (type) {
        case 'A': case 'c': case 'C': n = 1; break;
        case 's': case 'S': n = 2; break;
        case 'i': case 'I': case 'f': n = 4; break;
        case 'Z': case 'H': {
            const uint8_t* z = (const uint8_t*)memchr(p, 0, avail);
            if (z == nullptr) {
                return false;
            }
            len = (size_t)(z - p) + 1;
            return true;
        }
        case 'B': {
            if (avail < 5) {
                return false;
            }
            size_t elem = 0;
            switch (p[0]) {
                case 'c': case 'C': elem = 1; break;
                case 's': case 'S': elem = 2; break;
                case 'i': case 'I': case 'f': elem = 4; break;
                default: return false;
            }
            int32_t count = 0;
            memcpy(&count, p + 1, sizeof(count));
            if (count < 0 || (uint64_t)5 + (uint64_t)count * elem > (uint64_t)avail) {
                return false;
            }
            len = 5 + (size_t)count * elem;
            return true;
        }
        default:
            return false;
    }
    if (n > avail) {
        return false;
    }
    len = n;
    return true;
}

/* Shared by encoder and decoder so the per-record reference decision is symmetric. */
static bool seqRefEligible(uint32_t flag, int32_t refId, int32_t pos,
                           const uint32_t* ops, size_t nOps, int32_t lSeq,
                           int64_t& chrStart, int64_t& refBase,
                           uint32_t& refConsumed)
{
    chrStart = -1;
    refBase = -1;
    refConsumed = 0;
    if (refId < 0 || (flag & 0x4u) || pos < 0 || nOps == 0)
        return false;
    const int64_t start = SamInfo::getInstance().getPositionByIndex((uint32_t)refId);
    if (start < 0)
        return false;
    int64_t readLen = 0;
    int64_t rc = 0;
    for (size_t i = 0; i < nOps; ++i) {
        const uint32_t op = cigOp(ops[i]);
        const uint32_t n = cigLen(ops[i]);
        switch (op) {
        case 0: case 7: case 8: readLen += n; rc += n; break; /* M = X */
        case 1: case 4:         readLen += n; break;         /* I S */
        case 2: case 3:         rc += n; break;              /* D N */
        default: break;
        }
    }
    if (readLen != (int64_t)lSeq)
        return false;
    chrStart = start;
    refBase = start + pos;
    if (refBase < 0)
        return false;
    refConsumed = (uint32_t)rc;
    return true;
}

}  // namespace

/* Reference bases consumed by a record's CIGAR (M/=/X/D/N). */
static uint32_t bamCigRefSpan(const uint32_t* ops, size_t n)
{
    uint32_t s = 0;
    for (size_t i = 0; i < n; ++i) {
        const uint32_t op = cigOp(ops[i]);
        const uint32_t l = cigLen(ops[i]);
        switch (op) {
        case 0: case 7: case 8: case 2: case 3:
            s += l;
            break;
        default:
            break;
        }
    }
    return s;
}

/* Whether TLEN can be inferred, applying the shared rule (samTemplateLen); mateSpan = 0 when the mate is not in this block. */
static int32_t bamTlenCompute(int64_t flag, int64_t refId, int64_t pos,
                              int64_t nextRefId, int64_t nextPos,
                              uint32_t selfSpan, uint32_t mateSpan, bool minusOne)
{
    if (!(flag & 0x1) || (flag & 0x4) || (flag & 0x8))
        return 0;
    if (refId < 0 || pos < 0 || nextPos < 0)
        return 0;
    if (nextRefId != refId)
        return 0;   /* a mate on another reference has no template length */
    return samTemplateLen(pos, nextPos, selfSpan, mateSpan, minusOne);
}

static inline int varintLenU(uint64_t v)
{
    int n = 1;
    while (v >= 0x80) { v >>= 7; ++n; }
    return n;
}

BamCodecActuator::BamCodecActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine,
                                   Reference* pRef)
    : AlignmentCodecActuator(inPtr, outPtr, engine, pRef, /*bamConfig=*/true), cols(nullptr)
{
}

void BamCodecActuator::putUvarint(std::vector<uint8_t>& out, uint64_t v)
{
    while (v >= 0x80) {
        out.push_back((uint8_t)(v | 0x80));
        v >>= 7;
    }
    out.push_back((uint8_t)v);
}

void BamCodecActuator::putSvarint(std::vector<uint8_t>& out, int64_t v)
{
    const uint64_t zz = (v < 0) ? (~((uint64_t)v) << 1) | 1u : ((uint64_t)v << 1);
    putUvarint(out, zz);
}

int32_t BamCodecActuator::encodeColumnFromBytes(uint32_t fieldIdx, const uint8_t* data, size_t size,
                                                const std::vector<uint8_t>& bytes,
                                                const Json::Value& coderMeta,
                                                Json::Value& streamMeta, const char* name,
                                                const char* mode, uint32_t statFieldIdx)
{
    if (size == 0) {
        return 0;
    }
    if (bytes.size() > (size_t)outBlockPtr->getRemain()) {
        LOG_ERROR("BAM column %s: encode overflow", name);
        return -1;
    }
    const size_t at = (size_t)outBlockPtr->getDataLen();
    memcpy(outBlockPtr->getBuffer() + at, bytes.data(), bytes.size());
    outBlockPtr->setDataLen((int64_t)(at + bytes.size()));

    Json::Value m;
    m["name"] = name;
    m["mode"] = mode;
    m["srclen"] = (Json::Value::UInt)size;
    m["dstlen"] = (Json::Value::UInt)bytes.size();
    m["coder"] = coderMeta;
    appendColumnChecksum(columnChecksums_, name, data, size, (int64_t)bytes.size());
    streamMeta.append(m);
    if (!suppressFieldStats_) {
        recordBamFieldStats(pbgzEngine, (statFieldIdx == UINT32_MAX) ? fieldIdx : statFieldIdx,
                            (uint32_t)size, (uint32_t)bytes.size());
    }
    return (int32_t)bytes.size();
}

int32_t BamCodecActuator::encodeColumn(uint32_t fieldIdx, CoderType fallback, const uint8_t* data,
                                       size_t size, Json::Value& streamMeta, const char* name,
                                       const char* mode, uint32_t statFieldIdx)
{
    if (size == 0) {
        return 0;
    }
    std::shared_ptr<coder_io> io = makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), name);
    std::shared_ptr<coder> coder;
    if (compressMode() == PBGZ_MODE_DEFAULT) {
        /* Honour the trial verdict, then fall back for coder_fc's whole-block
           size window (small columns cannot use it). */
        CoderType picked = pickedCoder(fieldIdx, CoderType::BWT_CM, PBGZ_MODE_DEFAULT);
        if (picked == CoderType::FC && (size <= kBamFcMin || size >= FC_MAX_LEN)) {
            picked = CoderType::BWT_CM;
        }
        if (fieldIdx == SAM_TLEN) {
            /* The SAM path writes TLEN exceptions at the coder's default level. */
            coder = CoderFactory::makeEncoder(picked, io.get());
        } else {
            coder = makeEncoderOfType(picked, io.get(), false, CoderType::BWT_CM);
        }
    } else {
        coder = makeBamFieldEncoder(fieldIdx, fallback, io.get(), false);
    }
    coder->encode_line(data, (uint32_t)size);
    coder->encode_flush();
    if (io->err != coder_io::IO_OK) {
        LOG_ERROR("BAM column %s: encode overflow", name);
        return -1;
    }
    outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);

    Json::Value m;
    m["name"] = name;
    m["mode"] = mode;
    m["srclen"] = (Json::Value::UInt)size;
    m["dstlen"] = (Json::Value::UInt)io->data_len;
    m["coder"] = io->meta;
    appendColumnChecksum(columnChecksums_, name, data, size, io->data_len);
    streamMeta.append(m);
    if (!suppressFieldStats_) {
        recordBamFieldStats(pbgzEngine, (statFieldIdx == UINT32_MAX) ? fieldIdx : statFieldIdx,
                            (uint32_t)size, (uint32_t)io->data_len);
    }
    return (int32_t)io->data_len;
}


class BamTagEncoder;

class BamTagEncoder {
public:
    explicit BamTagEncoder(BamCodecActuator& owner) : owner_(owner), cols(owner.cols) {}

    int32_t encode(Json::Value& streamMeta) {
        streamMeta_ = &streamMeta;
        PreprocessInfo* seedPre =
            (owner_.pbgzEngine != nullptr) ? owner_.pbgzEngine->getPreprocessInfoMut() : nullptr;
        const int64_t rawBid = (owner_.inBlockPtr != nullptr)
                                   ? owner_.inBlockPtr->getBlockId()
                                   : -1;
        const uint32_t seedBid = (rawBid >= 0) ? (uint32_t)rawBid : UINT32_MAX;
        struct SeedGuard {
            PreprocessInfo* pre;
            uint32_t bid;
            ~SeedGuard()
            {
                if (pre == nullptr) {
                    return;
                }
                if (bid == 1) {
                    pre->markTagPlanSeeded();
                    pre->publishTagTextSkip(0);
                }
                if (bid >= 1 && bid <= 64) {
                    pre->markTagLayoutWarmupDone(bid);
                }
            }
        } seedGuard{seedPre, seedBid};

        if (owner_.compressMode() != PBGZ_MODE_DEFAULT || cols->tags.empty()) {
            return encodeRawTags(streamMeta);
        }
        detectDerivedTags();
        initLayoutTables();
        if (parseRecords() != 0) {
            return lastParseResult_;
        }
        const auto tagEncT0 = pbgzprof::nowOrZero();
        if (encodeIdStreams() != 0) return -1;
        if (tagPre != nullptr && tagBlockId > 1 && wantPerTag) {
            tagPre->waitTagPlanSeeded();
        }
        int32_t rc = encodePerTagColumns();
        if (rc != 0) return rc;
        if (tagPre != nullptr && tagBlockId == 1) {
            tagPre->markTagPlanSeeded();
        }
        rc = encodeDerivedColumns();
        if (rc != 0) return rc;
        rc = encodeCombinedColumns();
        if (rc != 0) return rc;
        if (tagPre != nullptr && tagBlockId == 1) {
            tagPre->publishTagTextSkip(0);
        }
        decideCombinedLayout();
        if (tagPre != nullptr && tagBlockId >= 1 && tagBlockId <= 64) {
            tagPre->markTagLayoutWarmupDone(tagBlockId);
        }
        pbgzprof::addSince(pbgzprof::TAG_ENCODE, tagEncT0);
        return commitTagColumns();
    }

private:
    struct SeqEntry {
        uint8_t tag[2];
        uint8_t type;
    };
    struct TagCol {
        std::vector<uint8_t> typed;
        std::vector<uint8_t> text;
        std::vector<uint8_t> dvarint;
        int64_t prev = 0;
        bool textOk = true;
    };
    struct DerivedCol {
        std::vector<uint8_t> flags;
        std::string exc;
    };
    struct EncTag {
        std::string key;
        std::vector<uint8_t> bytes;
        std::vector<uint8_t> plain;
        Json::Value coder;
        uint32_t src = 0;
        uint32_t dst = 0;
        std::string mode;
    };
    struct EncDerived {
        std::string key;
        std::vector<uint8_t> plain;
        std::vector<uint8_t> bytes;
        Json::Value coder;
        uint32_t dst = 0;
        uint32_t nvalues = 0;
    };

    int32_t rawFallback() { return encodeRawTags(*streamMeta_); }

    int32_t encodeRawTags(Json::Value& streamMeta) {
        std::vector<uint8_t> tagLenStream;
        tagLenStream.reserve(cols->tagsLen.size() * 2);
        for (size_t i = 0; i < cols->tagsLen.size(); ++i) {
            owner_.putUvarint(tagLenStream, cols->tagsLen[i]);
        }
        if (owner_.encodeColumn(SAM_FIELD_COUNT, CoderType::BWT_CM, tagLenStream.data(),
                         tagLenStream.size(), streamMeta, "TAGS_N", "varint") < 0) {
            return -1;
        }
        return owner_.encodeColumn(SAM_FIELD_COUNT, CoderType::BWT_CM, cols->tags.data(),
                            cols->tags.size(), streamMeta, "TAGS", "bytes");
        return 0;
    }

    void detectDerivedTags() {
        deriveActive = false;
        if (!(owner_.referenceUsableForSeq() && owner_.pRefeGene != nullptr)) {
            return;
        }
        size_t scan = 0;
        for (uint32_t r = 0; r < cols->nRecords && !deriveActive; ++r) {
            const uint8_t* p = cols->tags.data() + scan;
            const uint8_t* end = p + cols->tagsLen[r];
            scan += cols->tagsLen[r];
            while (p < end) {
                if ((size_t)(end - p) < 3) {
                    break;
                }
                const uint8_t type = p[2];
                size_t vlen = 0;
                if (!bamAuxValueLen(p + 3, end, type, vlen)) {
                    break;
                }
                if ((p[0] == 'M' && p[1] == 'D' && type == 'Z') ||
                    (p[0] == 'N' && p[1] == 'M' &&
                     (type == 'c' || type == 'C' || type == 's' || type == 'S' ||
                      type == 'i' || type == 'I'))) {
                    deriveActive = true;
                    break;
                }
                p += 3 + vlen;
            }
        }
    }

    void initLayoutTables() {
        seqMap.clear(); seqs.clear(); typeMap.clear(); typeSeqs.clear();
        recSeqIds.clear(); recTypeIds.clear(); seqTypeCounts.clear();
        seqIdxLines.clear();
        seqDefs.clear();
        lastSeqKey.clear(); lastSeqId = UINT32_MAX;
        lastTypeKey.clear(); lastTypeId = UINT32_MAX;
        canonicalTypes = true;
        sidx.clear(); tidxs.clear(); tagCols.clear(); derivedCols.clear();
        combTyped.clear(); combText.clear(); combTextOk = true;
        derivedMd.clear(); derivedNm = 0; derivedScratch.clear(); derivedOps.clear();
        recSeqOff = 0; recCigOff = 0;
        key.clear(); typeKey.clear();
        hasIntTag = false;
        hasDerivedMd = false;
        hasDerivedNm = false;
        skipTextOnIntTag = false;
        omitCombinedText = false;
        tagPre = (owner_.pbgzEngine != nullptr) ? owner_.pbgzEngine->getPreprocessInfoMut() : nullptr;
        tagBlockId = (uint32_t)owner_.inBlockPtr->getBlockId();
        if (tagPre != nullptr && deriveActive && tagBlockId > 64) {
            tagPre->waitTagLayoutWarmup();
        }
        earlyLayout = (tagPre != nullptr) ? tagPre->tagLayout.load(std::memory_order_relaxed) : -1;
        if (tagPre != nullptr && tagBlockId > 1) {
            int32_t verdict = -1;
            if (tagPre->tryGetTagTextSkip(verdict) && verdict == 1) {
                skipTextOnIntTag = true;
            }
        }
        constexpr uint32_t kWarm = 64;
        decideLayout = (tagBlockId >= 1 && tagBlockId <= kWarm);
        if (!deriveActive) {
            /* Same as SAM opt_strip: one combined values stream when no
               MD/NM-derived per-tag layout is in play. */
            wantPerTag = false;
            wantCombined = true;
        } else {
            wantPerTag = decideLayout || earlyLayout == 1;
            wantCombined = decideLayout || earlyLayout == 0;
        }
        buildCombinedData = wantCombined;
        if (wantCombined) {
            combTyped.reserve(cols->tags.size());
        }
        sidx.reserve(cols->nRecords * 2);
    }

    int32_t parseTagEntries(uint32_t r) {
        while (p < end) {
            if ((size_t)(end - p) < 3) {
                return rawFallback();
            }
            const uint8_t type = p[2];
            size_t vlen = 0;
            if (!bamAuxValueLen(p + 3, end, type, vlen)) {
                return rawFallback();
            }
            /* SAM text reports every BAM integer subtype as 'i'.  Use that canonical
               type for the tag-sequence table so the index ids match SAM's opt_strip
               layout; the exact BAM storage subtype travels in opttypes/TAGS_TIDX
               unless every value follows the canonical width rule. */
            const bool integerType = (type == 'c' || type == 'C' || type == 's' ||
                                      type == 'S' || type == 'i' || type == 'I');
            const char seqType = integerType ? 'i' : (char)type;
            auto noteIntType = [&](int64_t v) {
                if (canonicalTypes && canonicalBamIntType(v) != (char)type) {
                    canonicalTypes = false;
                }
            };
            key.append((const char*)p, 2);
            key.push_back(seqType);
            typeKey.push_back((char)type);

            const bool isMdTag = (type == 'Z' && p[0] == 'M' && p[1] == 'D');
            const bool isNmTag =
                ((type == 'c' || type == 'C' || type == 's' || type == 'S' ||
                  type == 'i' || type == 'I') &&
                 p[0] == 'N' && p[1] == 'M');
            if (deriveActive && (isMdTag || isNmTag)) {
                if (isMdTag) {
                    hasDerivedMd = true;
                } else {
                    hasDerivedNm = true;
                }
                if (!derivedTried) {
                    derivedTried = true;
                    if (recRefId >= 0 && recLen > 0 && recNOps > 0) {
                        const int64_t chrStart =
                            SamInfo::getInstance().getPositionByIndex((uint16_t)recRefId);
                        if (chrStart >= 0) {
                            static const char kOpChars[] = "MIDNSHP=X";
                            derivedOps.clear();
                            derivedOps.reserve(recNOps);
                            bool opsOk = true;
                            for (uint32_t oi = 0; oi < recNOps; ++oi) {
                                const uint32_t op = cols->cigar[recCigOff + oi];
                                const uint32_t code = cigOp(op);
                                if (code > 8) {
                                    opsOk = false;
                                    break;
                                }
                                derivedOps.push_back({kOpChars[code], cigLen(op)});
                            }
                            if (opsOk && !derivedOps.empty()) {
                                derivedOk = deriveMdNm(
                                    owner_.pRefeGene, chrStart, (uint64_t)(cols->pos[r] + 1),
                                    cols->flag[r], derivedOps, recSeq, recLen,
                                    derivedScratch, derivedMd, derivedNm);
                            }
                        }
                    }
                }
                bool match = false;
                std::string stored;
                if (isMdTag) {
                    stored.assign((const char*)p + 3, vlen - 1);
                    match = derivedOk && stored == derivedMd;
                } else {
                    int64_t v = 0;
                    switch (type) {
                        case 'c': { int8_t x = 0; memcpy(&x, p + 3, 1); v = x; break; }
                        case 'C': { uint8_t x = 0; memcpy(&x, p + 3, 1); v = x; break; }
                        case 's': { int16_t x = 0; memcpy(&x, p + 3, 2); v = x; break; }
                        case 'S': { uint16_t x = 0; memcpy(&x, p + 3, 2); v = x; break; }
                        case 'i': { int32_t x = 0; memcpy(&x, p + 3, 4); v = x; break; }
                        default:  { uint32_t x = 0; memcpy(&x, p + 3, 4); v = (int64_t)x; break; }
                    }
                    noteIntType(v);
                    stored = std::to_string((long long)v);
                    match = derivedOk && stored == std::to_string((long long)derivedNm);
                }
                DerivedCol& dc = derivedCols[std::string((const char*)p, 3)];
                dc.flags.push_back(match ? 0 : 1);
                if (!match) {
                    dc.exc += stored;
                    dc.exc.push_back('\n');
                }
            } else if (!wantPerTag && buildCombinedData) {
                /* Combined-only layout: append directly to the combined typed/text
                   streams.  The per-tag map and its per-record vector copies are
                   only needed when the per-tag layout is actually trialled. */
                if (integerType) {
                    hasIntTag = true;
                    if (skipTextOnIntTag) {
                        omitCombinedText = true;
                    }
                }
                switch (type) {
                    case 'c': {
                        int8_t v = 0;
                        memcpy(&v, p + 3, 1);
                        noteIntType(v);
                        owner_.putSvarint(combTyped, (int64_t)v);
                        if (!omitCombinedText && combTextOk) {
                            appendDecimal(combText, (int64_t)v);
                        }
                        break;
                    }
                    case 'C': {
                        const uint8_t v = p[3];
                        noteIntType(v);
                        owner_.putUvarint(combTyped, v);
                        if (!omitCombinedText && combTextOk) {
                            appendDecimal(combText, (int64_t)v);
                        }
                        break;
                    }
                    case 's': {
                        int16_t v = 0;
                        memcpy(&v, p + 3, 2);
                        noteIntType(v);
                        owner_.putSvarint(combTyped, (int64_t)v);
                        if (!omitCombinedText && combTextOk) {
                            appendDecimal(combText, (int64_t)v);
                        }
                        break;
                    }
                    case 'S': {
                        uint16_t v = 0;
                        memcpy(&v, p + 3, 2);
                        noteIntType(v);
                        owner_.putUvarint(combTyped, v);
                        if (!omitCombinedText && combTextOk) {
                            appendDecimal(combText, (int64_t)v);
                        }
                        break;
                    }
                    case 'i': {
                        int32_t v = 0;
                        memcpy(&v, p + 3, 4);
                        noteIntType(v);
                        owner_.putSvarint(combTyped, (int64_t)v);
                        if (!omitCombinedText && combTextOk) {
                            appendDecimal(combText, (int64_t)v);
                        }
                        break;
                    }
                    case 'I': {
                        uint32_t v = 0;
                        memcpy(&v, p + 3, 4);
                        noteIntType((int64_t)v);
                        owner_.putUvarint(combTyped, v);
                        if (!omitCombinedText && combTextOk) {
                            appendDecimal(combText, (int64_t)v);
                        }
                        break;
                    }
                    case 'A':
                        combTyped.push_back(p[3]);
                        if (!omitCombinedText && combTextOk) {
                            if (p[3] == '\t' || p[3] == '\n') {
                                combTextOk = false;
                            } else {
                                combText.push_back(p[3]);
                            }
                        }
                        break;
                    case 'Z': case 'H': {
                        const size_t vn = (vlen > 0 && p[3 + vlen - 1] == 0) ? vlen - 1 : vlen;
                        owner_.putUvarint(combTyped, vn);
                        combTyped.insert(combTyped.end(), p + 3, p + 3 + vn);
                        if (!omitCombinedText && combTextOk) {
                            const uint8_t* vs = p + 3;
                            const size_t tn = vlen - 1;
                            if (memchr(vs, '\t', tn) != nullptr ||
                                memchr(vs, '\n', tn) != nullptr) {
                                LOG_DEBUG("TEXTFAIL tag=%c%c type=%c tab", p[0], p[1], (char)type);
                                combTextOk = false;
                            } else {
                                combText.insert(combText.end(), vs, vs + tn);
                            }
                        }
                        break;
                    }
                    case 'f': case 'B':
                        owner_.putUvarint(combTyped, vlen);
                        combTyped.insert(combTyped.end(), p + 3, p + 3 + vlen);
                        if (!omitCombinedText && combTextOk) {
                            LOG_DEBUG("TEXTFAIL tag=%c%c type=%c", p[0], p[1], (char)type);
                        }
                        combTextOk = false;
                        break;
                    default:
                        return rawFallback();
                }
                if (!omitCombinedText && combTextOk) {
                    combText.push_back('\n');
                }
            } else {
                const uint32_t colKey = ((uint32_t)p[0] << 16) | ((uint32_t)p[1] << 8) | p[2];
                TagCol& col = tagCols[colKey];
                if (type == 'c' || type == 'C' || type == 's' || type == 'S' ||
                    type == 'i' || type == 'I') {
                    hasIntTag = true;
                }
                const size_t t0 = col.typed.size();
                const size_t x0 = col.text.size();
                switch (type) {
                    case 'c': {
                        int8_t v = 0;
                        memcpy(&v, p + 3, 1);
                        noteIntType(v);
                        owner_.putSvarint(col.typed, (int64_t)v);
                        if (wantPerTag) {
                            owner_.putSvarint(col.dvarint, (int64_t)v - col.prev);
                            col.prev = (int64_t)v;
                        }
                        if (col.textOk) {
                            appendDecimal(col.text, (int64_t)v);
                        }
                        break;
                    }
                    case 'C': {
                        const uint8_t v = p[3];
                        noteIntType(v);
                        owner_.putUvarint(col.typed, v);
                        if (wantPerTag) {
                            owner_.putSvarint(col.dvarint, (int64_t)v - col.prev);
                            col.prev = (int64_t)v;
                        }
                        if (col.textOk) {
                            appendDecimal(col.text, (int64_t)v);
                        }
                        break;
                    }
                    case 's': {
                        int16_t v = 0;
                        memcpy(&v, p + 3, 2);
                        noteIntType(v);
                        owner_.putSvarint(col.typed, (int64_t)v);
                        if (wantPerTag) {
                            owner_.putSvarint(col.dvarint, (int64_t)v - col.prev);
                            col.prev = (int64_t)v;
                        }
                        if (col.textOk) {
                            appendDecimal(col.text, (int64_t)v);
                        }
                        break;
                    }
                    case 'S': {
                        uint16_t v = 0;
                        memcpy(&v, p + 3, 2);
                        noteIntType(v);
                        owner_.putUvarint(col.typed, v);
                        if (wantPerTag) {
                            owner_.putSvarint(col.dvarint, (int64_t)v - col.prev);
                            col.prev = (int64_t)v;
                        }
                        if (col.textOk) {
                            appendDecimal(col.text, (int64_t)v);
                        }
                        break;
                    }
                    case 'i': {
                        int32_t v = 0;
                        memcpy(&v, p + 3, 4);
                        noteIntType(v);
                        owner_.putSvarint(col.typed, (int64_t)v);
                        if (wantPerTag) {
                            owner_.putSvarint(col.dvarint, (int64_t)v - col.prev);
                            col.prev = (int64_t)v;
                        }
                        if (col.textOk) {
                            appendDecimal(col.text, (int64_t)v);
                        }
                        break;
                    }
                    case 'I': {
                        uint32_t v = 0;
                        memcpy(&v, p + 3, 4);
                        noteIntType((int64_t)v);
                        owner_.putUvarint(col.typed, v);
                        if (wantPerTag) {
                            owner_.putSvarint(col.dvarint, (int64_t)v - col.prev);
                            col.prev = (int64_t)v;
                        }
                        if (col.textOk) {
                            appendDecimal(col.text, (int64_t)v);
                        }
                        break;
                    }
                    case 'A':
                        col.typed.push_back(p[3]);
                        if (col.textOk) {
                            /* A tab/newline in the value is a text-mode delimiter. */
                            if (p[3] == '\t' || p[3] == '\n') {
                                col.textOk = false;
                            } else {
                                col.text.push_back(p[3]);
                            }
                        }
                        break;
                    case 'Z': case 'H': {
                        const size_t vn = (vlen > 0 && p[3 + vlen - 1] == 0) ? vlen - 1 : vlen;
                        owner_.putUvarint(col.typed, vn);
                        col.typed.insert(col.typed.end(), p + 3, p + 3 + vn);
                        if (col.textOk) {
                            /* SAM text has no trailing NUL. */
                            const uint8_t* vs = p + 3;
                            const size_t vn = vlen - 1;
                            if (memchr(vs, '\t', vn) != nullptr ||
                                memchr(vs, '\n', vn) != nullptr) {
                                if (col.textOk) {
                                    LOG_DEBUG("TEXTFAIL tag=%c%c type=%c tab", p[0], p[1], (char)type);
                                }
                                col.textOk = false;
                            } else {
                                col.text.insert(col.text.end(), vs, vs + vn);
                            }
                        }
                        break;
                    }
                    case 'f': case 'B':
                        owner_.putUvarint(col.typed, vlen);
                        col.typed.insert(col.typed.end(), p + 3, p + 3 + vlen);
                        if (col.textOk) {
                            LOG_DEBUG("TEXTFAIL tag=%c%c type=%c", p[0], p[1], (char)type);
                        }
                        col.textOk = false;
                        break;
                    default:
                        return rawFallback();
                }
                if (col.textOk) {
                    col.text.push_back('\n');
                }
                if (buildCombinedData) {
                    combTyped.insert(combTyped.end(), col.typed.begin() + t0, col.typed.end());
                    combText.insert(combText.end(), col.text.begin() + x0, col.text.end());
                    combTextOk = combTextOk && col.textOk;
                }
            }
            p += 3 + vlen;
        }
        return 0;
    }

    int32_t parseRecords() {
        const auto tagParseT0 = pbgzprof::nowOrZero();
        size_t off = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            p = cols->tags.data() + off;
            end = p + cols->tagsLen[r];
            const uint8_t* recTagsBegin = p;
            off += cols->tagsLen[r];
            key.clear();
            typeKey.clear();
            entries.clear();
            recRefId = cols->refId[r];
            recLen = (uint32_t)(cols->lSeq[r] > 0 ? cols->lSeq[r] : 0);
            recNOps = cols->cigarLen[r];
            recSeq = cols->seq.data() + recSeqOff;
            derivedTried = false;
            derivedOk = false;
            int32_t rc = parseTagEntries(r);
            if (rc != 0) {
                lastParseResult_ = rc;
                return rc;
            }
        if (recTagsBegin == end && combTextOk && !deriveActive) {
            combText.push_back('\n');
        }
        recSeqOff += recLen;
        recCigOff += recNOps;

        uint32_t id;
        if (lastSeqId != UINT32_MAX && key == lastSeqKey) {
            id = lastSeqId;
        } else {
            auto it = seqMap.find(key);
            if (it == seqMap.end()) {
                if (seqs.size() >= 4096) {
                    return rawFallback();
                }
                id = (uint32_t)seqs.size();
                seqMap.emplace(key, id);
                /* Build the sequence entry list only for a newly seen tag
                   sequence, not for every record. */
                const uint8_t* q = recTagsBegin;
                while (q < end) {
                    const uint8_t type = q[2];
                    size_t vlen = 0;
                    if (!bamAuxValueLen(q + 3, end, type, vlen)) {
                        return rawFallback();
                    }
                    const bool integerType = (type == 'c' || type == 'C' || type == 's' ||
                                              type == 'S' || type == 'i' || type == 'I');
                    const char seqType = integerType ? 'i' : (char)type;
                    entries.push_back(SeqEntry{{q[0], q[1]}, (uint8_t)seqType});
                    q += 3 + vlen;
                }
                seqs.push_back(std::move(entries));
                char idxBuf[16];
                const int idxLen = snprintf(idxBuf, sizeof(idxBuf), "%d\n", (int)id);
                seqIdxLines.emplace_back(idxBuf, idxLen > 0 ? (size_t)idxLen : 0);
            } else {
                id = it->second;
            }
            lastSeqKey = key;
            lastSeqId = id;
        }
        {
            /* Same index representation as the SAM opt_strip encoder: one decimal
               sequence id per line.  BWT_CM compresses this much better than the
               varint form even though the raw text is longer. */
            const std::string& idxText = seqIdxLines[id];
            sidx.insert(sidx.end(), idxText.begin(), idxText.end());
        }
        uint32_t tid;
        if (lastTypeId != UINT32_MAX && typeKey == lastTypeKey) {
            tid = lastTypeId;
        } else {
            auto tit = typeMap.find(typeKey);
            if (tit == typeMap.end()) {
                tid = (uint32_t)typeSeqs.size();
                typeMap.emplace(typeKey, tid);
                typeSeqs.push_back(typeKey);
            } else {
                tid = tit->second;
            }
            lastTypeKey = typeKey;
            lastTypeId = tid;
        }
        recSeqIds.push_back(id);
        recTypeIds.push_back(tid);
        ++seqTypeCounts[((uint64_t)id << 32) | (uint64_t)tid];
        }
        pbgzprof::addSince(pbgzprof::TAG_PARSE, tagParseT0);
        lastParseResult_ = 0;
        return 0;
    }

    uint32_t encodeBlob(const std::vector<uint8_t>& blob, CoderType type,
                        std::vector<uint8_t>& out, Json::Value& coderMeta) {
        if (blob.empty()) {
            return 0;
        }
        struct TagBlobScratch {
            std::vector<uint8_t> buf;
        };
        static thread_local TagBlobScratch tls;
        const size_t cap = blob.size() * 2 + (1u << 20);
        if (tls.buf.size() < cap) {
            tls.buf.resize(cap);
        }
        std::shared_ptr<coder_io> io =
            std::make_shared<coder_io>(tls.buf.data(), (int32_t)tls.buf.size(), &owner_.ioErrSink, "OPTION");
        std::shared_ptr<coder> c = CoderFactory::makeBamProfileEncoder(
            SAM_FIELD_COUNT, owner_.compressMode(), io.get(), type, false, /*level=*/0);
        if (c == nullptr) {
            return 0;
        }
        c->encode_line(blob.data(), (uint32_t)blob.size());
        c->encode_flush();
        if (io->err != coder_io::IO_OK) {
            return 0;
        }
        out.assign(tls.buf.data(), tls.buf.data() + io->data_len);
        coderMeta = io->meta;
        return (uint32_t)io->data_len;
    }

    /* Strip streams (sequence index and combined values) use the same field-encoder
       selection and compression level as the SAM opt_strip encoder. */
    uint32_t encodeStripBlob(const std::vector<uint8_t>& blob,
                             std::vector<uint8_t>& out, Json::Value& coderMeta) {
        if (blob.empty()) {
            return 0;
        }
        const int64_t saved = owner_.outBlockPtr->getDataLen();
        std::shared_ptr<coder_io> io = owner_.makeCoderIo(
            owner_.outBlockPtr->getCurrent(), owner_.outBlockPtr->getRemain(), "OPTION");
        std::shared_ptr<coder> c = owner_.makeBamFieldEncoder(
            SAM_FIELD_COUNT, bamFieldDefaultCoder(SAM_FIELD_COUNT, CoderType::BWT_CM),
            io.get(), true);
        if (c == nullptr) {
            return 0;
        }
        c->encode_line(blob.data(), (uint32_t)blob.size());
        c->encode_flush();
        if (io->err != coder_io::IO_OK) {
            owner_.outBlockPtr->setDataLen(saved);
            return 0;
        }
        out.assign(owner_.outBlockPtr->getBuffer() + saved,
                   owner_.outBlockPtr->getBuffer() + saved + io->data_len);
        out.resize((size_t)io->data_len);
        coderMeta = io->meta;
        owner_.outBlockPtr->setDataLen(saved);
        return (uint32_t)io->data_len;
    }

    int32_t commit(const std::vector<uint8_t>& bytes, const std::vector<uint8_t>& plain,
                   const char* name, const char* mode, uint32_t srcLen, uint32_t dstLen,
                   const Json::Value& coder) {
        Json::Value& streamMeta = *streamMeta_;
        if (dstLen > 0) {
            const size_t at = (size_t)owner_.outBlockPtr->getDataLen();
            if (at + bytes.size() > owner_.outBlockPtr->getBufferSize()) {
                if (0 != owner_.outBlockPtr->ensureCapacity(at + bytes.size())) {
                    return -1;
                }
            }
            memcpy(owner_.outBlockPtr->getBuffer() + at, bytes.data(), bytes.size());
            owner_.outBlockPtr->setDataLen((int64_t)(at + bytes.size()));
        }
        Json::Value m;
        m["name"] = name;
        m["mode"] = mode;
        m["srclen"] = (Json::Value::UInt)srcLen;
        m["dstlen"] = (Json::Value::UInt)dstLen;
        m["coder"] = coder;
        appendColumnChecksum(owner_.columnChecksums_, name, plain.data(), plain.size(),
                             (int64_t)dstLen);
        streamMeta.append(m);
        return 0;
    }

    int32_t encodeIdStreams() {
    seqDefs.assign(seqs.size(), 0);
    std::vector<uint32_t> bestCounts(seqs.size(), 0);
    for (const auto& kv : seqTypeCounts) {
        const uint32_t si = (uint32_t)(kv.first >> 32);
        const uint32_t tid = (uint32_t)kv.first;
        if (si >= seqDefs.size()) {
            continue;
        }
        if (kv.second > bestCounts[si] ||
            (kv.second == bestCounts[si] && tid < seqDefs[si])) {
            bestCounts[si] = kv.second;
            seqDefs[si] = tid;
        }
    }
    tidxs.clear();
    {
        uint32_t prevRec = 0;
        for (size_t r = 0; r < recSeqIds.size(); ++r) {
            const uint32_t def = seqDefs[recSeqIds[r]];
            if (recTypeIds[r] == def) {
                continue;
            }
            owner_.putUvarint(tidxs, (uint32_t)r - prevRec);
            prevRec = (uint32_t)r;
            owner_.putUvarint(tidxs, recTypeIds[r]);
        }
    }
        sidxBytes.clear(); tidxBytes.clear();
        sidxCoder = Json::Value();
        tidxCoder = Json::Value();
        sidxDst = encodeStripBlob(sidx, sidxBytes, sidxCoder);
        tidxDst = encodeBlob(tidxs, CoderType::BWT_CM, tidxBytes, tidxCoder);
        return 0;
    }

    int32_t encodePerTagColumns() {
    if (wantPerTag)
    for (auto& kv : tagCols) {
        TagCol& col = kv.second;
        const uint32_t k = kv.first;
        std::string keyStr(3, '\0');
        keyStr[0] = (char)(k >> 16);
        keyStr[1] = (char)(k >> 8);
        keyStr[2] = (char)k;
        uint8_t planned = 255;
        if (tagPre != nullptr) {
            std::lock_guard<std::mutex> lock(tagPre->tagPlanMutex);
            auto it = tagPre->tagPlan.find(keyStr);
            if (it != tagPre->tagPlan.end()) {
                planned = it->second;
            }
        }
        const bool colTextOk = col.textOk;
        const bool wantTyped = (planned == 255 || planned == 0 || (planned == 1 && !colTextOk) ||
                                (planned == 2 && col.dvarint.empty()));
        const bool wantText = (planned == 255 || planned == 1) && colTextOk;
        const bool wantDelta = (planned == 255 || planned == 2) && !col.dvarint.empty();

        std::vector<uint8_t> typedBytes, textBytes, deltaBytes;
        Json::Value typedCoder, textCoder, deltaCoder;
        const uint32_t typedDst =
            wantTyped ? encodeBlob(col.typed, CoderType::BWT_CM, typedBytes, typedCoder) : 0;
        const uint32_t textDst =
            wantText ? encodeBlob(col.text, CoderType::BWT_CM, textBytes, textCoder) : 0;
        const uint32_t deltaDst =
            wantDelta ? encodeBlob(col.dvarint, CoderType::BWT_CM, deltaBytes, deltaCoder) : 0;
        if (typedDst == 0 && textDst == 0 && deltaDst == 0) {
            return rawFallback();
        }
        EncTag et;
        et.key = keyStr;
        et.dst = UINT32_MAX;
        uint8_t chosen = 0;
        if (typedDst > 0) {
            et.mode = "tag-vals";
            et.src = (uint32_t)col.typed.size();
            et.dst = typedDst;
            et.bytes = typedBytes;
            et.plain = col.typed;
            et.coder = typedCoder;
        }
        if (textDst > 0 && (et.dst == UINT32_MAX || textDst + 8 < et.dst)) {
            et.mode = "tag-vals-text";
            et.src = (uint32_t)col.text.size();
            et.dst = textDst;
            et.bytes = textBytes;
            et.plain = col.text;
            et.coder = textCoder;
            chosen = 1;
        }
        if (deltaDst > 0 && (et.dst == UINT32_MAX || deltaDst + 8 < et.dst)) {
            et.mode = "tag-dvarint";
            et.src = (uint32_t)col.dvarint.size();
            et.dst = deltaDst;
            et.bytes = std::move(deltaBytes);
            et.plain = col.dvarint;
            et.coder = deltaCoder;
            chosen = 2;
        }
        /* Long tag values (MD:Z etc.) are often better on coder_fc than on BWT;
           try it on the winning representation and keep the smaller. */
        if (et.dst != UINT32_MAX && et.plain.size() > kBamFcMin &&
            et.plain.size() < FC_MAX_LEN) {
            std::vector<uint8_t> fcBytes;
            Json::Value fcCoder;
            const uint32_t fcDst = encodeBlob(et.plain, CoderType::FC, fcBytes, fcCoder);
            if (fcDst > 0 && fcDst < et.dst) {
                et.dst = fcDst;
                et.bytes.swap(fcBytes);
                et.coder = fcCoder;
            }
        }
        if (planned == 255 && tagPre != nullptr && tagBlockId == 1) {
            std::lock_guard<std::mutex> lock(tagPre->tagPlanMutex);
            tagPre->tagPlan.emplace(keyStr, chosen);
        }
        tagValsDstTotal += et.dst;
        encTags.push_back(std::move(et));
    }
        return 0;
    }

    int32_t encodeDerivedColumns() {
    for (auto& kv : derivedCols) {
        EncDerived ed;
        ed.key = kv.first;
        ed.nvalues = (uint32_t)kv.second.flags.size();
        ed.plain.reserve(kv.second.flags.size() + kv.second.exc.size());
        ed.plain.insert(ed.plain.end(), kv.second.flags.begin(), kv.second.flags.end());
        ed.plain.insert(ed.plain.end(), kv.second.exc.begin(), kv.second.exc.end());
        ed.dst = encodeBlob(ed.plain, CoderType::BWT_CM, ed.bytes, ed.coder);
        if (ed.dst == 0) {
            return rawFallback();
        }
        derivedDstTotal += ed.dst;
        encDerived.push_back(std::move(ed));
    }
        return 0;
    }

    int32_t encodeCombinedColumns() {
    if (wantCombined) {
        uint32_t combTypedDst =
            encodeStripBlob(combTyped, combBytes, combCoder);
        if (combTypedDst > 0 && combTyped.size() > kBamFcMin &&
            combTyped.size() < FC_MAX_LEN) {
            std::vector<uint8_t> fcBytes;
            Json::Value fcCoder;
            const uint32_t fcDst = encodeBlob(combTyped, CoderType::FC, fcBytes, fcCoder);
            if (fcDst > 0 && fcDst < combTypedDst) {
                combBytes.swap(fcBytes);
                combCoder = fcCoder;
                combTypedDst = fcDst;
            }
        }
        bool localSkipText = false;
        if (tagPre != nullptr && tagBlockId > 1) {
            tagPre->waitTagTextSkipSeeded();
            localSkipText = (tagPre->tagTextSkip.load(std::memory_order_relaxed) == 1);
        }
        const bool textUsable = combTextOk && !(localSkipText && hasIntTag);
        const uint32_t combTextDst =
            textUsable ? encodeStripBlob(combText, combTextBytes, combTextCoder) : 0;
        combUseTyped =
            (combTextDst == 0) || (combTypedDst > 0 && combTypedDst + 8 < combTextDst);
        combBestDst = combUseTyped ? combTypedDst : combTextDst;
        if (tagPre != nullptr && tagBlockId == 1) {
            const int32_t decision =
                (combTextDst > 0 && combTypedDst > 0 &&
                 combTypedDst + combTypedDst / 20 < combTextDst) ? 1 : 0;
            tagPre->publishTagTextSkip(decision);
            LOG_DEBUG("TAGTEXT block=%ld typed=%u text=%u skip=%d",
                      (long)owner_.inBlockPtr->getBlockId(), combTypedDst, combTextDst,
                      decision);
        }
        LOG_DEBUG("TAGCOMB block=%ld recs=%u seqs=%zu types=%zu typed=%u text=%u useTyped=%d ok=%d tlen=%zu xlen=%zu",
                  (long)owner_.inBlockPtr->getBlockId(), cols->nRecords, seqs.size(), typeSeqs.size(),
                  combTypedDst, combTextDst, (int)combUseTyped, (int)combTextOk, combTyped.size(),
                  combText.size());
    }
        return 0;
    }

    void decideCombinedLayout() {
    if (deriveActive && decideLayout) {
        useCombined = combBestDst > 0 && combBestDst + 8 < tagValsDstTotal;
        if (tagPre != nullptr) {
            std::lock_guard<std::mutex> lock(tagPre->tagPlanMutex);
            ++tagPre->tagLayoutSamples;
            tagPre->tagCombSum += combBestDst;
            tagPre->tagPerTagSum += tagValsDstTotal;
            /* The last warm-up block to finish sees the full aggregate, so the
               result does not depend on worker completion order. */
            tagPre->tagLayout.store(
                (tagPre->tagCombSum < tagPre->tagPerTagSum) ? 0 : 1,
                std::memory_order_relaxed);
        }
    } else if (deriveActive) {
        useCombined = (earlyLayout == 0) && combBestDst > 0;
    } else {
        /* Match SAM opt_strip: without derived MD/NM tags the values are one
           combined stream rather than a per-tag split. */
        useCombined = combBestDst > 0;
    }
    if (!useCombined && encTags.empty() && combBestDst > 0) {
        useCombined = true;
    }
    tagValueDst = useCombined ? combBestDst : tagValsDstTotal;
    LOG_DEBUG("TAGLAYOUT block=%ld recs=%u layout=%s sidx=%u tidx=%u vals=%llu comb=%u derived=%llu",
              (long)owner_.inBlockPtr->getBlockId(), cols->nRecords,
              useCombined ? "comb" : "pertag", sidxDst, tidxDst,
              (unsigned long long)tagValueDst, combBestDst,
              (unsigned long long)derivedDstTotal);

    }

    int32_t commitTagColumns() {
        Json::Value& streamMeta = *streamMeta_;
    if (sidxDst == 0 || (tagValueDst == 0 && derivedDstTotal == 0)) {
        return rawFallback();
    }

    /* Also build the raw candidate: either layout can win depending on how
       constant the tag set is, and the per-block choice keeps both safe.  (A file-level
       latch would be faster, but the block that reaches the comparison first depends on
       worker scheduling, which made the archive size thread-count dependent.)
       Without a derived MD/NM layout the strip encoding is a single combined typed
       stream.  Two dense-tag cases are known to lose the raw trial on every block
       while paying for two full BWT_CM encodes:
       - moderate tag density (20..48 B/record, e.g. ctvt_17T3/5T1: 10 compact
         tags/record, 38..42 B/record): skip at every level;
       - huge tag payload (>=256 B/record) at l5: skip only at l5, because l8 blocks
         are large enough that raw can win (SRR37234016: l5 0/705 wins, l8 32 blocks
         win). */
    const uint64_t stripDst = (uint64_t)sidxDst + tagValueDst + derivedDstTotal;
    /* When a block stores both MD:Z and NM and the reference derivation is
       active, the strip layout replaces both values with a tiny flag stream
       while the raw candidate still carries their full per-record text.  On
       short-read BAMs (e.g. RNAS) the raw BWT trial is pure overhead and loses
       on every block.  Blocks deriving only NM (minimap2) can still have
       near-tied raw candidates, so keep their trial. */
    const bool derivedMdNm = deriveActive && hasDerivedMd && hasDerivedNm;
    const bool skipRawTrial =
        cols->nRecords > 0 &&
        (derivedMdNm ||
         (!deriveActive &&
          ((owner_.engineCompressLevel() < 8 &&
            cols->tags.size() >= (size_t)256 * (size_t)cols->nRecords) ||
           (cols->tags.size() >= (size_t)20 * (size_t)cols->nRecords &&
            cols->tags.size() < (size_t)48 * (size_t)cols->nRecords))));
    if (!skipRawTrial) {
        std::vector<uint8_t> rawLens;
        rawLens.reserve(cols->nRecords * 2);
        for (size_t i = 0; i < cols->tagsLen.size(); ++i) {
            owner_.putUvarint(rawLens, cols->tagsLen[i]);
        }
        std::vector<uint8_t> rawLensBytes, rawBytesEnc;
        Json::Value rawLensCoder, rawCoderMeta;
        const uint32_t rawLensDst =
            encodeBlob(rawLens, CoderType::BWT_CM, rawLensBytes, rawLensCoder);
        const uint32_t rawDst = encodeBlob(cols->tags, CoderType::BWT_CM, rawBytesEnc,
                                           rawCoderMeta);
        if (rawDst > 0 && rawDst + rawLensDst <= stripDst) {
            if (commit(rawLensBytes, rawLens, "TAGS_N", "varint", (uint32_t)rawLens.size(),
                       rawLensDst, rawLensCoder) < 0) {
                return -1;
            }
            if (commit(rawBytesEnc, cols->tags, "TAGS", "bytes",
                       (uint32_t)cols->tags.size(), rawDst, rawCoderMeta) < 0) {
                return -1;
            }
            recordBamFieldStats(owner_.pbgzEngine, SAM_FIELD_COUNT, (uint32_t)cols->tags.size(),
                                rawLensDst + rawDst);
            return 0;
        }
    }

    if (commit(sidxBytes, sidx, "TAGS_SIDX", "tag-sidx", (uint32_t)sidx.size(), sidxDst,
               sidxCoder) < 0) {
        return -1;
    }
    Json::Value& head = streamMeta[streamMeta.size() - 1];
    /* Compact table: every entry is "TTt" (tag+type), sequences end with '\n'. */
    std::string seqTable;
    for (const auto& seq : seqs) {
        for (const SeqEntry& e : seq) {
            seqTable.push_back((char)e.tag[0]);
            seqTable.push_back((char)e.tag[1]);
            seqTable.push_back((char)e.type);
        }
        seqTable.push_back('\n');
    }
    head["optseq"] = seqTable;
    head["tagtyped"] = (Json::Value::UInt)(combUseTyped ? 1 : 0);
    head["sidxtext"] = (Json::Value::UInt)1;
    /* In text mode, when every integer tag follows the canonical narrowest-width
       rule, the decoder can recover the original BAM subtype from the value; skip
       the per-block type table/exception stream (SAM opt_strip carries no types). */
    const bool useCanonicalTypes = canonicalTypes && !combUseTyped && !deriveActive;
    if (useCanonicalTypes) {
        head["canontype"] = (Json::Value::UInt)1;
    } else {
        if (!typeSeqs.empty()) {
            std::string typeTable;
            for (const std::string& ts : typeSeqs) {
                typeTable += ts;
                typeTable.push_back('\n');
            }
            head["opttypes"] = typeTable;
            Json::Value defs(Json::arrayValue);
            for (uint32_t d : seqDefs) {
                defs.append((Json::Value::UInt)d);
            }
            head["optdef"] = defs;
        }
        if (!tidxs.empty()) {
            if (commit(tidxBytes, tidxs, "TAGS_TIDX", "tag-tidx",
                       (uint32_t)tidxs.size(), tidxDst, tidxCoder) < 0) {
                return -1;
            }
        }
    }

    if (useCombined) {
        if (commit(combUseTyped ? combBytes : combTextBytes,
                   combUseTyped ? combTyped : combText, "TAGS_VALS",
                   combUseTyped ? "tag-vals" : "tag-vals-text",
                   combUseTyped ? (uint32_t)combTyped.size() : (uint32_t)combText.size(),
                   combBestDst, combUseTyped ? combCoder : combTextCoder) < 0) {
            return -1;
        }
    } else {
        for (const EncTag& et : encTags) {
            const std::string name = "TAGV_" + et.key;
            if (commit(et.bytes, et.plain, name.c_str(), et.mode.c_str(), et.src, et.dst,
                       et.coder) < 0) {
                return -1;
            }
        }
    }
    for (const EncDerived& ed : encDerived) {
        const std::string name = "TAGD_" + ed.key;
        if (commit(ed.bytes, ed.plain, name.c_str(), "tag-derived", (uint32_t)ed.plain.size(),
                   ed.dst, ed.coder) < 0) {
            return -1;
        }
        streamMeta[streamMeta.size() - 1]["nvalues"] = (Json::Value::UInt)ed.nvalues;
    }
    recordBamFieldStats(owner_.pbgzEngine, SAM_FIELD_COUNT, (uint32_t)cols->tags.size(),
                        (uint32_t)stripDst);
    return 0;
    }

    BamCodecActuator& owner_;
    BamColumns* cols;
    Json::Value* streamMeta_ = nullptr;
    int32_t lastParseResult_ = 0;

    bool deriveActive = false;
    bool hasDerivedMd = false;
    bool hasDerivedNm = false;
    bool skipTextOnIntTag = false;
    bool omitCombinedText = false;
    std::unordered_map<std::string, uint32_t> seqMap;
    std::vector<std::vector<SeqEntry>> seqs;
    std::unordered_map<std::string, uint32_t> typeMap;
    std::vector<std::string> typeSeqs;
    std::vector<uint32_t> recSeqIds;
    std::vector<uint32_t> recTypeIds;
    std::unordered_map<uint64_t, uint32_t> seqTypeCounts;
    std::vector<std::string> seqIdxLines;
    std::string lastSeqKey;
    uint32_t lastSeqId = UINT32_MAX;
    std::string lastTypeKey;
    uint32_t lastTypeId = UINT32_MAX;
    std::vector<uint8_t> sidx;
    std::vector<uint8_t> tidxs;
    std::vector<uint32_t> seqDefs;
    bool canonicalTypes = true;
    std::map<uint32_t, TagCol> tagCols;
    PreprocessInfo* tagPre = nullptr;
    int32_t earlyLayout = -1;
    uint32_t tagBlockId = 0;
    bool decideLayout = false;
    bool hasIntTag = false;
    bool wantPerTag = false;
    bool wantCombined = false;
    bool buildCombinedData = false;
    std::vector<uint8_t> combTyped;
    std::vector<uint8_t> combText;
    bool combTextOk = true;
    std::map<std::string, DerivedCol> derivedCols;
    std::string derivedMd;
    int64_t derivedNm = 0;
    std::vector<uint8_t> derivedScratch;
    std::vector<CigarOp> derivedOps;
    size_t recSeqOff = 0;
    size_t recCigOff = 0;
    std::string key;
    std::string typeKey;

    const uint8_t* p = nullptr;
    const uint8_t* end = nullptr;
    int32_t recRefId = -1;
    uint32_t recLen = 0;
    uint32_t recNOps = 0;
    const uint8_t* recSeq = nullptr;
    bool derivedTried = false;
    bool derivedOk = false;
    std::vector<SeqEntry> entries;

    std::vector<uint8_t> sidxBytes;
    std::vector<uint8_t> tidxBytes;
    Json::Value sidxCoder;
    Json::Value tidxCoder;
    uint32_t sidxDst = 0;
    uint32_t tidxDst = 0;
    std::vector<EncTag> encTags;
    uint64_t tagValsDstTotal = 0;
    std::vector<EncDerived> encDerived;
    uint64_t derivedDstTotal = 0;
    std::vector<uint8_t> combBytes;
    std::vector<uint8_t> combTextBytes;
    Json::Value combCoder;
    Json::Value combTextCoder;
    uint32_t combBestDst = 0;
    bool combUseTyped = true;
    bool useCombined = false;
    uint64_t tagValueDst = 0;
};

int32_t BamCodecActuator::encodeTagsColumn(Json::Value& streamMeta)
{
    BamTagEncoder encoder(*this);
    return encoder.encode(streamMeta);
}

int32_t BamCodecActuator::encodeQnameColumn(const uint8_t* qnameStream, size_t qnameStreamSize,
                                            uint32_t nRecords, Json::Value& streamMeta)
{
    if (compressMode() != PBGZ_MODE_DEFAULT) {
        return encodeQnameChunk(qnameStream, qnameStreamSize, nRecords, 0, streamMeta);
    }
    /* Only a block that mixes QNAME formats loses context: the common (plain) shape has
       to carry the richer format's prefix as one segment.  Split such a block into 10k
       record groups so each group can use its own shape, like the l5 blocks did.  A
       homogeneous block keeps the whole column: bigger context, better ratio. */
    static constexpr uint32_t kQnameChunk = 10000;
    /* Chunking is only possible above one chunk, and it needs the per-line separator
       counts to decide.  A block at or below the chunk size can never be "mixed", so skip
       that scan entirely: it is a second full pass over the column. */
    if (nRecords <= kQnameChunk) {
        return encodeQnameChunk(qnameStream, qnameStreamSize, nRecords, 0, streamMeta);
    }
    /* Record ranges into the column (offsets, not std::string: 10k names per block would
       allocate 10k strings just to be copied into the layout buffer again below). */
    std::vector<uint32_t> nameBeg;
    std::vector<uint32_t> nameLen;
    nameBeg.reserve(nRecords);
    nameLen.reserve(nRecords);
    {
        size_t start = 0;
        for (size_t i = 0; i < qnameStreamSize; ++i) {
            if (qnameStream[i] == '\n') {
                nameBeg.push_back((uint32_t)start);
                nameLen.push_back((uint32_t)(i - start));
                start = i + 1;
            }
        }
        if (start < qnameStreamSize) {
            nameBeg.push_back((uint32_t)start);
            nameLen.push_back((uint32_t)(qnameStreamSize - start));
        }
    }
    std::vector<uint32_t> symCounts(nameBeg.size(), 0);
    uint32_t minSyms = UINT32_MAX;
    uint32_t maxSyms = 0;
    for (size_t i = 0; i < nameBeg.size(); ++i) {
        const uint32_t c = qnameSplitSymbolCount(qnameStream + nameBeg[i], nameLen[i]);
        symCounts[i] = c;
        if (c < minSyms) minSyms = c;
        if (c > maxSyms) maxSyms = c;
    }
    /* Chunking only pays when some 10k group is a pure, richer format: it can then use
       that shape, while a homogeneous block (or pure groups no richer than the common
       one) keeps the whole column for its larger context. */
    uint32_t richerPureChunks = 0;
    if (nameBeg.size() == nRecords && nRecords > kQnameChunk) {
        for (uint32_t b = 0; b < nRecords; b += kQnameChunk) {
            const uint32_t e = std::min<uint32_t>(b + kQnameChunk, nRecords);
            uint32_t cmin = UINT32_MAX;
            uint32_t cmax = 0;
            for (uint32_t r = b; r < e; ++r) {
                cmin = std::min(cmin, symCounts[r]);
                cmax = std::max(cmax, symCounts[r]);
            }
            if (cmin == cmax && cmin > minSyms) {
                ++richerPureChunks;
            }
        }
    }
    const bool qnameChunkEnabled = (getenv("PBGZ_NO_QNAME_CHUNK") == nullptr);
    const bool mixed = qnameChunkEnabled && (nameBeg.size() == nRecords &&
                        nRecords > kQnameChunk && minSyms != maxSyms &&
                        richerPureChunks > 0);
    if (!mixed) {
        return encodeQnameChunk(qnameStream, qnameStreamSize, nRecords, 0, streamMeta);
    }
    for (uint32_t b = 0; b < nRecords; b += kQnameChunk) {
        const uint32_t e = std::min<uint32_t>(b + kQnameChunk, nRecords);
        std::vector<uint8_t> chunk;
        size_t len = 0;
        for (uint32_t r = b; r < e; ++r) {
            len += nameLen[r] + 1;
        }
        chunk.reserve(len);
        for (uint32_t r = b; r < e; ++r) {
            chunk.insert(chunk.end(), qnameStream + nameBeg[r], qnameStream + nameBeg[r] + nameLen[r]);
            chunk.push_back('\n');
        }
        if (encodeQnameChunk(chunk.data(), chunk.size(), e - b, b, streamMeta) < 0) {
            return -1;
        }
    }
    return 0;
}

int32_t BamCodecActuator::encodeQnameChunk(const uint8_t* qnameStream, size_t qnameStreamSize,
                                           uint32_t nRecords, uint32_t qbase,
                                           Json::Value& streamMeta)
{
    if (compressMode() == PBGZ_MODE_DEFAULT) {
        /* One pass over the newline-separated column into the SAM-shaped buffer; no
           per-record std::string (10k allocations per block). */
        const auto qbT0 = pbgzprof::nowOrZero();
        std::vector<uint8_t> samBuf;
        samBuf.reserve(qnameStreamSize + (size_t)nRecords * 2);
        std::vector<size_t> npos;
        npos.reserve(nRecords);
        std::vector<LineTabs> fieldTabs;
        fieldTabs.reserve(nRecords);
        size_t start = 0;
        for (size_t i = 0; i < qnameStreamSize; ++i) {
            if (qnameStream[i] != '\n') {
                continue;
            }
            const size_t len = i - start;
            samBuf.insert(samBuf.end(), qnameStream + start, qnameStream + i);
            LineTabs tabs;
            tabs.push_back((int64_t)len);
            fieldTabs.push_back(std::move(tabs));
            samBuf.push_back('\t');
            samBuf.push_back('\n');
            npos.push_back(samBuf.size() - 1);
            start = i + 1;
        }
        if (start < qnameStreamSize) {
            const size_t len = qnameStreamSize - start;
            samBuf.insert(samBuf.end(), qnameStream + start, qnameStream + qnameStreamSize);
            LineTabs tabs;
            tabs.push_back((int64_t)len);
            fieldTabs.push_back(std::move(tabs));
            samBuf.push_back('\t');
            samBuf.push_back('\n');
            npos.push_back(samBuf.size() - 1);
        }

        /* Feed the whole column through the SAM archive QNAME layouts, but keep
           the records as columns: build the same line shape the SAM parser sees
           (name + tab) and let sam_qname_column.cpp pick the per-segment layout
           (text / numeric / counter / model / dict / fixed alphabet) or the
           dedup repeat stream.  The decoder below walks the same sub-streams
           straight into per-record names. */
        if (npos.size() == nRecords && nRecords != 0) {

            const PreprocessInfo* preInfo =
                (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
            int32_t verdict = (inBlockPtr != nullptr)
                                  ? inBlockPtr->getQnameVerdictSnapshot()
                                  : RoughIOBlock::kVerdictUnset;
            if (verdict == RoughIOBlock::kVerdictUnset) {
                verdict = (preInfo != nullptr)
                              ? preInfo->qnameUseAffix.load(std::memory_order_relaxed)
                              : -1;
            }

            QnameColumnInput in;
            in.buffer = samBuf.data();
            in.npos = &npos;
            in.headEndLine = 0;
            in.fieldTabs = &fieldTabs;

            /* The separator analysis only feeds the split and dedup layouts.  For the
               whole-column qname coder it is unnecessary; skipping it saves a pass over
               the names and keeps a line that lacks a first-line separator from forcing
               the whole-column fallback. */
            pbgzprof::addSince(pbgzprof::QNAME_BUILD, qbT0);
            IdSplitAnalysis analysis;
            bool analyzed = false;
            if (verdict != 0) {
                analyzed = analyzeQnameColumn(samBuf.data(), npos, fieldTabs, 0, analysis);
            }
            const bool splittable = analyzed && !analysis.symbols.empty() &&
                                    !analysis.unavailable &&
                                    analysis.posLength != UINT32_MAX;
            if (verdict == 0 || splittable) {
                Json::Value qmeta;
                uint32_t fieldSrcLen = 0;
                const int64_t before = outBlockPtr->getDataLen();
                int32_t encLen = -1;
                const auto qeT0 = pbgzprof::nowOrZero();
                if (verdict == 0) {
                    /* coder_qname does not depend on separator positions, so a line that
                       lacks one of the first line's separators does not invalidate it. */
                    encLen = encodeQnameByQname(in, outBlockPtr, &ioErrSink, 0, qmeta,
                                                fieldSrcLen);
                } else if (verdict == 2 && splittable) {
                    const bool optimize =
                        (preInfo != nullptr) && preInfo->qnameSparseNumericEnabled();
                    encLen = encodeQnameDedup(in, analysis, outBlockPtr, &ioErrSink, 0, qmeta,
                                              fieldSrcLen, optimize);
                } else if (splittable) {
                    encLen = encodeQnameSplit(in, analysis, outBlockPtr, &ioErrSink, 0, qmeta,
                                              fieldSrcLen);
                }
                pbgzprof::addSince(pbgzprof::QNAME_ENCODE, qeT0);
                if (encLen >= 0) {
                    const uint32_t dst =
                        (uint32_t)(outBlockPtr->getDataLen() - before);
                    Json::Value m;
                    m["name"] = "QNAME";
                    m["mode"] = "samqname";
                    m["srclen"] = (Json::Value::UInt)qnameStreamSize;
                    m["dstlen"] = (Json::Value::UInt)dst;
                    m["qmeta"] = qmeta;
                    m["qrecs"] = (Json::Value::UInt)nRecords;
                    m["qbase"] = (Json::Value::UInt)qbase;
                    appendColumnChecksum(columnChecksums_, "QNAME", qnameStream,
                                         qnameStreamSize, dst);
                    streamMeta.append(m);
                    recordBamFieldStats(pbgzEngine, SAM_QNAME, (uint32_t)qnameStreamSize, dst);
                    return 0;
                }
                LOG_ERROR("BAM QNAME: archive layout encode failed, falling back to whole column");
                outBlockPtr->setDataLen(before);
            }
        }
        /* The SAM path's encodeQnameColumn falls back to whole-column BWT_CM when the
           qname structure cannot be split (analysis unavailable / no separators).  Match
           it exactly: feeding the same names to the QNAME coder here used to cost ~2x. */
        const int32_t rc = encodeQnameArchive(qnameStream, qnameStreamSize, streamMeta, "QNAME",
                                              CoderType::BWT_CM);
        if (rc >= 0) {
            Json::Value& m = streamMeta[streamMeta.size() - 1];
            m["qrecs"] = (Json::Value::UInt)nRecords;
            m["qbase"] = (Json::Value::UInt)qbase;
        }
        return rc;
    }
    (void)nRecords;
    /* Fast profile: QNAME is concatenated with '\n' separators and coded as one whole block. */
    return encodeRawBwtColumn(SAM_QNAME, qnameStream, qnameStreamSize, streamMeta, "QNAME");
}

int32_t BamCodecActuator::encodeRawBwtColumn(uint32_t fieldIdx, const uint8_t* data, size_t size,
                                             Json::Value& streamMeta, const char* name)
{
    std::shared_ptr<coder_io> io = makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), name);
    std::shared_ptr<coder> coder;
    if (compressMode() == PBGZ_MODE_DEFAULT) {
        CoderType picked = pickedCoder(fieldIdx, CoderType::BWT_CM, PBGZ_MODE_DEFAULT);
        if (picked == CoderType::FC && (size <= kBamFcMin || size >= FC_MAX_LEN)) {
            picked = CoderType::BWT_CM;
        }
        coder = makeEncoderOfType(picked, io.get(), false, CoderType::BWT_CM);
    } else {
        coder = makeBamFieldEncoder(fieldIdx, CoderType::BWT_CM, io.get(), false);
    }
    coder->encode_line(data, (uint32_t)size);
    coder->encode_flush();
    if (io->err != coder_io::IO_OK) {
        LOG_ERROR("BAM column %s: encode overflow", name);
        return -1;
    }
    outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);

    Json::Value m;
    m["name"] = name;
    m["mode"] = "block";
    m["srclen"] = (Json::Value::UInt)size;
    m["dstlen"] = (Json::Value::UInt)io->data_len;
    m["coder"] = io->meta;
    appendColumnChecksum(columnChecksums_, name, data, size, io->data_len);
    streamMeta.append(m);
    recordBamFieldStats(pbgzEngine, fieldIdx, (uint32_t)size, (uint32_t)io->data_len);
    return (int32_t)io->data_len;
}

int32_t BamCodecActuator::encodeTypedColumn(uint32_t fieldIdx, CoderType type,
                                            const uint8_t* data, size_t size,
                                            Json::Value& streamMeta, const char* name,
                                            const char* mode, bool akNoPack, bool fcDnaCandidate)
{
    std::shared_ptr<coder_io> io = makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), name);
    if (fcDnaCandidate) {
        io->meta["fcdna"] = 1;
    }
    if (akNoPack) {
        io->meta["aknopack"] = 1;
    }
    std::shared_ptr<coder> coder = makeEncoderOfType(type, io.get(), false, CoderType::BWT_CM);
    coder->encode_line(data, (uint32_t)size);
    coder->encode_flush();
    if (io->err != coder_io::IO_OK) {
        LOG_ERROR("BAM column %s: encode overflow", name);
        return -1;
    }
    outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);

    Json::Value m;
    m["name"] = name;
    m["mode"] = mode;
    m["srclen"] = (Json::Value::UInt)size;
    m["dstlen"] = (Json::Value::UInt)io->data_len;
    m["coder"] = io->meta;
    appendColumnChecksum(columnChecksums_, name, data, size, io->data_len);
    streamMeta.append(m);
    if (!suppressFieldStats_) {
        recordBamFieldStats(pbgzEngine, fieldIdx, (uint32_t)size, (uint32_t)io->data_len);
    }
    return (int32_t)io->data_len;
}

int32_t BamCodecActuator::encodeQnameArchive(const uint8_t* qnameStream, size_t qnameStreamSize,
                                             Json::Value& streamMeta, const char* name,
                                             CoderType type, const char* mode)
{
    std::shared_ptr<coder_io> io = makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), name);
    /* Mirror SamCodecActuator::compressIdFieldInAll exactly: the preprocessing verdict
       for QNAME, line-fed, with BWT_CM when the pick has no line mode. */
    std::shared_ptr<coder> coder = makeBamFieldEncoder(SAM_QNAME, type, io.get(), true);

    /* coder_qname is line-based and expects the separator in the line.  The
       stream is already name + '\n' per record, which is exactly the shape the
       decoder's QNAME parser expects. */
    size_t start = 0;
    for (size_t i = 0; i < qnameStreamSize; ++i) {
        if (qnameStream[i] == '\n') {
            coder->encode_line(qnameStream + start, (uint32_t)(i - start + 1));
            start = i + 1;
        }
    }
    if (start < qnameStreamSize) {
        coder->encode_line(qnameStream + start, (uint32_t)(qnameStreamSize - start));
    }
    coder->encode_flush();
    if (io->err != coder_io::IO_OK) {
        LOG_ERROR("BAM column %s: encode overflow", name);
        return -1;
    }
    outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);

    Json::Value m;
    m["name"] = name;
    m["mode"] = (mode != nullptr) ? mode
                                   : ((type == CoderType::AFFIX_MATCH) ? "affix" : "qname");
    m["srclen"] = (Json::Value::UInt)qnameStreamSize;
    m["dstlen"] = (Json::Value::UInt)io->data_len;
    m["coder"] = io->meta;
    appendColumnChecksum(columnChecksums_, name, qnameStream, qnameStreamSize, io->data_len);
    streamMeta.append(m);
    recordBamFieldStats(pbgzEngine, SAM_QNAME, (uint32_t)qnameStreamSize, (uint32_t)io->data_len);
    return (int32_t)io->data_len;
}

int32_t BamCodecActuator::encodePosColumn(Json::Value& streamMeta)
{
    /* SAM's POS layout: 1-based SAM POS as unsigned-LEB128 deltas, baseline reset on
       a chromosome switch; unmapped (-1) becomes 0. */
    std::vector<uint8_t> buf;
    buf.reserve(cols->pos.size() * 2);
    int64_t prev = 0;
    int32_t prevRef = -1;
    for (size_t i = 0; i < cols->pos.size(); ++i) {
        if (cols->refId[i] != prevRef) {
            prev = 0;
            prevRef = cols->refId[i];
        }
        const int64_t val = (cols->pos[i] < 0) ? 0 : (int64_t)cols->pos[i] + 1;
        const int64_t d = val - prev;
        putUvarint(buf, (uint64_t)d);
        prev = val;
    }
    CoderType coderType = pickedCoder(SAM_POS, CoderType::BWT_CM, PBGZ_MODE_DEFAULT);
    if (coderType != CoderType::ARITH) {
        coderType = CoderType::BWT_CM;
    }
    std::shared_ptr<coder_io> io =
        makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), "POS delta");
    std::shared_ptr<coder> c = CoderFactory::makeBamProfileEncoder(
        SAM_POS, compressMode(), io.get(), coderType, true, /*level=*/0);
    if (c == nullptr) {
        return -1;
    }
    const PreprocessInfo* posPre =
        (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
    if (coder_arith* ac = dynamic_cast<coder_arith*>(c.get())) {
        if (posPre != nullptr && !posPre->posPrior().empty()) {
            ac->set_prior(posPre->posPrior().data(), (uint32_t)posPre->posPrior().size());
        }
    }
    c->encode_line(buf.data(), (uint32_t)buf.size());
    c->encode_flush();
    LOG_DEBUG("POSENC coder=%s prior=%zu src=%zu dst=%u",
              io->meta["magic"].asString().c_str(),
              (posPre != nullptr ? posPre->posPrior().size() : 0), buf.size(),
              (unsigned)io->data_len);
    if (io->err != coder_io::IO_OK) {
        LOG_ERROR("BAM POS: encode overflow");
        return -1;
    }
    outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);
    Json::Value m;
    m["name"] = "POS";
    m["mode"] = "varint-delta";
    m["srclen"] = (Json::Value::UInt)buf.size();
    m["dstlen"] = (Json::Value::UInt)io->data_len;
    m["coder"] = io->meta;
    appendColumnChecksum(columnChecksums_, "POS", buf.data(), buf.size(), (int64_t)io->data_len);
    streamMeta.append(m);
    recordBamFieldStats(pbgzEngine, SAM_POS, (uint32_t)buf.size(), (uint32_t)io->data_len);
    return (int32_t)io->data_len;
}

int32_t BamCodecActuator::encodePnextColumn(Json::Value& streamMeta)
{
    /* SAM archive's PNEXT layout: a record whose mate is the other record of the
       same QNAME group is rebuilt from the mate's POS; only exceptions store a
       delta.  Without this a sorted paired file pays a full position column. */
    struct PnGroup {
        uint32_t count = 0;
        uint32_t line[2] = {0, 0};
    };
    auto validPair = [&](uint32_t r) -> bool {
        return (cols->flag[r] & 0x1u) != 0 && (cols->flag[r] & 0x8u) == 0;
    };
    std::vector<uint32_t> qoff(cols->nRecords, 0);
    {
        uint32_t off = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            qoff[r] = off;
            off += cols->qnameLen[r];
        }
    }
    auto nameOf = [&](uint32_t r) -> const uint8_t* {
        return cols->qname.data() + qoff[r];
    };

    std::unordered_map<std::string_view, PnGroup> groups;
    groups.reserve(cols->nRecords);
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        if (!validPair(r)) {
            continue;
        }
        const std::string_view key((const char*)nameOf(r), cols->qnameLen[r]);
        PnGroup& g = groups[key];
        if (g.count < 2) {
            g.line[g.count] = r;
        }
        ++g.count;
    }

    std::vector<uint32_t> excIdx;
    std::vector<int64_t> excDelta;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const bool hasPnext = cols->nextPos[r] >= 0;
        const bool valid = validPair(r);
        bool rebuildable = false;
        if (valid && hasPnext && cols->qnameLen[r] != 0) {
            const std::string_view key((const char*)nameOf(r), cols->qnameLen[r]);
            const auto it = groups.find(key);
            if (it != groups.end() && it->second.count == 2) {
                const uint32_t mate = (it->second.line[0] == r) ? it->second.line[1]
                                                                : it->second.line[0];
                if (validPair(mate) && cols->nextPos[mate] >= 0 &&
                    cols->nextPos[mate] == cols->pos[r] &&
                    cols->nextPos[r] == cols->pos[mate]) {
                    rebuildable = true;
                }
            }
        }
        if (!rebuildable && (valid || hasPnext)) {
            /* BAM's "no mate" is -1 (SAM renders it as 0). */
            const int64_t delta = hasPnext
                                      ? (int64_t)cols->nextPos[r] - cols->pos[r]
                                      : (int64_t)(-1) - cols->pos[r];
            excIdx.push_back(r);
            excDelta.push_back(delta);
        }
    }

    Json::Value m;
    m["name"] = "PNEXT";
    m["mode"] = "pnext_qname_rebuild";
    m["srclen"] = (Json::Value::UInt)(cols->nextPos.size() * 4);
    m["exceptions"] = (Json::Value::UInt)excIdx.size();
    Json::Value subStreams(Json::arrayValue);
    uint32_t dst = 0;
    if (!excIdx.empty()) {
        std::shared_ptr<coder_io> io =
            makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), "PNEXT exceptions");
        std::shared_ptr<coder> enc =
            makeEncoderOfType(CoderType::BWT_CM, io.get(), false, CoderType::BWT_CM);

        std::vector<uint8_t> excStream;
        excStream.reserve(excIdx.size() * 8 + 16);
        uint32_t prevOrdinal = 0;
        bool sameDelta = true;
        const int64_t firstDelta = excDelta[0];
        for (size_t i = 0; i < excIdx.size(); ++i) {
            putUvarint(excStream, excIdx[i] - prevOrdinal);
            prevOrdinal = excIdx[i];
            if (excDelta[i] != firstDelta) {
                sameDelta = false;
            }
        }
        if (sameDelta) {
            m["exc_delta"] = (Json::Value::UInt64)zigzag64(firstDelta);
        } else {
            for (int64_t d : excDelta) {
                putSvarint(excStream, d);
            }
        }
        enc->encode_line(excStream.data(), (uint32_t)excStream.size());
        enc->encode_flush();
        if (io->err != coder_io::IO_OK) {
            LOG_ERROR("BAM PNEXT: exception stream overflow");
            return -1;
        }
        outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);
        dst = (uint32_t)io->data_len;

        Json::Value sub;
        sub["srclen"] = (Json::Value::UInt)excStream.size();
        sub["dstlen"] = (Json::Value::UInt)io->data_len;
        sub["coder"] = io->meta;
        subStreams.append(sub);
    }
    m["dstlen"] = (Json::Value::UInt)dst;
    m["streams"] = subStreams;

    /* Canonical payload for the block aggregate: the reconstructed PNEXT column. */
    std::vector<uint8_t> canon;
    canon.reserve(cols->nextPos.size() * 2);
    int64_t prev = 0;
    for (size_t i = 0; i < cols->nextPos.size(); ++i) {
        putSvarint(canon, (int64_t)cols->nextPos[i] - prev);
        prev = cols->nextPos[i];
    }
    appendColumnChecksum(columnChecksums_, "PNEXT", canon.data(), canon.size(),
                         (int64_t)dst);
    streamMeta.append(m);
    recordBamFieldStats(pbgzEngine, SAM_PNEXT, (uint32_t)(cols->nextPos.size() * 4), dst);
    return (int32_t)dst;
}

int32_t BamCodecActuator::encodeTlenColumn(Json::Value& streamMeta)
{
    /* TLEN is stored as exceptions unless plain varints are smaller; paired reads with an in-block mate are reconstructed. */
    std::vector<uint32_t> span(cols->nRecords, 0);
    {
        size_t cOff = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            span[r] = bamCigRefSpan(cols->cigar.data() + cOff, cols->cigarLen[r]);
            cOff += cols->cigarLen[r];
        }
    }
    std::map<std::pair<int64_t, int64_t>, uint32_t> mateMap;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const int64_t p = cols->pos[r];
        const int64_t np = cols->nextPos[r];
        if (p >= 0 && np >= 0)
            mateMap[{p, np}] = r;
    }
    std::vector<uint32_t> mateIdx(cols->nRecords, cols->nRecords);
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        auto it = mateMap.find({cols->nextPos[r], cols->pos[r]});
        if (it != mateMap.end()) {
            mateIdx[r] = it->second;
        }
    }
    auto computeFor = [&](uint32_t r, bool minusOne) -> int32_t {
        const uint32_t m = mateIdx[r];
        const uint32_t ms = (m < cols->nRecords) ? span[m] : 0;
        return bamTlenCompute(cols->flag[r], cols->refId[r], cols->pos[r],
                              cols->nextRefId[r], cols->nextPos[r],
                              span[r], ms, minusOne);
    };
    std::vector<int32_t> calcM1(cols->nRecords), calcP(cols->nRecords);
    uint64_t convM1 = 0, convP = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const int32_t v = cols->tlen[r];
        const int32_t a = computeFor(r, true);
        const int32_t b = computeFor(r, false);
        calcM1[r] = a;
        calcP[r] = b;
        if (a == v) convM1++;
        if (b == v) convP++;
    }
    const bool minusOne = (convM1 >= convP);

    std::vector<uint32_t> excLines;
    std::vector<int32_t> excVals;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const int32_t v = cols->tlen[r];
        if ((minusOne ? calcM1[r] : calcP[r]) != v) {
            excLines.push_back(r);
            excVals.push_back(v);
        }
    }
    if (excLines.empty()) {
        bool allZero = true;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            if (cols->tlen[r] != 0) {
                allZero = false;
                break;
            }
        }
        if (allZero) {
            return 0;
        }
    }
    /* The SAM layout always keeps the exception form (the convention is a
       per-block vote); only blocks with no exceptions carry a one-byte marker. */
    std::vector<uint8_t> opt;
    opt.push_back((uint8_t)(minusOne ? 1 : 0));
    uint32_t prevLine = 0;
    for (size_t i = 0; i < excLines.size(); ++i) {
        putUvarint(opt, excLines[i] - prevLine);
        prevLine = excLines[i];
        putSvarint(opt, excVals[i]);
    }
    return encodeColumn(SAM_TLEN, CoderType::BWT_CM, opt.data(), opt.size(),
                        streamMeta, "TLEN_R", "rebuild");
}

int32_t BamCodecActuator::encodeCigarText(Json::Value& streamMeta)
{
    /* The SAM archive writes CIGAR as text, one record per line through a
       line-mode coder.  The binary op/count pair is larger on short reads. */
    auto opChar = [](uint32_t op) -> char {
        switch (op) {
            case 0: return 'M';
            case 1: return 'I';
            case 2: return 'D';
            case 3: return 'N';
            case 4: return 'S';
            case 5: return 'H';
            case 6: return 'P';
            case 7: return '=';
            case 8: return 'X';
            default: return '?';
        }
    };

    std::shared_ptr<coder_io> io =
        makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), "CIGAR");
    std::shared_ptr<coder> coder =
        makeBamFieldEncoder(SAM_CIGAR, CoderType::BWT_CM, io.get(), true);

    std::vector<uint8_t> allText;
    allText.reserve((size_t)cols->cigar.size() * 5 + cols->nRecords);
    size_t cOff = 0;
    std::string line;
    line.reserve(128);
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t nOps = cols->cigarLen[r];
        line.clear();
        for (uint32_t k = 0; k < nOps; ++k) {
            const uint32_t v = cols->cigar[cOff + k];
            appendDecimalU32(line, cigLen(v));
            line.push_back(opChar(cigOp(v)));
        }
        cOff += nOps;
        if (line.empty()) {
            line.push_back('*');
        }
        line.push_back('\t');
        allText.insert(allText.end(), line.begin(), line.end());
        coder->encode_line((const uint8_t*)line.data(), (uint32_t)line.size());
    }
    coder->encode_flush();
    if (io->err != coder_io::IO_OK) {
        LOG_ERROR("BAM CIGAR: encode overflow");
        return -1;
    }
    outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);

    Json::Value m;
    m["name"] = "CIGAR";
    m["mode"] = "cigar-text";
    m["srclen"] = (Json::Value::UInt)allText.size();
    m["dstlen"] = (Json::Value::UInt)io->data_len;
    m["coder"] = io->meta;
    appendColumnChecksum(columnChecksums_, "CIGAR", allText.data(), allText.size(),
                         io->data_len);
    streamMeta.append(m);
    recordBamFieldStats(pbgzEngine, SAM_CIGAR, (uint32_t)allText.size(),
                        (uint32_t)io->data_len);
    return (int32_t)io->data_len;
}

int32_t BamCodecActuator::encodeCigarColumn(Json::Value& streamMeta)
{
    if (compressMode() == PBGZ_MODE_DEFAULT) {
        return encodeCigarText(streamMeta);
    }
    /* One varint per BAM cigar op, plus the per-record op count as its own column. */
    std::vector<uint8_t> buf;
    buf.reserve(cols->cigar.size() * 2);
    for (size_t i = 0; i < cols->cigar.size(); ++i) {
        putUvarint(buf, cols->cigar[i]);
    }

    std::vector<uint8_t> lens;
    lens.reserve(cols->cigarLen.size() * 2);
    for (size_t i = 0; i < cols->cigarLen.size(); ++i) {
        putUvarint(lens, cols->cigarLen[i]);
    }
    if (encodeColumn(SAM_FIELD_COUNT, CoderType::BWT_CM, lens.data(), lens.size(), streamMeta, "CIGAR_N", "varint", SAM_CIGAR) < 0) {
        return -1;
    }
    return encodeColumn(SAM_CIGAR, CoderType::BWT_CM, buf.data(), buf.size(), streamMeta, "CIGAR", "varint");
}

int32_t BamCodecActuator::encodeLseqColumn(Json::Value& streamMeta)
{
    if (compressMode() != PBGZ_MODE_DEFAULT) {
        /* Fast keeps the plain length column. */
        std::vector<uint8_t> stream;
        stream.reserve(cols->lSeq.size() * 2);
        for (size_t i = 0; i < cols->lSeq.size(); ++i) {
            putUvarint(stream, cols->lSeq[i]);
        }
        return encodeColumn(SAM_FIELD_COUNT, CoderType::BWT_CM, stream.data(), stream.size(),
                            streamMeta, "L_SEQ", "varint", SAM_SEQ);
    }

    /* SAM archive's baselen: the CIGAR implies M/I/S/=/X, so only records
       whose real length differs need to carry it. */
    std::vector<uint32_t> excLine;
    std::vector<uint32_t> excLen;
    size_t cOff = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t nOps = cols->cigarLen[r];
        uint32_t derived = 0;
        for (uint32_t k = 0; k < nOps; ++k) {
            const uint32_t v = cols->cigar[cOff + k];
            const uint32_t op = cigOp(v);
            if (op == 0 || op == 1 || op == 4 || op == 7 || op == 8) {
                derived += cigLen(v);
            }
        }
        cOff += nOps;
        if (derived != (uint32_t)cols->lSeq[r]) {
            excLine.push_back(r);
            excLen.push_back(cols->lSeq[r]);
        }
    }

    std::vector<uint8_t> blob;
    blob.reserve(excLine.size() * 4 + 1);
    uint32_t prev = 0;
    for (uint32_t r : excLine) {
        putUvarint(blob, r - prev);
        prev = r;
    }
    for (uint32_t len : excLen) {
        putUvarint(blob, len);
    }
    if (blob.empty()) {
        /* A one-byte marker keeps a stream (and its meta) in the block. */
        blob.push_back(0);
    }
    /* SAM's baselen stream is always BWT (it is too small for coder_fc). */
    if (encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, blob.data(), blob.size(), streamMeta,
                          "L_SEQ", "derived") < 0) {
        return -1;
    }
    streamMeta[streamMeta.size() - 1]["count"] = (Json::Value::UInt)excLine.size();
    return 0;
}

int32_t BamCodecActuator::finishSeqColumn(int32_t rc, Json::Value& streamMeta)
{
    if (rc >= 0) {
        const int32_t e = encodeSeqExceptions(streamMeta);
        if (e < 0) {
            return e;
        }
    }
    return rc;
}

bool BamCodecActuator::blockCanUseReference(bool noRef, int64_t refMaxBase) const
{
    bool anyRef = false;
    {
        size_t cOff = 0;
        for (uint32_t r = 0; r < cols->nRecords && !anyRef; ++r) {
            const uint32_t nOps = cols->cigarLen[r];
            const uint32_t len = (uint32_t)cols->lSeq[r];
            if (len == 0 || noRef) { cOff += nOps; continue; }
            int64_t cs, rb;
            uint32_t rc;
            if (seqRefEligible(cols->flag[r], cols->refId[r], cols->pos[r],
                               cols->cigar.data() + cOff, nOps, (int32_t)len,
                               cs, rb, rc)) {
                if (rb + (int64_t)rc + 8 <= refMaxBase)
                    anyRef = true;
            }
            cOff += nOps;
        }
    }
    return anyRef;
}

int32_t BamCodecActuator::selectNoRefLayout(const std::vector<uint8_t>& codes,
                                            CoderType rawCoder)
{
    /* Both layouts carry the same four symbols; they differ only in how N /
       non-ACGT bases travel (inline vs a position list).  The per-block trial
       cost two extra whole-block coder_fc passes (+ a third for the real
       encode), i.e. ~3x the SAM path's SEQ cost, while the size difference is
       a fraction of a percent (ERR14949932: ascii won 305 of 335 blocks and
       totalled 18,846,281 vs 18,962,439 bytes).  Decide it once for the file
       instead: the first block that has data trials both layouts, every later
       block encodes straight into the chosen one. */
    auto decide = [&]() -> int32_t {
        if (seqExcPos_.empty()) {
            return 0;
        }
        const uint32_t trialLen =
            (uint32_t)(cols->seq.size() <= (4u << 20) ? cols->seq.size() : (4u << 20));
        uint32_t asciiDst = 0, codeDst = 0, nDst = 0;
        uint64_t trialUs = 0;
        const auto noRefTrialT0 = pbgzprof::nowOrZero();
        const bool tried =
            seqTrialCoder(rawCoder, cols->seq.data(), trialLen,
                          engineCompressLevel(), false, asciiDst, trialUs) &&
            seqTrialCoder(rawCoder, codes.data(), trialLen,
                          engineCompressLevel(), false, codeDst, trialUs);
        int32_t layout = 0;
        if (tried) {
            std::vector<uint8_t> nblob;
            uint32_t prev = 0;
            for (uint32_t p : seqExcPos_) {
                if (p >= trialLen) {
                    break;
                }
                putUvarint(nblob, p - prev);
                prev = p;
            }
            if (!nblob.empty()) {
                uint32_t nd = 0;
                uint64_t nu = 0;
                if (seqTrialCoder(CoderType::BWT_CM, nblob.data(),
                                  (uint32_t)nblob.size(), engineCompressLevel(),
                                  false, nd, nu)) {
                    nDst = nd;
                } else {
                    nDst = (uint32_t)nblob.size();
                }
            }
            LOG_DEBUG("SEQRAW block=%ld recs=%u ascii=%u codes=%u npos=%u layout=%s",
                      (long)inBlockPtr->getBlockId(), cols->nRecords, asciiDst,
                      codeDst, nDst,
                      (asciiDst + 32 < codeDst + nDst) ? "ascii" : "codes");
            layout = (asciiDst + 32 < codeDst + nDst) ? 0 : 1;
        }
        pbgzprof::addSince(pbgzprof::SEQ_NOREF_TRIAL, noRefTrialT0);
        return layout;
    };

    PreprocessInfo* noRefPre =
        (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfoMut() : nullptr;
    if (noRefPre == nullptr) {
        return decide();
    }

    const int64_t rawBlockId = (inBlockPtr != nullptr) ? inBlockPtr->getBlockId() : -1;
    const uint32_t blockId =
        (rawBlockId >= 0) ? (uint32_t)rawBlockId : UINT32_MAX;

    /* Order the file-level trial by block id.  A block that needs the layout waits
       until every lower-numbered block has finished, so the lowest-id block that
       reaches this point always makes the decision; thread scheduling cannot change
       the chosen layout. */
    std::unique_lock<std::mutex> lock(noRefPre->seqNoRefMutex);
    int32_t noRefLayout = noRefPre->seqNoRefLayout.load(std::memory_order_relaxed);
    if (noRefLayout >= 0) {
        return noRefLayout;
    }
    auto allLowerBlocksDone = [&]() -> bool {
        if (blockId == UINT32_MAX) {
            return true;
        }
        for (uint32_t id = 0; id < blockId; ++id) {
            if (noRefPre->seqNoRefDoneBlocks.find(id) ==
                noRefPre->seqNoRefDoneBlocks.end()) {
                return false;
            }
        }
        return true;
    };
    noRefPre->seqNoRefCv.wait(lock, [&] {
        return noRefPre->seqNoRefLayout.load(std::memory_order_relaxed) >= 0 ||
               allLowerBlocksDone();
    });
    noRefLayout = noRefPre->seqNoRefLayout.load(std::memory_order_relaxed);
    if (noRefLayout < 0) {
        noRefLayout = decide();
        noRefPre->seqNoRefLayout.store(noRefLayout, std::memory_order_relaxed);
        noRefPre->seqNoRefCv.notify_all();
    }
    return noRefLayout;
}

int32_t BamCodecActuator::encodeSeqNoRefRaw(Json::Value& meta)
{
                seqExcPos_.clear();
                seqExcCh_.clear();
                /* Most BAM blocks are pure ACGT.  Do not allocate/copy a full codes
                   vector before knowing an exception exists; the empty-case path
                   still calls selectNoRefLayout to publish the file-level layout. */
                bool hasExc = false;
                bool hasN = false;
                for (uint8_t ch : cols->seq) {
                    if (ch == (uint8_t)'N' || ch == (uint8_t)'n') {
                        hasExc = true;
                        hasN = true;
                        break;
                    }
                    if (!bamIsActg(ch)) {
                        hasExc = true;
                    }
                }
                uint32_t maxSeqLen = 0;
                bool allUnmapped = true;
                for (uint32_t r = 0; r < cols->nRecords; ++r) {
                    const uint32_t l = (uint32_t)cols->lSeq[r];
                    if (l > maxSeqLen) maxSeqLen = l;
                    if ((cols->flag[r] & 0x4u) == 0) allUnmapped = false;
                }
                const bool shortReads = maxSeqLen > 0 && maxSeqLen <= 512;
                const bool fastCandidate = shortReads && allUnmapped;
                std::vector<uint8_t> codes;
                if (hasExc) {
                    codes.reserve(cols->seq.size());
                    for (size_t i = 0; i < cols->seq.size(); ++i) {
                        const uint8_t ch = cols->seq[i];
                        if (bamIsActg(ch)) {
                            codes.push_back(bamActgCode(ch));
                        } else {
                            seqExcPos_.push_back((uint32_t)i);
                            seqExcCh_.push_back(ch);
                            codes.push_back(0);
                        }
                    }
                }
                if (cols->seq.empty()) {
                    markSeqProbeDoneForBlock();
                    return 0;
                }
                CoderType rawCoder = CoderType::FC;
                bool noPack = false;
                if (compressMode() == PBGZ_MODE_DEFAULT && engineCompressLevel() < 9 &&
                    !hasN) {
                    /* BAM no-ref raw SEQ uses the same per-block probe as SAM.  BAM files
                       are BGZF-compressed and roughly half the byte size of their SAM text,
                       so scale the file size before applying SAM's 8 GiB large-file tier. */
                    const PreprocessInfo* preInfo =
                        (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
                    uint64_t decisionBytes = 0;
                    if (preInfo != nullptr) {
                        const uint64_t rawBytes = preInfo->inputTotalBytes;
                        decisionBytes = (rawBytes > (UINT64_MAX / kBamToSamSizeScale))
                                            ? UINT64_MAX
                                            : rawBytes * kBamToSamSizeScale;
                    }
                    rawCoder = chooseSeqMatchCoder(cols->seq.data(), (uint32_t)cols->seq.size(),
                                                   engineCompressLevel(), fastCandidate,
                                                   (uint64_t)inBlockPtr->getBlockId(), noPack,
                                                   true, decisionBytes);
                } else {
                    markSeqProbeDoneForBlock();
                }
                if (rawCoder == CoderType::FC &&
                    (cols->seq.size() <= kBamFcMin || cols->seq.size() >= FC_MAX_LEN)) {
                    rawCoder = CoderType::BWT_CM;
                }
                int32_t noRefLayout = selectNoRefLayout(codes, rawCoder);
                const auto noRefEncT0 = pbgzprof::nowOrZero();
                int32_t rc;
                if (noRefLayout == 0) {
                    rc = encodeTypedColumn(SAM_SEQ, rawCoder, cols->seq.data(), cols->seq.size(),
                                           meta, "SEQ", "bytes", noPack,
                                           rawCoder == CoderType::FC && !shortReads);
                } else {
                    if (codes.empty() && !cols->seq.empty()) {
                        codes.reserve(cols->seq.size());
                        for (uint8_t ch : cols->seq) {
                            codes.push_back(bamIsActg(ch) ? bamActgCode(ch) : 0);
                        }
                    }
                    rc = encodeTypedColumn(SAM_SEQ, rawCoder, codes.data(), codes.size(), meta,
                                           "SEQ", "bytes", noPack,
                                           rawCoder == CoderType::FC && !shortReads);
                    if (rc >= 0) {
                        meta[meta.size() - 1]["codes"] = (Json::Value::UInt)1;
                        if (encodeSeqExceptions(meta) < 0) {
                            return -1;
                        }
                    }
                }
                pbgzprof::addSince(pbgzprof::SEQ_NOREF_ENCODE, noRefEncT0);
                return rc;
}

void BamCodecActuator::buildSeqReferenceDiff(bool noRef, int64_t refMaxBase, bool xorPayload,
                                             bool codeRaw, bool splitIns,
                                             std::vector<uint8_t>& diff,
                                             std::vector<uint8_t>& diffRaw,
                                             std::vector<uint8_t>& insBuf,
                                             std::vector<uint8_t>& refRecord)
{
    const auto seqPrepT0 = pbgzprof::nowOrZero();
    diff.reserve(cols->seq.size());
    std::vector<uint8_t> refBuf;
    const uint8_t* const actgCode = kBamActgCodeTable.data();
    size_t sOff = 0;
    size_t cOff = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t len = (uint32_t)cols->lSeq[r];
        const uint32_t nOps = cols->cigarLen[r];
        const uint32_t* ops = cols->cigar.data() + cOff;
        int64_t chrStart = -1, refBase = -1;
        uint32_t refConsumed = 0;
        bool canRef = false;
        if (len > 0 && !noRef) {
            canRef = seqRefEligible(cols->flag[r], cols->refId[r], cols->pos[r],
                                    ops, nOps, (int32_t)len,
                                    chrStart, refBase, refConsumed);
            if (canRef && (refBase + (int64_t)refConsumed + 8 > refMaxBase))
                canRef = false;
            if (canRef) {
                /* Mark the reference span this record matched against, or decompression rebuilds SEQ from a zeroed reference. */
                pRefeGene->updateMatchedGene((uint64_t)refBase, refConsumed);
            }
        }
        refRecord[r] = canRef ? 1 : 0;
        uint32_t rd = 0;
        int64_t rl = canRef ? refBase : 0;
        for (uint32_t oi = 0; oi < nOps; ++oi) {
            const uint32_t op = cigOp(ops[oi]);
            uint32_t n = cigLen(ops[oi]);
            switch (op) {
            case 0: case 7: case 8: { /* M = X */
                if (rd + n > len) n = len - rd;
                if (canRef) {
                    if (refBuf.size() < (size_t)n + 4) refBuf.resize(n + 4);
                    pRefeGene->getStretch2Bits1Char(refBuf.data(), n, (uint64_t)rl);
                    const size_t at = diff.size();
                    diff.resize(at + n);
                    uint8_t* const dst = diff.data() + at;
                    const uint8_t* const src = cols->seq.data() + sOff + rd;
                    if (xorPayload) {
                        for (uint32_t k = 0; k < n; ++k) {
                            const uint8_t ch = src[k];
                            const uint8_t code = actgCode[ch];
                            if (code != 0xFF) {
                                dst[k] = (uint8_t)(code ^ (refBuf[k] & 3));
                            } else {
                                seqExcPos_.push_back((uint32_t)(sOff + rd + k));
                                seqExcCh_.push_back(ch);
                                dst[k] = 0;
                            }
                        }
                    } else {
                        for (uint32_t k = 0; k < n; ++k) {
                            const uint8_t ch = src[k];
                            const uint8_t code = actgCode[ch];
                            if (code != 0xFF) {
                                dst[k] = (ch == (uint8_t)kBamRefActg4[refBuf[k] & 3])
                                             ? 0 : ch;
                            } else {
                                seqExcPos_.push_back((uint32_t)(sOff + rd + k));
                                seqExcCh_.push_back(ch);
                                dst[k] = 0;
                            }
                        }
                    }
                    rl += n;
                } else {
                    const size_t at = diffRaw.size();
                    diffRaw.resize(at + n);
                    uint8_t* const dst = diffRaw.data() + at;
                    const uint8_t* const src = cols->seq.data() + sOff + rd;
                    if (codeRaw) {
                        for (uint32_t k = 0; k < n; ++k) {
                            const uint8_t ch = src[k];
                            const uint8_t code = actgCode[ch];
                            if (code != 0xFF) {
                                dst[k] = code;
                            } else {
                                seqExcPos_.push_back((uint32_t)(sOff + rd + k));
                                seqExcCh_.push_back(ch);
                                dst[k] = 0;
                            }
                        }
                    } else {
                        memcpy(dst, src, n);
                    }
                }
                rd += n;
                break;
            }
            case 1: case 4: { /* I S */
                if (rd + n > len) n = len - rd;
                if (canRef) {
                    std::vector<uint8_t>& target = splitIns ? insBuf : diff;
                    const size_t at = target.size();
                    target.resize(at + n);
                    uint8_t* const dst = target.data() + at;
                    const uint8_t* const src = cols->seq.data() + sOff + rd;
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = src[k];
                        const uint8_t code = actgCode[ch];
                        if (code != 0xFF) {
                            dst[k] = xorPayload ? code : ch;
                        } else {
                            seqExcPos_.push_back((uint32_t)(sOff + rd + k));
                            seqExcCh_.push_back(ch);
                            dst[k] = 0;
                        }
                    }
                } else {
                    const size_t at = diffRaw.size();
                    diffRaw.resize(at + n);
                    uint8_t* const dst = diffRaw.data() + at;
                    const uint8_t* const src = cols->seq.data() + sOff + rd;
                    if (codeRaw) {
                        for (uint32_t k = 0; k < n; ++k) {
                            const uint8_t ch = src[k];
                            const uint8_t code = actgCode[ch];
                            if (code != 0xFF) {
                                dst[k] = code;
                            } else {
                                seqExcPos_.push_back((uint32_t)(sOff + rd + k));
                                seqExcCh_.push_back(ch);
                                dst[k] = 0;
                            }
                        }
                    } else {
                        memcpy(dst, src, n);
                    }
                }
                rd += n;
                break;
            }
            case 2: case 3: /* D N */
                if (canRef) rl += n;
                break;
            default:
                break;
            }
        }
        while (rd < len) {
            if (canRef) {
                const uint8_t ch = cols->seq[sOff + rd];
                if (bamIsActg(ch)) {
                    diff.push_back(xorPayload ? bamActgCode(ch) : ch);
                } else {
                    seqExcPos_.push_back((uint32_t)(sOff + rd));
                    seqExcCh_.push_back(ch);
                    diff.push_back(0);
                }
            } else {
                const uint8_t ch = cols->seq[sOff + rd];
                if (codeRaw) {
                    if (bamIsActg(ch)) {
                        diffRaw.push_back(bamActgCode(ch));
                    } else {
                        seqExcPos_.push_back((uint32_t)(sOff + rd));
                        seqExcCh_.push_back(ch);
                        diffRaw.push_back(0);
                    }
                } else {
                    diffRaw.push_back(ch);
                }
            }
            ++rd;
        }
        sOff += len;
        cOff += nOps;
    }
    pbgzprof::addSince(pbgzprof::SEQ_PREP, seqPrepT0);}

void BamCodecActuator::mergeSeqDiffInOrder(std::vector<uint8_t>& diff,
                                           std::vector<uint8_t>& diffRaw,
                                           const std::vector<uint8_t>& refRecord)
{
    if (!diffRaw.empty()) {
        if (diff.empty()) {
            diff = std::move(diffRaw);
        } else {
            /* Restore record order before the single-stream layouts. */
            std::vector<uint8_t> merged;
            merged.reserve(diff.size() + diffRaw.size());
            size_t a = 0, b = 0;
            for (uint32_t r = 0; r < cols->nRecords; ++r) {
                const size_t n = cols->lSeq[r];
                if (refRecord[r]) {
                    merged.insert(merged.end(), diff.begin() + a, diff.begin() + a + n);
                    a += n;
                } else {
                    merged.insert(merged.end(), diffRaw.begin() + b,
                                  diffRaw.begin() + b + n);
                    b += n;
                }
            }
            diff = std::move(merged);
        }
    }
}

int32_t BamCodecActuator::encodeSeqColumnRef(Json::Value& streamMeta)
{
    seqExcPos_.clear();
    seqExcCh_.clear();
    PreprocessInfo* probePre = preprocessInfoMut();
    const int64_t probeRawBid =
        (inBlockPtr != nullptr) ? inBlockPtr->getBlockId() : -1;
    const uint32_t probeBid =
        (probeRawBid >= 0 && (uint64_t)probeRawBid <= (uint64_t)UINT32_MAX)
            ? (uint32_t)probeRawBid
            : UINT32_MAX;
    struct SeqProbeGuard {
        PreprocessInfo* pre;
        uint32_t bid;
        ~SeqProbeGuard()
        {
            if (pre != nullptr && bid != UINT32_MAX) {
                pre->markSeqProbeBlockDone(bid);
            }
        }
    } seqProbeGuard{probePre, probeBid};
    /* seqRefEligible addresses the reference by @SQ index, so only use it when the FASTA matches the header; else fall to the raw path. */
    const bool noRef = !referenceUsableForSeq();
    const int64_t refMaxBase = noRef ? 0 : ((int64_t)pRefeGene->getSquashLength() << 2);
    const bool anyRef = blockCanUseReference(noRef, refMaxBase);
    /* Once this block can no longer reach selectNoRefLayout(), release higher-id blocks
       waiting for the file-level SEQ layout decision.  Waiting for the whole block kept
       the last block's layout trial behind the other blocks' QUAL/OPTION work. */
    auto markSeqLayoutSettled = [this]() {
        PreprocessInfo* pre = preprocessInfoMut();
        if (pre != nullptr && inBlockPtr != nullptr && inBlockPtr->getBlockId() >= 0) {
            pre->markSeqNoRefBlockDone((uint32_t)inBlockPtr->getBlockId());
        }
    };

    if (!anyRef) {
        if (compressMode() == PBGZ_MODE_DEFAULT) {
            if (noRef) {
                std::vector<SeqConsensusWindow> windows;
                const auto consT0 = pbgzprof::nowOrZero();
                const bool haveCons = buildBamConsensus(windows);
                pbgzprof::addSince(pbgzprof::SEQ_MATCH_CONSENSUS, consT0);
                if (haveCons) {
                    markSeqLayoutSettled();
                    LOG_INFO("BAM SEQ block %lld coded against %zu own-consensus window(s)",
                             (long long)inBlockPtr->getBlockId(), windows.size());
                    return encodeSeqConsensus(windows, streamMeta);
                }
            }
            const int32_t rc = encodeSeqNoRefRaw(streamMeta);
            markSeqLayoutSettled();
            return rc;
        }
        markSeqLayoutSettled();
        markSeqProbeDoneForBlock();
        return encodeRawBwtColumn(SAM_SEQ, cols->seq.data(), cols->seq.size(),
                                  streamMeta, "SEQ");
    }
    markSeqLayoutSettled();
    if (pbgzEngine != nullptr) {
        pbgzEngine->markReferenceUsed();
    }

    const bool xorPayload = (compressMode() == PBGZ_MODE_DEFAULT);
    const PreprocessInfo* preInfo = (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
    const bool splitIns = xorPayload && anyRef && preInfo != nullptr &&
                          preInfo->seqSplitMode.load(std::memory_order_relaxed) == 1;
    std::vector<uint8_t> diff;
    std::vector<uint8_t> diffRaw;
    std::vector<uint8_t> insBuf;
    std::vector<uint8_t> refRecord(cols->nRecords, 0);
    /* Keep the raw records' ASCII bases (including N) in the raw stream, as the SAM
       path does.  Only the reference-coded half uses 2-bit XOR codes; the stream
       `codes` flag turns <=3 into bases for that half and passes >=4 through, so raw
       N bases stay inline instead of paying for a position/exception stream. */
    const bool codeRaw = false;
    buildSeqReferenceDiff(noRef, refMaxBase, xorPayload, codeRaw, splitIns,
                          diff, diffRaw, insBuf, refRecord);

    const CoderType matchCoder = seqMatchStreamCoder();
    /* The BAM preprocessing verdict may select order-1 when a reference is present.
       For the legacy whole-diff fallback we want the same FC stream the SAM path used
       for reference-coded blocks at levels < 9; order-1 can be much worse on the mixed
       diff payload (e.g. ctvt_5T1 l5: +15 MB SEQ). */
    CoderType legacyCoder = matchCoder;
    if (engineCompressLevel() < 9 &&
        (legacyCoder == CoderType::ARITH_K || legacyCoder == CoderType::ARITH_CTX)) {
        legacyCoder = CoderType::FC;
    }
    if (compressMode() == PBGZ_MODE_DEFAULT && !diff.empty() && !diffRaw.empty() && !splitIns) {
        /* Mirror the SAM path's per-block layout choice: try the legacy whole-diff
           stream and the raw-split layout, and keep the raw split only when it is
           clearly smaller.  The split layout pins its match stream to BWT_CM, which
           can be materially worse than the file-level FC coder on dense mismatch
           blocks (e.g. ctvt/K27ac once the reference is usable). */
        std::vector<uint8_t> mergedDiff = diff;
        std::vector<uint8_t> mergedRaw = diffRaw;
        mergeSeqDiffInOrder(mergedDiff, mergedRaw, refRecord);
        const SeqRleSplit fullRle =
            splitSeqMatchStream(mergedDiff.data(), (uint32_t)mergedDiff.size());
        uint32_t nBases = 0;
        /* Count N over the whole block, including raw records: the SAM gate uses the
           pre-analysis N count, not only the N positions that became SEQ exceptions
           (with raw ASCII in codeRaw=false mode, raw N bases stay inline). */
        for (uint8_t ch : cols->seq) {
            if (ch == 'N' || ch == 'n') {
                ++nBases;
            }
        }
        /* The SAM path only considers the raw split when the mixed stream is not RLE
           and N positions are present (or at level 9).  Keep that gate so files that
           previously matched the SAM layout are not changed gratuitously. */
        const bool rawSplitCandidate =
            !fullRle.useRle && (nBases != 0 || engineCompressLevel() >= 9);
        if (!rawSplitCandidate) {
            return finishSeqColumn(
                encodeSeqDiffColumn(mergedDiff, streamMeta, xorPayload, legacyCoder, nullptr, true),
                streamMeta);
        }
        RoughIOBlock scratch((size_t)std::max(cols->seq.size(), (size_t)65536) + (1u << 20));
        RoughIOBlock* savedOut = outBlockPtr;
        const std::string savedChecks = columnChecksums_;
        const bool savedSuppress = suppressFieldStats_;
        suppressFieldStats_ = true;
        auto encodeCandidate = [&](bool useSplit, Json::Value& candidateMeta,
                                   std::string& candidateChecks,
                                   std::vector<uint8_t>& candidateBytes) -> int32_t {
            scratch.reset();
            outBlockPtr = &scratch;
            columnChecksums_.clear();
            const int32_t rc =
                useSplit
                    ? encodeSeqSplitDiffColumn(diff, diffRaw, candidateMeta, matchCoder, nullptr,
                                               true)
                    : encodeSeqDiffColumn(mergedDiff, candidateMeta, xorPayload, legacyCoder,
                                          nullptr, true, /*allowCoderProbe=*/false);
            candidateChecks = columnChecksums_;
            const int64_t len = scratch.getDataLen();
            if (rc >= 0 && len > 0) {
                candidateBytes.assign(scratch.getBuffer(), scratch.getBuffer() + len);
            } else {
                candidateBytes.clear();
            }
            outBlockPtr = savedOut;
            return rc;
        };
        Json::Value legacyMeta(Json::arrayValue);
        Json::Value splitMeta(Json::arrayValue);
        std::string legacyChecks;
        std::string splitChecks;
        std::vector<uint8_t> legacyBytes;
        std::vector<uint8_t> splitBytes;
        const int32_t legacyRc = encodeCandidate(false, legacyMeta, legacyChecks, legacyBytes);
        const int32_t splitRc =
            legacyRc >= 0 ? encodeCandidate(true, splitMeta, splitChecks, splitBytes) : legacyRc;
        outBlockPtr = savedOut;
        suppressFieldStats_ = savedSuppress;
        columnChecksums_ = savedChecks;
        if (legacyRc < 0 && splitRc < 0) {
            return legacyRc;
        }
        const bool chooseSplit =
            legacyRc < 0 ||
            (splitRc >= 0 && splitBytes.size() + 256 < legacyBytes.size());
        Json::Value& chosenMeta = chooseSplit ? splitMeta : legacyMeta;
        const std::string& chosenChecks = chooseSplit ? splitChecks : legacyChecks;
        const std::vector<uint8_t>& chosenBytes = chooseSplit ? splitBytes : legacyBytes;
        const int64_t at = savedOut->getDataLen();
        if (at + (int64_t)chosenBytes.size() > (int64_t)savedOut->getBufferSize()) {
            if (0 != savedOut->ensureCapacity((size_t)at + chosenBytes.size() + 4096)) {
                return -1;
            }
        }
        memcpy(savedOut->getBuffer() + at, chosenBytes.data(), chosenBytes.size());
        savedOut->setDataLen(at + (int64_t)chosenBytes.size());
        columnChecksums_ += chosenChecks;
        for (Json::Value::ArrayIndex si = 0; si < chosenMeta.size(); ++si) {
            const Json::Value& sm = chosenMeta[si];
            streamMeta.append(sm);
            recordBamFieldStats(pbgzEngine, SAM_SEQ, sm["srclen"].asUInt(),
                                sm["dstlen"].asUInt());
        }
        return finishSeqColumn((int32_t)savedOut->getDataLen(), streamMeta);
    }
    if (compressMode() == PBGZ_MODE_DEFAULT && !diff.empty() && !diffRaw.empty()) {
        return finishSeqColumn(encodeSeqSplitDiffColumn(diff, diffRaw, streamMeta, matchCoder,
                                                        splitIns ? &insBuf : nullptr, true),
                               streamMeta);
    }
    if (!diffRaw.empty()) {
        mergeSeqDiffInOrder(diff, diffRaw, refRecord);
    }
    return finishSeqColumn(encodeSeqDiffColumn(diff, streamMeta, xorPayload, matchCoder,
                                               splitIns ? &insBuf : nullptr,
                                               compressMode() == PBGZ_MODE_DEFAULT),
                           streamMeta);
}

int32_t BamCodecActuator::encodeSeqExceptions(Json::Value& streamMeta)
{
    if (seqExcPos_.empty()) {
        return 0;
    }
    /* Split N positions from the (rare) other non-ACGT characters, like the SAM path:
       N has its own position stream with a per-block layout choice. */
    std::vector<uint32_t> npos;
    std::vector<uint32_t> xpos;
    std::vector<uint8_t> xch;
    npos.reserve(seqExcPos_.size());
    for (size_t i = 0; i < seqExcPos_.size(); ++i) {
        const uint8_t ch = seqExcCh_[i];
        if (ch == 'N' || ch == 'n') {
            npos.push_back(seqExcPos_[i]);
        } else {
            xpos.push_back(seqExcPos_[i]);
            xch.push_back(ch);
        }
    }

    auto encodeBlob = [&](const std::vector<uint8_t>& blob, std::vector<uint8_t>& out,
                          Json::Value& coderMeta) -> uint32_t {
        if (blob.empty()) {
            return 0;
        }
        std::vector<uint8_t> buf(blob.size() * 2 + (1u << 16));
        coder_err_sink sink;
        coder_io io(buf.data(), (int32_t)buf.size(), &sink, "SEQ exceptions");
        CoderFactory::applyLevel(&io, CoderType::BWT_CM, engineCompressLevel());
        std::shared_ptr<coder> enc = CoderFactory::makeEncoder(CoderType::BWT_CM, &io);
        if (enc == nullptr) {
            return 0;
        }
        enc->encode_line(blob.data(), (uint32_t)blob.size());
        enc->encode_flush();
        if (!sink.ok() || io.data_len <= 0) {
            return 0;
        }
        out.assign(buf.data(), buf.data() + io.data_len);
        coderMeta = io.meta;
        return (uint32_t)io.data_len;
    };

    if (!npos.empty()) {
        /* Candidate 1: varint deltas. Candidate 2: (gap, run length) pairs. */
        std::vector<uint8_t> deltaBlob, runBlob;
        uint32_t prev = 0;
        for (uint32_t p : npos) {
            putUvarint(deltaBlob, p - prev);
            prev = p;
        }
        /* Two sections (all gaps, then all lengths) like the SAM path's buildRunForm:
           interleaving the two value ranges compressed several times worse. */
        std::vector<uint32_t> runGaps, runLens;
        size_t i = 0;
        uint32_t prevEnd = 0;
        while (i < npos.size()) {
            size_t j = i + 1;
            while (j < npos.size() && npos[j] == npos[j - 1] + 1) {
                ++j;
            }
            runGaps.push_back(npos[i] - prevEnd);
            runLens.push_back((uint32_t)(j - i));
            prevEnd = npos[j - 1] + 1;
            i = j;
        }
        for (uint32_t g : runGaps) {
            putUvarint(runBlob, g);
        }
        for (uint32_t l : runLens) {
            putUvarint(runBlob, l);
        }
        std::vector<uint8_t> dBytes, rBytes;
        Json::Value dCoder, rCoder;
        const uint32_t dDst = encodeBlob(deltaBlob, dBytes, dCoder);
        const uint32_t rDst = encodeBlob(runBlob, rBytes, rCoder);
        const bool useRun = (rDst > 0 && (dDst == 0 || rDst < dDst));
        const std::vector<uint8_t>& best = useRun ? rBytes : dBytes;
        const std::vector<uint8_t>& plain = useRun ? runBlob : deltaBlob;
        if (!best.empty()) {
            const size_t at = (size_t)outBlockPtr->getDataLen();
            if (at + best.size() > outBlockPtr->getBufferSize()) {
                if (0 != outBlockPtr->ensureCapacity(at + best.size())) {
                    return -1;
                }
            }
            memcpy(outBlockPtr->getBuffer() + at, best.data(), best.size());
            outBlockPtr->setDataLen((int64_t)(at + best.size()));
            Json::Value m;
            m["name"] = "SEQ_NPOS";
            m["mode"] = "npos";
            m["nform"] = (Json::Value::UInt)(useRun ? 1 : 0);
            m["ncount"] = (Json::Value::UInt)npos.size();
            if (useRun) {
                m["nruns"] = (Json::Value::UInt)runLens.size();
            }
            m["srclen"] = (Json::Value::UInt)plain.size();
            m["dstlen"] = (Json::Value::UInt)best.size();
            m["coder"] = useRun ? rCoder : dCoder;
            appendColumnChecksum(columnChecksums_, "SEQ_NPOS", plain.data(), plain.size(),
                                 (int64_t)best.size());
            streamMeta.append(m);
        }
    }

    if (!xpos.empty()) {
        std::vector<uint8_t> blob;
        uint32_t prev = 0;
        for (size_t i = 0; i < xpos.size(); ++i) {
            putUvarint(blob, xpos[i] - prev);
            prev = xpos[i];
            blob.push_back(xch[i]);
        }
        const int32_t rc = encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, blob.data(),
                                             blob.size(), streamMeta, "SEQ_EXC", "exc");
        if (rc < 0) {
            return rc;
        }
        streamMeta[streamMeta.size() - 1]["exccount"] = (Json::Value::UInt)xpos.size();
    }
    return 0;
}

int32_t BamCodecActuator::encodeSeqInsStream(const std::vector<uint8_t>& ins,
                                             Json::Value& streamMeta)
{
    /* I/S bases ride in their own stream: the aligned half then stays sparse and the
       RLE split sees it alone.  RANS matches the SAM path's "ins" stream. */
    return encodeTypedColumn(SAM_SEQ, CoderType::RANS, ins.data(), ins.size(), streamMeta,
                             "SEQR_INS", "ref-ins");
}

int32_t BamCodecActuator::encodeSeqDiffColumn(const std::vector<uint8_t>& diff,
                                              Json::Value& streamMeta, bool xorMode,
                                              CoderType matchCoder,
                                              const std::vector<uint8_t>* ins,
                                              bool codeMapping,
                                              bool allowCoderProbe)
{
    const Json::Value::ArrayIndex first = streamMeta.size();
    const bool hasIns = (ins != nullptr && !ins->empty());
    /* Archive SEQ uses the SAM layout's run/value split: the diff is mostly zeros
       (reference matches), so the zero runs and the surviving bytes travel in two
       entropy-coded streams.  A non-sparse diff keeps the single whole-column form. */
    const SeqRleSplit rle = splitSeqMatchStream(diff.data(), (uint32_t)diff.size());
    if (allowCoderProbe && !rle.useRle && compressMode() == PBGZ_MODE_DEFAULT && !diff.empty() &&
        matchCoder != CoderType::BWT_CM && engineCompressLevel() < 9) {
        /* The file-level verdict is taken on a pre-selection sample that can be unlike a
           real block (SRR11303786: the sample keeps coder_fc while every block's order-1
           rANS stream is ~7% smaller and several times faster to build).  Probe the actual
           match payload on a handful of blocks, exactly like the SAM path, and let the
           measured size decide. */
        bool noPack = false;
        matchCoder = chooseSeqMatchCoder(diff.data(), (uint32_t)diff.size(),
                                        engineCompressLevel(), false,
                                        inBlockPtr->getBlockId(), noPack, false);
    } else {
        markSeqProbeDoneForBlock();
    }
    if (compressMode() == PBGZ_MODE_DEFAULT && !diff.empty()) {
        if (rle.useRle) {
            /* BWT_CM is forced here, as in the SAM path: encodeColumn() would apply the
               file-level SEQ verdict (coder_fc on ctvt_17T3) to the RLE run stream,
               costing ~12% on it. */
            const int32_t runDst = encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, rle.run.get(),
                                                     rle.runLength, streamMeta, "SEQR_RUN",
                                                     "rle-runs");
            if (runDst < 0) {
                return -1;
            }
            Json::Value& rm = streamMeta[streamMeta.size() - 1];
            rm["rle"] = (Json::Value::UInt)1;
            if (xorMode) {
                rm["xor"] = (Json::Value::UInt)1;
            }
            if (codeMapping) {
                rm["codes"] = (Json::Value::UInt)1;
            }
            rm["orgrawlen"] = (Json::Value::UInt)diff.size();
            rm["rlelen"] = (Json::Value::UInt)rle.runLength;
            if (hasIns) {
                streamMeta[first]["insep"] = (Json::Value::UInt)1;
                streamMeta[first]["inssrclen"] = (Json::Value::UInt)ins->size();
            }
            if (rle.valLength > 0) {
                if (encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, rle.val.get(), rle.valLength,
                                      streamMeta, "SEQR_VAL", "rle-vals") < 0) {
                    return -1;
                }
                streamMeta[streamMeta.size() - 1]["rleval"] = (Json::Value::UInt)1;
            }
            if (hasIns && encodeSeqInsStream(*ins, streamMeta) < 0) {
                return -1;
            }
            return (int32_t)outBlockPtr->getDataLen();
        }
    }
    int32_t rc;
    if (matchCoder == CoderType::FC &&
        (diff.size() <= kBamFcMin || diff.size() >= FC_MAX_LEN)) {
        matchCoder = CoderType::BWT_CM;
    }
    rc = encodeTypedColumn(SAM_SEQ, matchCoder, diff.data(), diff.size(), streamMeta, "SEQR",
                           "ref");
    if (rc >= 0) {
        const Json::Value& qm = streamMeta[streamMeta.size() - 1];
        LOG_DEBUG("SEQC name=SEQR coder=%s src=%u dst=%u", qm["coder"]["magic"].asString().c_str(),
                  qm["srclen"].asUInt(), qm["dstlen"].asUInt());
    }
    if (rc >= 0 && xorMode) {
        streamMeta[streamMeta.size() - 1]["xor"] = (Json::Value::UInt)1;
    }
    if (rc >= 0 && codeMapping) {
        streamMeta[streamMeta.size() - 1]["codes"] = (Json::Value::UInt)1;
    }
    if (rc >= 0 && hasIns) {
        streamMeta[first]["insep"] = (Json::Value::UInt)1;
        streamMeta[first]["inssrclen"] = (Json::Value::UInt)ins->size();
        rc = encodeSeqInsStream(*ins, streamMeta);
    }
    return rc;
}

int32_t BamCodecActuator::encodeSeqSplitDiffColumn(const std::vector<uint8_t>& match,
                                                   const std::vector<uint8_t>& raw,
                                                   Json::Value& streamMeta, CoderType matchCoder,
                                                   const std::vector<uint8_t>* ins,
                                                   bool codeMapping)
{
    markSeqProbeDoneForBlock();
    const bool hasIns = (ins != nullptr && !ins->empty());
    /* The reference-coded half is sparse; the records that cannot use the
       reference travel separately so the run/value split sees the sparse half. */
    const Json::Value::ArrayIndex first = streamMeta.size();
    const SeqRleSplit rle = splitSeqMatchStream(match.data(), (uint32_t)match.size());
    if (rle.useRle) {
        if (encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, rle.run.get(), rle.runLength,
                              streamMeta, "SEQR_RUN", "rle-runs") < 0) {
            return -1;
        }
        Json::Value& rm = streamMeta[first];
        rm["rle"] = (Json::Value::UInt)1;
        rm["xor"] = (Json::Value::UInt)1;
        rm["orgrawlen"] = (Json::Value::UInt)match.size();
        rm["rlelen"] = (Json::Value::UInt)rle.runLength;
        rm["rawsplit"] = (Json::Value::UInt)1;
        rm["rawsrclen"] = (Json::Value::UInt)raw.size();
        if (codeMapping) {
            rm["codes"] = (Json::Value::UInt)1;
        }
        if (hasIns) {
            rm["insep"] = (Json::Value::UInt)1;
            rm["inssrclen"] = (Json::Value::UInt)ins->size();
        }
        if (rle.valLength > 0) {
            if (encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, rle.val.get(), rle.valLength,
                                  streamMeta, "SEQR_VAL", "rle-vals") < 0) {
                return -1;
            }
            streamMeta[streamMeta.size() - 1]["rleval"] = (Json::Value::UInt)1;
        }
    } else {
        int32_t rc;
        if (matchCoder == CoderType::FC &&
            (match.size() <= kBamFcMin || match.size() >= FC_MAX_LEN)) {
            matchCoder = CoderType::BWT_CM;
        }
        /* Mirror SAM's writeSeqRawSplitStreams: the raw-split reference half is pinned
           to coder_bwt_cm (it beats the legacy coder_fc selection on sparse mismatch). */
        matchCoder = CoderType::BWT_CM;
        rc = encodeTypedColumn(SAM_SEQ, matchCoder, match.data(), match.size(), streamMeta,
                               "SEQR_M", "ref-match");
        if (rc >= 0) {
            const Json::Value& qm = streamMeta[streamMeta.size() - 1];
            LOG_DEBUG("SEQC name=SEQR_M coder=%s src=%u dst=%u",
                      qm["coder"]["magic"].asString().c_str(), qm["srclen"].asUInt(),
                      qm["dstlen"].asUInt());
        }
        if (rc < 0) {
            return -1;
        }
        streamMeta[first]["rawsplit"] = (Json::Value::UInt)1;
        streamMeta[first]["rawsrclen"] = (Json::Value::UInt)raw.size();
        streamMeta[first]["xor"] = (Json::Value::UInt)1;
        if (codeMapping) {
            streamMeta[first]["codes"] = (Json::Value::UInt)1;
        }
        if (hasIns) {
            streamMeta[first]["insep"] = (Json::Value::UInt)1;
            streamMeta[first]["inssrclen"] = (Json::Value::UInt)ins->size();
        }
    }
    if (hasIns && encodeSeqInsStream(*ins, streamMeta) < 0) {
        return -1;
    }

    int32_t rc;
    if (raw.size() > kBamFcMin && raw.size() < FC_MAX_LEN) {
        rc = encodeTypedColumn(SAM_SEQ, CoderType::FC, raw.data(), raw.size(), streamMeta,
                               "SEQR_RAW", "ref-raw");
    } else {
        rc = encodeColumn(SAM_SEQ, CoderType::BWT_CM, raw.data(), raw.size(), streamMeta,
                          "SEQR_RAW", "ref-raw");
    }
    return rc < 0 ? rc : (int32_t)outBlockPtr->getDataLen();
}

bool bamBuildConsensus(const BamColumns& colsRef, uint8_t level,
                       std::vector<SeqConsensusWindow>& out)
{
    const BamColumns* cols = &colsRef;
    bool wholeTried = false;
    auto attempt = [&](bool preferWholeSpan) -> bool {
        SeqConsensusOptions opt;
        opt.maxWindowBases = (level >= 8) ? (256LL << 20) : (32LL << 20);
        opt.denseWindowBases = 16LL << 10;
        opt.maxWindows = 64;
        opt.minCoverageShift = 3;
        opt.level = level;
        opt.preferWholeSpan = preferWholeSpan;
        SeqConsensusBuilder builder(opt);

        /* Phase A: the reference span of every mapped record. */
        size_t cOff = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            const uint32_t nOps = cols->cigarLen[r];
            const uint32_t* ops = cols->cigar.data() + cOff;
            cOff += nOps;
            if (cols->refId[r] < 0 || (cols->flag[r] & 0x4u) || cols->pos[r] < 0 || nOps == 0) {
                continue;
            }
            const int64_t chrStart =
                SamInfo::getInstance().getPositionByIndex((uint32_t)cols->refId[r]);
            if (chrStart < 0) {
                continue;
            }
            const uint32_t refConsumed = bamCigRefSpan(ops, nOps);
            if (refConsumed == 0) {
                continue;
            }
            builder.addRun(chrStart + cols->pos[r], refConsumed);
        }
        const bool windowsOk = builder.selectWindows(false);
        wholeTried = builder.lastSelectionWholeSpan();
        if (!windowsOk) {
            return false;
        }

        /* If even the unfiltered windows can cover less than half the block's bases,
           finish() can only drop windows, so the consensus would be rejected anyway.
           Avoid allocating the vote counters and running the vote/finish passes. */
        const uint64_t totalBases = (uint64_t)cols->seq.size();
        {
            uint64_t upperUsable = 0;
            cOff = 0;
            for (uint32_t r = 0; r < cols->nRecords; ++r) {
                const uint32_t nOps = cols->cigarLen[r];
                const uint32_t* ops = cols->cigar.data() + cOff;
                cOff += nOps;
                const uint32_t len = cols->lSeq[r];
                if (len == 0 || nOps == 0 || cols->refId[r] < 0 ||
                    (cols->flag[r] & 0x4u) || cols->pos[r] < 0) {
                    continue;
                }
                const uint32_t refConsumed = bamCigRefSpan(ops, nOps);
                if (refConsumed == 0) {
                    continue;
                }
                int64_t relPos = 0;
                if (seqConsensusWindowForRecord(builder.windows(), (uint16_t)cols->refId[r],
                                                cols->flag[r], cols->pos[r] + 1, refConsumed,
                                                relPos) >= 0) {
                    upperUsable += len;
                }
            }
            if (upperUsable == 0 || upperUsable * 2 < totalBases) {
                return false;
            }
        }
        builder.allocateCounters();

        /* Phase B: vote the aligned bases into the chosen windows. */
        cOff = 0;
        size_t sOff = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            const uint32_t nOps = cols->cigarLen[r];
            const uint32_t* ops = cols->cigar.data() + cOff;
            cOff += nOps;
            const uint32_t len = cols->lSeq[r];
            const uint8_t* seq = cols->seq.data() + sOff;
            const bool mapped = len != 0 && nOps != 0 && cols->refId[r] >= 0 &&
                                (cols->flag[r] & 0x4u) == 0 && cols->pos[r] >= 0;
            if (mapped && builder.beginRecordVote()) {
                const int64_t chrStart =
                    SamInfo::getInstance().getPositionByIndex((uint32_t)cols->refId[r]);
                if (chrStart >= 0) {
                    int64_t refPos = chrStart + cols->pos[r];
                    uint32_t readPos = 0;
                    for (uint32_t oi = 0; oi < nOps && readPos < len; ++oi) {
                        const uint32_t op = cigOp(ops[oi]);
                        uint32_t n = cigLen(ops[oi]);
                        if (op == 0 || op == 7 || op == 8) {
                            if (readPos + n > len) {
                                n = len - readPos;
                            }
                            builder.addBases(refPos, seq + readPos, n);
                            readPos += n;
                            refPos += n;
                        } else if (op == 1 || op == 4) {
                            if (readPos + n > len) {
                                n = len - readPos;
                            }
                            readPos += n;
                        } else if (op == 2 || op == 3) {
                            refPos += n;
                        }
                    }
                }
            }
            sOff += len;
        }
        if (!builder.finish()) {
            return false;
        }
        const std::vector<SeqConsensusWindow>& built = builder.windows();
        /* Only emit consensus squash windows when a meaningful share of the block's
           records can actually be coded against them.  Long reads wider than a dense
           window cannot use it at all.  Do not reject on raw squash length: short-read
           blocks over wide, sparse genomic spans have mostly empty window bases that
           compress to almost nothing, and self-consensus still beats the raw SEQ path. */
        uint64_t usableBases = 0;
        cOff = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            const uint32_t nOps = cols->cigarLen[r];
            const uint32_t* ops = cols->cigar.data() + cOff;
            cOff += nOps;
            const uint32_t len = cols->lSeq[r];
            if (len == 0 || nOps == 0 || cols->refId[r] < 0 ||
                (cols->flag[r] & 0x4u) || cols->pos[r] < 0) {
                continue;
            }
            const uint32_t refConsumed = bamCigRefSpan(ops, nOps);
            if (refConsumed == 0) {
                continue;
            }
            int64_t relPos = 0;
            if (seqConsensusWindowForRecord(built, (uint16_t)cols->refId[r], cols->flag[r],
                                            cols->pos[r] + 1, refConsumed, relPos) >= 0) {
                usableBases += len;
            }
        }
        if (usableBases == 0 || usableBases * 2 < totalBases) {
            return false;
        }
        out = built;
        return !out.empty();
    };

    if (attempt(true)) {
        return true;
    }
    /* If no whole-span window was attempted (span already forced dense selection),
       the dense selection would be identical; do not repeat a failed dense attempt. */
    if (!wholeTried) {
        return false;
    }
    return attempt(false);
}

bool BamCodecActuator::buildBamConsensus(std::vector<SeqConsensusWindow>& windows)
{
    return bamBuildConsensus(*cols, engineCompressLevel(), windows);
}

int32_t BamCodecActuator::finishSeqConsensus(int32_t rc, Json::Value& streamMeta,
                                             Json::ArrayIndex seqStreamStart)
{

        if (rc >= 0) {
            const int32_t e = encodeSeqExceptions(streamMeta);
            if (e < 0) {
                return e;
            }
        }
        for (Json::ArrayIndex i = seqStreamStart; i < streamMeta.size(); ++i) {
            LOG_DEBUG("SEQSTREAM block=%ld name=%s src=%u dst=%u",
                      (long)inBlockPtr->getBlockId(), streamMeta[i]["name"].asString().c_str(),
                      streamMeta[i]["srclen"].asUInt(), streamMeta[i]["dstlen"].asUInt());
        }
        return rc;
}

int32_t BamCodecActuator::encodeConsensusWindows(const std::vector<SeqConsensusWindow>& windows,
                                                 Json::Value& streamMeta)
{
    /* The consensus windows travel first, so the decoder has them before the diff
       streams.  The packed 2-bit squash is close to random; coder_fc sometimes beats BWT. */
    for (const SeqConsensusWindow& w : windows) {
        CoderType squashCoder = CoderType::BWT_CM;
        if (w.squash.size() > kBamFcMin && w.squash.size() < FC_MAX_LEN) {
            uint32_t s1 = 0, s2 = 0;
            uint64_t t1 = 0, t2 = 0;
            const uint32_t sample =
                (uint32_t)(w.squash.size() <= (4u << 20) ? w.squash.size() : (4u << 20));
            if (seqTrialCoder(CoderType::FC, w.squash.data(), sample, engineCompressLevel(),
                              false, s1, t1) &&
                seqTrialCoder(CoderType::BWT_CM, w.squash.data(), sample,
                              engineCompressLevel(), false, s2, t2) &&
                s1 < s2) {
                squashCoder = CoderType::FC;
            }
        }
        if (encodeTypedColumn(SAM_SEQ, squashCoder, w.squash.data(), w.squash.size(), streamMeta,
                              "SEQ_SELFREF", "selfref") < 0) {
            return -1;
        }
        Json::Value& selfMeta = streamMeta[streamMeta.size() - 1];
        selfMeta["wstart"] = (Json::Value::Int64)w.windowStart;
        selfMeta["wbases"] = (Json::Value::Int64)w.windowBases;
    }

    return 0;
}

void BamCodecActuator::countSeqConsensusBases(uint64_t& insBases, uint64_t& alignedBases) const
{
    /* Separate the I/S bases only when they are a real share of the block: with a
       tiny I/S tail the extra per-block stream costs more than it saves. */
    {
        size_t cOff = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            const uint32_t nOps = cols->cigarLen[r];
            const uint32_t* ops = cols->cigar.data() + cOff;
            cOff += nOps;
            for (uint32_t oi = 0; oi < nOps; ++oi) {
                const uint32_t op = cigOp(ops[oi]);
                const uint32_t n = cigLen(ops[oi]);
                if (op == 0 || op == 7 || op == 8) {
                    alignedBases += n;
                } else if (op == 1 || op == 4) {
                    insBases += n;
                }
            }
        }
    }
}

void BamCodecActuator::buildSeqConsensusDiff(const std::vector<SeqConsensusWindow>& windows,
                                             bool splitIns,
                                             std::vector<uint8_t>& matchDiff,
                                             std::vector<uint8_t>& rawDiff,
                                             std::vector<uint8_t>& insDiff)
{
    matchDiff.reserve(cols->seq.size());
    std::vector<uint8_t> refBuf;
    size_t sOff = 0;
    size_t cOff = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t len = cols->lSeq[r];
        const uint32_t nOps = cols->cigarLen[r];
        const uint32_t* ops = cols->cigar.data() + cOff;
        const uint8_t* seq = cols->seq.data() + sOff;
        int64_t relPos = -1;
        int wi = -1;
        bool use = len > 0 && nOps > 0 && cols->refId[r] >= 0 &&
                   (cols->flag[r] & 0x4u) == 0 && cols->pos[r] >= 0;
        if (use) {
            const uint32_t refConsumed = bamCigRefSpan(ops, nOps);
            wi = (refConsumed != 0)
                     ? seqConsensusWindowForRecord(windows, (uint16_t)cols->refId[r],
                                                   cols->flag[r], cols->pos[r] + 1,
                                                   refConsumed, relPos)
                     : -1;
            use = wi >= 0;
        }
        uint32_t rd = 0;
        int64_t rp = use ? relPos : 0;
        for (uint32_t oi = 0; oi < nOps; ++oi) {
            const uint32_t op = cigOp(ops[oi]);
            uint32_t n = cigLen(ops[oi]);
            if (op == 0 || op == 7 || op == 8) {
                if (rd + n > len) n = len - rd;
                if (use) {
                    if (refBuf.size() < (size_t)n + 4) {
                        refBuf.resize((size_t)n + 4);
                    }
                    seqSquashStretch(windows[(size_t)wi].squash.data(), refBuf.data(), n,
                                     (uint64_t)rp);
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = seq[rd + k];
                        if (bamIsActg(ch)) {
                            matchDiff.push_back(bamActgCode(ch) ^ (uint8_t)(refBuf[k] & 3));
                        } else {
                            seqExcPos_.push_back((uint32_t)(sOff + rd + k));
                            seqExcCh_.push_back(ch);
                            matchDiff.push_back(0);
                        }
                    }
                    rp += n;
                } else {
                    /* Raw records travel as ASCII with N inline (like the SAM path's raw
                       stream): 2-bit codes + exception positions cost ~3x more on blocks
                       with many N bases.  ASCII bytes are >3, so the decoder's codes
                       mapping (codes && d <= 3) leaves them untouched. */
                    rawDiff.insert(rawDiff.end(), seq + rd, seq + rd + n);
                }
                rd += n;
            } else if (op == 1 || op == 4) {
                if (rd + n > len) n = len - rd;
                if (use) {
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = seq[rd + k];
                        if (bamIsActg(ch)) {
                            (splitIns ? insDiff : matchDiff).push_back(bamActgCode(ch));
                        } else {
                            seqExcPos_.push_back((uint32_t)(sOff + rd + k));
                            seqExcCh_.push_back(ch);
                            (splitIns ? insDiff : matchDiff).push_back(0);
                        }
                    }
                } else {
                    rawDiff.insert(rawDiff.end(), seq + rd, seq + rd + n);
                }
                rd += n;
            } else if (op == 2 || op == 3) {
                if (use) {
                    rp += n;
                }
            }
        }
        while (rd < len) {
            const uint8_t ch = seq[rd];
            if (!use) {
                rawDiff.push_back(ch);
            } else if (bamIsActg(ch)) {
                matchDiff.push_back(bamActgCode(ch));
            } else {
                seqExcPos_.push_back((uint32_t)(sOff + rd));
                seqExcCh_.push_back(ch);
                matchDiff.push_back(0);
            }
            ++rd;
        }
        sOff += len;
        cOff += nOps;
    }

}

int32_t BamCodecActuator::encodeSeqConsensus(const std::vector<SeqConsensusWindow>& windows,
                                             Json::Value& streamMeta)
{
    seqExcPos_.clear();
    seqExcCh_.clear();
    const Json::Value::ArrayIndex seqStreamStart = streamMeta.size();
    if (encodeConsensusWindows(windows, streamMeta) != 0) {
        return -1;
    }
    /* Long-read files have a file-level SAM trial verdict; honour it. */
    const PreprocessInfo* sPre =
        (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
    const int32_t fileSplit =
        (sPre != nullptr) ? sPre->seqSplitMode.load(std::memory_order_relaxed) : -1;
    /* Match the SAM SEQ path: only the file-level split verdict enables the
       insertion/soft-clip stream; otherwise keep the single SAM-style match stream. */
    const bool splitIns = (fileSplit == 1);
    std::vector<uint8_t> matchDiff;
    std::vector<uint8_t> rawDiff;
    std::vector<uint8_t> insDiff;
    buildSeqConsensusDiff(windows, splitIns, matchDiff, rawDiff, insDiff);

    if (!matchDiff.empty() && !rawDiff.empty()) {
        return finishSeqConsensus(
            encodeSeqSplitDiffColumn(matchDiff, rawDiff, streamMeta, seqMatchStreamCoder(),
                                     (splitIns && !insDiff.empty()) ? &insDiff : nullptr, true),
            streamMeta, seqStreamStart);
    }
    if (!matchDiff.empty()) {
        return finishSeqConsensus(
            encodeSeqDiffColumn(matchDiff, streamMeta, true, seqMatchStreamCoder(),
                                (splitIns && !insDiff.empty()) ? &insDiff : nullptr, true),
            streamMeta, seqStreamStart);
    }
    markSeqProbeDoneForBlock();
    const int32_t rc = encodeTypedColumn(SAM_SEQ, seqMatchStreamCoder(), rawDiff.data(),
                                         rawDiff.size(), streamMeta, "SEQR", "ref");
    if (rc >= 0) {
        streamMeta[streamMeta.size() - 1]["codes"] = (Json::Value::UInt)1;
    }
    return finishSeqConsensus(rc, streamMeta, seqStreamStart);
}

int32_t BamCodecActuator::encodeQualColumn(Json::Value& streamMeta)
{
    if (compressMode() == PBGZ_MODE_DEFAULT) {
        /* SAM archive's QUAL path: frequency table + a record-level QUAL coder.
           coder_qual uses each record's SEQ as context; this is the same encoder
           that SamActuator uses for its archive QUAL column. */
        const auto qualT0 = pbgzprof::nowOrZero();
        std::vector<uint32_t> counts(256, 0);
        {
            /* Four independent histograms avoid the per-byte count dependency; same counts. */
            uint32_t c0[256] = {0}, c1[256] = {0}, c2[256] = {0}, c3[256] = {0};
            const uint8_t* q = cols->qual.data();
            const size_t qn = cols->qual.size();
            size_t i = 0;
            for (; i + 4 <= qn; i += 4) {
                ++c0[q[i]];
                ++c1[q[i + 1]];
                ++c2[q[i + 2]];
                ++c3[q[i + 3]];
            }
            for (; i < qn; ++i) {
                ++c0[q[i]];
            }
            for (uint32_t b = 0; b < 256; ++b) {
                counts[b] = c0[b] + c1[b] + c2[b] + c3[b];
            }
        }
        /* Seed coder_qual's context models from this block's quality histogram instead
           of starting uniform over every present symbol.  The weights travel in the
           existing qual_freq meta pairs, which the decoder already reads, so old
           archives keep weight=1 and decode unchanged. */
        static constexpr uint32_t kQualInitTotal = 16;
        const uint64_t qualTotalBytes = cols->qual.size();
        std::vector<std::pair<uint16_t, uint16_t>> freq;
        for (uint32_t b = 0; b < 256; ++b) {
            if (counts[b] != 0) {
                uint32_t weight = 1;
                if (kQualInitTotal > 0 && qualTotalBytes > 0) {
                    uint64_t scaled = (uint64_t)counts[b] * kQualInitTotal / qualTotalBytes;
                    if (scaled < 1) scaled = 1;
                    if (scaled > 65535) scaled = 65535;
                    weight = (uint32_t)scaled;
                }
                freq.emplace_back((uint16_t)(b - '!'), (uint16_t)weight);
            }
        }
        std::sort(freq.begin(), freq.end(), [&](const auto& a, const auto& b) {
            const uint32_t ca = counts[(uint8_t)('!' + a.first)];
            const uint32_t cb = counts[(uint8_t)('!' + b.first)];
            return (ca != cb) ? (ca > cb) : (a.first < b.first);
        });

        CoderType picked = pickedCoder(SAM_QUAL, CoderType::QUAL, PBGZ_MODE_DEFAULT);
        const PreprocessInfo* preInfo =
            (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
        const FieldCodecSelection* sel =
            (preInfo != nullptr) ? preInfo->getField(SAM_QUAL) : nullptr;
        /* The multi-block confirmation may have replaced the first-block verdict. */
        if (preInfo != nullptr) {
            int32_t overrideCoder = (inBlockPtr != nullptr)
                                        ? inBlockPtr->getQualCoderSnapshot()
                                        : RoughIOBlock::kVerdictUnset;
            if (overrideCoder == RoughIOBlock::kVerdictUnset) {
                overrideCoder = preInfo->qualCoder();
            }
            const CoderType confirmed =
                (overrideCoder >= 0) ? (CoderType)overrideCoder
                                     : preInfo->coderFor(SAM_QUAL, CoderType::QUAL);
            if (CoderFactory::eligibleProfile(confirmed, compressMode())) {
                picked = confirmed;
            }
        }

        std::shared_ptr<coder_io> io =
            makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), "QUAL");
        QualCoderArgs args;
        args.freqTable = &freq;
        if (picked == CoderType::FCV2 && sel != nullptr) {
            args.fcv2Params = &sel->fcv2Params;
        }
        /* fcv2 with a trained prior: same snapshot the SAM path writes. */
        const bool allowQualPrior = (inBlockPtr == nullptr) || inBlockPtr->isQualPriorAllowed();
        if (pbgzEngine != nullptr && allowQualPrior) {
            pbgzEngine->waitForQualPrior();
        }
        AuxPayloadPtr priorBlob =
            (pbgzEngine != nullptr && allowQualPrior) ? pbgzEngine->getQualPrior(0) : AuxPayloadPtr();
        bool priorLoaded = false;
        args.priorBlob = priorBlob.get();
        args.priorLoaded = &priorLoaded;
        int64_t priorAddress =
            (pbgzEngine != nullptr && allowQualPrior) ? pbgzEngine->getQualPriorAddress() : -1;
        const auto qualT1 = pbgzprof::nowOrZero();
        std::shared_ptr<qual_record_encoder> enc =
            CoderFactory::makeQualEncoder(picked, io.get(), args,
                                          engineCompressLevel());
        pbgzprof::addSince(pbgzprof::QUAL_PREP, qualT0);
        if (enc == nullptr) {
            LOG_ERROR("BAM QUAL: failed to create archive QUAL coder");
            return -1;
        }
        if (picked == CoderType::FCV2 && priorBlob.get() != nullptr) {
            bool covered = true;
            for (size_t i = 0; i < freq.size(); ++i) {
                if (!enc->coversByte((uint8_t)(freq[i].first + '!'))) {
                    covered = false;
                    break;
                }
            }
            if (!covered) {
                LOG_INFO("BAM QUAL: prior does not cover block %lld's values, coding without it.",
                         (long long)inBlockPtr->getBlockId());
                args.priorBlob = nullptr;
                io = makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), "QUAL");
                enc = CoderFactory::makeQualEncoder(picked, io.get(), args,
                                                    engineCompressLevel());
                priorLoaded = false;
            }
        }
        if (!priorLoaded) {
            priorAddress = -1;
        }
        pbgzprof::addSince(pbgzprof::QUAL_CTOR, qualT1);
        const auto qualT2 = pbgzprof::nowOrZero();
        size_t qOff = 0, sOff = 0;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            const uint32_t len = (uint32_t)cols->lSeq[r];
            if (len == 0) {
                continue;
            }
            const bool rev = (cols->flag[r] & 0x10u) != 0;
            enc->encode_record(cols->qual.data() + qOff, len, cols->seq.data() + sOff,
                               len, rev);
            qOff += len;
            sOff += len;
        }
        enc->flush();
        pbgzprof::addSince(pbgzprof::QUAL_CODEC, qualT2);
        if (io->err != coder_io::IO_OK) {
            LOG_ERROR("BAM QUAL: encode overflow");
            return -1;
        }
        outBlockPtr->setDataLen(outBlockPtr->getDataLen() + io->data_len);

        Json::Value m;
        m["name"] = "QUAL";
        m["mode"] = "qual";
        m["srclen"] = (Json::Value::UInt)cols->qual.size();
        m["dstlen"] = (Json::Value::UInt)io->data_len;
        m["coder"] = io->meta;
        if (priorAddress >= 0) {
            m["prior"] = (Json::Value::Int64)priorAddress;
        }
        Json::Value freqJson(Json::arrayValue);
        for (const auto& p : freq) {
            Json::Value item(Json::arrayValue);
            item.append((Json::Value::UInt)p.first);
            item.append((Json::Value::UInt)p.second);
            freqJson.append(item);
        }
        m["qual_freq"] = freqJson;
        m["qmiss_known"] = (Json::Value::UInt)1;
        appendColumnChecksum(columnChecksums_, "QUAL", cols->qual.data(), cols->qual.size(),
                             io->data_len);
        streamMeta.append(m);
        LOG_DEBUG("QUALBLOCK block=%ld src=%zu dst=%u coder=%s", (long)inBlockPtr->getBlockId(),
                  cols->qual.size(), (unsigned)io->data_len,
                  io->meta["magic"].asString().c_str());
        recordBamFieldStats(pbgzEngine, SAM_QUAL, (uint32_t)cols->qual.size(),
                            (uint32_t)io->data_len);
        if (encodeQualMissing(streamMeta) < 0) {
            return -1;
        }
        return (int32_t)io->data_len;
    }
    const int32_t rc = encodeColumn(SAM_QUAL, CoderType::BWT_CM, cols->qual.data(),
                                    cols->qual.size(), streamMeta, "QUAL", "block");
    if (rc < 0) {
        return rc;
    }
    if (!streamMeta.empty() && streamMeta[streamMeta.size() - 1]["name"].asString() == "QUAL") {
        streamMeta[streamMeta.size() - 1]["qmiss_known"] = (Json::Value::UInt)1;
    }
    if (encodeQualMissing(streamMeta) < 0) {
        return -1;
    }
    return rc;
}

int32_t BamCodecActuator::encodeQualMissing(Json::Value& streamMeta)
{
    if (cols->qualMissing.size() != cols->nRecords) {
        return 0;
    }
    bool any = false;
    for (uint8_t v : cols->qualMissing) {
        if (v != 0) {
            any = true;
            break;
        }
    }
    if (!any) {
        return 0;
    }
    std::vector<uint8_t> bits((cols->nRecords + 7) / 8, 0);
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        if (cols->qualMissing[r] != 0) {
            bits[r >> 3] |= (uint8_t)(1u << (r & 7));
        }
    }
    return encodeTypedColumn(SAM_QUAL, CoderType::BWT_CM, bits.data(), bits.size(),
                             streamMeta, "Q_MISS", "qmiss");
}

int32_t BamCodecActuator::prepareColumns()
{
    if (inBlockPtr == nullptr) {
        return -1;
    }
    cols = inBlockPtr->getBamColumns().get();
    if (cols == nullptr || cols->nRecords == 0) {
        return -1;
    }
    if (!cols->columnsBuilt) {
        PBGZ_PROF_SCOPE(pbgzprof::CODER_PARSE);
        const uint8_t* stream = inBlockPtr->getBuffer() + cols->recordStreamOffset;
        const size_t streamLen = (size_t)inBlockPtr->getDataLen() - cols->recordStreamOffset;
        if (0 != bamcol::parseRecordStream(stream, streamLen, *cols)) {
            LOG_ERROR("BamActuator: block %ld failed to parse its raw record stream",
                      (long)inBlockPtr->getBlockId());
            return -1;
        }
    }
    return 0;
}

int32_t BamCodecActuator::compress()
{
    if (inBlockPtr == nullptr || outBlockPtr == nullptr) {
        LOG_ERROR("Invalid parameter for BAM compression");
        return -1;
    }

    cols = inBlockPtr->getBamColumns().get();
    if (cols == nullptr || cols->nRecords == 0) {
        LOG_ERROR("BamActuator: block %ld carries no structured columns", (long)inBlockPtr->getBlockId());
        return -1;
    }
    columnChecksums_.clear();
    qnameSplitSep_.clear();
    qnameSplitNseg_ = 0;

    /* Fast mode: parse the raw record stream into columns here, on the compressing worker, not on the reader. */
    if (!cols->columnsBuilt) {
        if (prepareColumns() != 0) {
            return -1;
        }
        cols = inBlockPtr->getBamColumns().get();
    }

    /* Structured columns are smaller than the SAM text they replace, so the raw block is a safe upper bound. */
    const size_t need = (size_t)inBlockPtr->getDataLen() + 4096;
    if (outBlockPtr->getBufferSize() < need) {
        if (0 != outBlockPtr->ensureCapacity(need)) {
            LOG_ERROR("BamActuator: preallocate output buffer failed");
            return -1;
        }
    }

    Json::Value streamMeta;

    if (encodeQnameField(streamMeta) < 0) return -1;
    if (encodeFlagColumn(streamMeta) < 0) return -1;
    if (encodeRnameNextColumns(streamMeta) < 0) return -1;

    const auto tPos = pbgzprof::nowOrZero();
    if (encodePosColumn(streamMeta) < 0) return -1;
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_POS, tPos);

    if (encodeMapqColumn(streamMeta) < 0) return -1;

    const auto tCigar = pbgzprof::nowOrZero();
    if (encodeCigarColumn(streamMeta) < 0) return -1;
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_CIGAR, tCigar);
    /* Read lengths must follow CIGAR: the archive stores only the exceptions. */
    if (encodeLseqColumn(streamMeta) < 0) return -1;
    const auto tPnext = pbgzprof::nowOrZero();
    if (encodePnextColumn(streamMeta) < 0) return -1;
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_PNEXT, tPnext);
    const auto tTlen = pbgzprof::nowOrZero();
    if (encodeTlenColumn(streamMeta) < 0) return -1;
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_TLEN, tTlen);

    /* SEQ: per-base diff against the reference when available, else the whole text column. */
    const auto tSeq = pbgzprof::nowOrZero();
    if (encodeSeqColumnRef(streamMeta) < 0) return -1;
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_SEQ, tSeq);

    const auto tQual = pbgzprof::nowOrZero();
    if (encodeQualColumn(streamMeta) < 0) return -1;
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_QUAL, tQual);

    /* Aux tags: archive uses the SAM opt_strip_t layout. */
    const auto tOpt = pbgzprof::nowOrZero();
    if (encodeTagsColumn(streamMeta) < 0) return -1;
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_FIELD_COUNT, tOpt);

    const int32_t rc = finalizeBamBlockMeta(streamMeta);
    if (rc == 0 && buildBamIndex() != 0) {
        PBGZ_PROF_SCOPE(pbgzprof::FIELD_INDEX);
        LOG_ERROR("Build BAM index failed for block %ld", (long)inBlockPtr->getBlockId());
    }
    return rc;
}

static int32_t addBamBlockIndex(const std::vector<uint16_t>& flags,
                                const std::vector<int32_t>& refIds,
                                const std::vector<int64_t>& mapPos,
                                const std::vector<uint32_t>& refSpans,
                                uint32_t blockId, PbgzEngine* engine)
{
    struct SortKey {
        SortKey(uint16_t c = 0, int64_t p = 0) : chrIndex(c), mapPos(p) {}
        uint16_t chrIndex;
        int64_t mapPos;
        bool operator<(const SortKey& other) const {
            if (chrIndex != other.chrIndex) {
                return chrIndex < other.chrIndex;
            }
            return mapPos < other.mapPos;
        }
    };

    SortKey lastKey = {0, 0};
    std::map<uint16_t, std::vector<SamIndexChunk>> chrBlockStats;
    const uint32_t n = (uint32_t)flags.size();

    for (uint32_t r = 0; r < n; ++r) {
        const uint16_t flag = flags[r];
        const int32_t refId = refIds[r];
        if ((flag & 0x04) != 0 || refId < 0 || refId >= 0xFFFE) {
            continue;
        }
        const uint16_t chrIndex = (uint16_t)refId;
        const int64_t pos = mapPos[r];

        SortKey currentKey = {chrIndex, pos};
        if (currentKey < lastKey) {
            LOG_ERROR("BAM block %u is not sorted by chrIndex and mapPos: line %u "
                      "(chr=%u,pos=%ld) < line %u-1 (chr=%u,pos=%ld)",
                      blockId, r, chrIndex, (long)pos,
                      r, lastKey.chrIndex, (long)lastKey.mapPos);
            static bool isPrint = true;
            static std::mutex mutex;
            {
                std::unique_lock<std::mutex> lock(mutex);
                if (isPrint) {
                    isPrint = false;
                    fprintf(stderr, "The BAM file is unsorted, which may cause the index file not to be created.\n");
                    if (engine != nullptr) {
                        engine->parameter.isMakeIndex = false;
                    }
                }
            }
            return -1;
        }
        lastKey = currentKey;

        const uint32_t upos = (uint32_t)pos;
        const uint32_t span = (r < refSpans.size()) ? refSpans[r] : 0;
        const int64_t refEnd = pos + (span > 0 ? (int64_t)span - 1 : 0);
        addSamIndexRecord(chrBlockStats[chrIndex], upos, refEnd);
    }

    for (const auto& chrPair : chrBlockStats) {
        const uint16_t chrIndex = chrPair.first;
        const auto& chunks = chrPair.second;
        const int64_t refPos = SamInfo::getInstance().getPositionByIndex(chrIndex);
        if (refPos == -1) {
            continue;
        }
        for (const auto& chunk : chunks) {
            SamIndex::getInstance().addSamIndex(chrIndex, chunk.firstPos, chunk.count,
                                                blockId, 0, chunk.maxRefEnd);
        }
    }
    return 0;
}

int32_t BamCodecActuator::buildBamIndex()
{
    if (pbgzEngine == nullptr || !pbgzEngine->getParameter().isMakeIndex) {
        return 0;
    }
    if (cols == nullptr || cols->nRecords == 0) {
        return 0;
    }
    std::vector<uint16_t> flags(cols->nRecords);
    std::vector<int32_t> refIds(cols->nRecords);
    std::vector<int64_t> mapPos(cols->nRecords);
    std::vector<uint32_t> refSpans(cols->nRecords, 0);
    size_t cigarOff = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        flags[r] = cols->flag[r];
        refIds[r] = cols->refId[r];
        mapPos[r] = (cols->pos[r] >= 0) ? (int64_t)cols->pos[r] + 1 : 0;
        const uint32_t nOps = (r < cols->cigarLen.size()) ? cols->cigarLen[r] : 0;
        if (nOps > 0 && cigarOff + nOps <= cols->cigar.size()) {
            refSpans[r] = bamCigRefSpan(cols->cigar.data() + cigarOff, nOps);
        }
        cigarOff += nOps;
    }
    return addBamBlockIndex(flags, refIds, mapPos, refSpans,
                            (uint32_t)inBlockPtr->getBlockId(), pbgzEngine);
}

int32_t buildBamIndexFromRawRecords(const uint8_t* data, size_t len, uint32_t blockId,
                                    PbgzEngine* engine)
{
    if (data == nullptr || len == 0) {
        return 0;
    }
    std::vector<uint16_t> flags;
    std::vector<int32_t> refIds;
    std::vector<int64_t> mapPos;
    std::vector<uint32_t> refSpans;
    size_t off = 0;
    while (off + 4 <= len) {
        int32_t recSize = 0;
        memcpy(&recSize, data + off, 4);
        off += 4;
        if (recSize < 32 || off + (size_t)recSize > len) {
            LOG_ERROR("BAM index: invalid raw record size %d at offset %zu (block %u)",
                      recSize, off - 4, blockId);
            return -1;
        }
        const uint8_t* rec = data + off;
        off += (size_t)recSize;
        int32_t refId = 0, pos = 0;
        uint16_t flag = 0;
        uint16_t nCigar = 0;
        memcpy(&refId, rec, 4);
        memcpy(&pos, rec + 4, 4);
        memcpy(&flag, rec + 14, 2);
        memcpy(&nCigar, rec + 12, 2);
        const uint8_t lReadName = rec[8];
        const size_t cigarAt = 32 + (size_t)lReadName;
        if (lReadName == 0 || cigarAt + (size_t)nCigar * 4 > (size_t)recSize) {
            LOG_ERROR("BAM index: malformed raw record in block %u", blockId);
            return -1;
        }
        uint32_t span = 0;
        for (uint16_t i = 0; i < nCigar; ++i) {
            uint32_t v = 0;
            memcpy(&v, rec + cigarAt + (size_t)i * 4, 4);
            const uint32_t op = v & 0xfu;
            if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) {
                span += v >> 4;
            }
        }
        flags.push_back(flag);
        refIds.push_back(refId);
        mapPos.push_back(pos >= 0 ? (int64_t)pos + 1 : 0);
        refSpans.push_back(span);
    }
    if (off != len) {
        LOG_ERROR("BAM index: trailing %zu bytes in raw record block %u", len - off, blockId);
        return -1;
    }
    return addBamBlockIndex(flags, refIds, mapPos, refSpans, blockId, engine);
}

int32_t BamCodecActuator::encodeQnameField(Json::Value& streamMeta)
{
    /* QNAME: '\n'-separated, self-delimiting, so no length column is needed. */
    const auto tQname = pbgzprof::nowOrZero();
    std::vector<uint8_t> qnameStream;
    qnameStream.reserve(cols->qname.size() + cols->nRecords);
    size_t qoff = 0;
    for (uint32_t i = 0; i < cols->nRecords; ++i) {
        qnameStream.insert(qnameStream.end(), cols->qname.begin() + qoff,
                           cols->qname.begin() + qoff + cols->qnameLen[i]);
        qnameStream.push_back('\n');
        qoff += cols->qnameLen[i];
    }
    if (encodeQnameColumn(qnameStream.data(), qnameStream.size(), cols->nRecords, streamMeta) < 0) {
        return -1;
    }
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_QNAME, tQname);
    return 0;
}

int32_t BamCodecActuator::encodeFlagColumn(Json::Value& streamMeta)
{
    /* FLAG: dictionary + bit-packed indices when smaller than the fixed u16 column. */
    const auto tFlag = pbgzprof::nowOrZero();
    {
        std::vector<int64_t> vals(cols->nRecords);
        for (uint32_t i = 0; i < cols->nRecords; ++i) {
            vals[i] = cols->flag[i];
        }
        auto trialBwt = [&](const std::vector<uint8_t>& b, std::vector<uint8_t>& bytes,
                            Json::Value& coderMeta) -> uint32_t {
            if (b.empty()) return UINT32_MAX;
            std::vector<uint8_t> out(b.size() * 2 + 1024);
            coder_err_sink sink;
            coder_io io(out.data(), (int32_t)out.size(), &sink, "trial");
            CoderFactory::applyLevel(&io, CoderType::BWT_CM, engineCompressLevel());
            std::shared_ptr<coder> c = CoderFactory::makeEncoder(CoderType::BWT_CM, &io);
            if (!c) return UINT32_MAX;
            c->encode_line(b.data(), (uint32_t)b.size());
            c->encode_flush();
            if (!sink.ok()) return UINT32_MAX;
            bytes.assign(out.data(), out.data() + io.data_len);
            coderMeta = io.meta;
            return (uint32_t)io.data_len;
        };
        auto canReuseTrial = [&](size_t sz) -> bool {
            if (compressMode() != PBGZ_MODE_DEFAULT) return false;
            CoderType picked = pickedCoder(SAM_FLAG, CoderType::BWT_CM, PBGZ_MODE_DEFAULT);
            if (picked == CoderType::FC && (sz <= kBamFcMin || sz >= FC_MAX_LEN)) {
                picked = CoderType::BWT_CM;
            }
            return picked == CoderType::BWT_CM;
        };
        std::vector<uint8_t> raw;
        raw.reserve(cols->nRecords * 2);
        for (uint32_t i = 0; i < cols->nRecords; ++i) appendLe(raw, cols->flag[i], 2);
        std::vector<uint8_t> table;
        std::vector<uint32_t> idx(cols->nRecords);
        std::map<uint16_t, uint32_t> seen;
        for (uint32_t i = 0; i < cols->nRecords; ++i) {
            auto it = seen.find(cols->flag[i]);
            if (it == seen.end()) {
                uint32_t id = (uint32_t)(table.size() / 2);
                seen.emplace(cols->flag[i], id);
                appendLe(table, cols->flag[i], 2);
                idx[i] = id;
            } else {
                idx[i] = it->second;
            }
        }
        uint32_t width = 1;
        const uint32_t nvals = (uint32_t)(table.size() / 2);
        while ((1u << width) < nvals && width < 16) ++width;
        std::vector<uint8_t> packed;
        uint32_t acc = 0, bits = 0;
        for (uint32_t i = 0; i < cols->nRecords; ++i) {
            acc |= (idx[i] & ((1u << width) - 1)) << bits;
            bits += width;
            while (bits >= 8) { packed.push_back((uint8_t)(acc & 0xff)); acc >>= 8; bits -= 8; }
        }
        if (bits) packed.push_back((uint8_t)(acc & 0xff));
        std::vector<uint8_t> rawBytes, dictBytes;
        Json::Value rawCoder, dictCoder;
        const uint32_t rawDst = trialBwt(raw, rawBytes, rawCoder);
        const uint32_t dictDst = trialBwt(packed, dictBytes, dictCoder);
        if (dictDst != UINT32_MAX && dictDst + 8 < rawDst) {
            const int32_t encRc = canReuseTrial(packed.size())
                                      ? encodeColumnFromBytes(SAM_FLAG, packed.data(), packed.size(),
                                                              dictBytes, dictCoder, streamMeta,
                                                              "FLAG", "dictpack")
                                      : encodeColumn(SAM_FLAG, CoderType::BWT_CM, packed.data(),
                                                     packed.size(), streamMeta, "FLAG", "dictpack");
            if (encRc < 0) {
                return -1;
            }
            Json::Value& fm = streamMeta[streamMeta.size() - 1];
            fm["width"] = (Json::Value::UInt)width;
            Json::Value tab(Json::arrayValue);
            for (uint32_t i = 0; i < nvals; ++i) {
                tab.append((Json::Value::UInt)(table[i * 2] | (table[i * 2 + 1] << 8)));
            }
            fm["table"] = tab;
        } else {
            const int32_t encRc = (rawDst != UINT32_MAX && canReuseTrial(raw.size()))
                                      ? encodeColumnFromBytes(SAM_FLAG, raw.data(), raw.size(),
                                                              rawBytes, rawCoder, streamMeta,
                                                              "FLAG", "u16")
                                      : encodeColumn(SAM_FLAG, CoderType::BWT_CM, raw.data(),
                                                     raw.size(), streamMeta, "FLAG", "u16");
            if (encRc < 0) {
                return -1;
            }
        }
    }
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_FLAG, tFlag);
    return 0;
}

int32_t BamCodecActuator::encodeRnameNextColumns(Json::Value& streamMeta)
{
    /* RNAME / RNEXT: reference ids, delta-varint (records are sorted). */
    const auto tRname = pbgzprof::nowOrZero();
    std::vector<uint8_t> refStream, nextRefStream;
    int32_t prevRef = 0, prevNextRef = 0;
    for (size_t i = 0; i < cols->refId.size(); ++i) {
        putSvarint(refStream, (int64_t)cols->refId[i] - prevRef);
        prevRef = cols->refId[i];
        putSvarint(nextRefStream, (int64_t)cols->nextRefId[i] - prevNextRef);
        prevNextRef = cols->nextRefId[i];
    }
    if (encodeColumn(SAM_RNAME, CoderType::BWT_CM, refStream.data(), refStream.size(), streamMeta,
                     "RNAME", "varint-delta") < 0) {
        return -1;
    }
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_RNAME, tRname);
    /* RNEXT: in coordinate-sorted paired data it is almost always the same as
       RNAME.  Try "same as RNAME + sparse exceptions" against the delta-varint
       stream and keep the smaller; the losing encoder is only trialled. */
    const auto tRnext = pbgzprof::nowOrZero();
    {
        std::vector<uint8_t> exc;
        uint32_t nExc = 0, prevRec = 0;
        for (uint32_t i = 0; i < cols->nRecords; ++i) {
            if (cols->nextRefId[i] == cols->refId[i]) {
                continue;
            }
            putUvarint(exc, (uint32_t)i - prevRec);
            prevRec = (uint32_t)i;
            putSvarint(exc, cols->nextRefId[i]);
            ++nExc;
        }
        std::vector<uint8_t> diffPayload;
        putUvarint(diffPayload, nExc);
        diffPayload.insert(diffPayload.end(), exc.begin(), exc.end());

        bool allSame = true;
        for (uint32_t i = 1; i < cols->nRecords; ++i) {
            if (cols->nextRefId[i] != cols->nextRefId[0]) {
                allSame = false;
                break;
            }
        }
        std::vector<uint8_t> constPayload;
        if (allSame) {
            putSvarint(constPayload, cols->nextRefId[0]);
        }

        auto encodeTrial = [&](const std::vector<uint8_t>& d, std::vector<uint8_t>& out,
                               Json::Value& meta) -> uint32_t {
            if (d.empty()) {
                return 0;
            }
            std::vector<uint8_t> buf(d.size() * 2 + (1u << 20));
            std::shared_ptr<coder_io> io = std::make_shared<coder_io>(
                buf.data(), (int32_t)buf.size(), &ioErrSink, "RNEXT");
            CoderType picked = pickedCoder(SAM_RNEXT, CoderType::BWT_CM, PBGZ_MODE_DEFAULT);
            if (picked == CoderType::FC && (d.size() <= kBamFcMin || d.size() >= FC_MAX_LEN)) {
                picked = CoderType::BWT_CM;
            }
            std::shared_ptr<coder> c =
                makeEncoderOfType(picked, io.get(), false, CoderType::BWT_CM);
            if (c == nullptr) {
                return 0;
            }
            c->encode_line(d.data(), (uint32_t)d.size());
            c->encode_flush();
            if (io->err != coder_io::IO_OK) {
                return 0;
            }
            out.assign(buf.data(), buf.data() + io->data_len);
            meta = io->meta;
            return (uint32_t)io->data_len;
        };

        std::vector<uint8_t> varBytes, diffBytes, constBytes;
        Json::Value varMeta, diffMeta, constMeta;
        const uint32_t varDst = encodeTrial(nextRefStream, varBytes, varMeta);
        const uint32_t diffDst = encodeTrial(diffPayload, diffBytes, diffMeta);
        const uint32_t constDst = encodeTrial(constPayload, constBytes, constMeta);
        const char* mode = "varint-delta";
        const std::vector<uint8_t>* chosen = &varBytes;
        const std::vector<uint8_t>* plain = &nextRefStream;
        const Json::Value* coder = &varMeta;
        uint32_t dst = varDst;
        if (diffDst > 0 && (dst == 0 || diffDst + 8 < dst)) {
            mode = "diffexc";
            chosen = &diffBytes;
            plain = &diffPayload;
            coder = &diffMeta;
            dst = diffDst;
        }
        if (constDst > 0 && (dst == 0 || constDst + 8 < dst)) {
            mode = "const";
            chosen = &constBytes;
            plain = &constPayload;
            coder = &constMeta;
            dst = constDst;
        }
        if (dst == 0) {
            return -1;
        }
        const size_t at = (size_t)outBlockPtr->getDataLen();
        if (at + chosen->size() > outBlockPtr->getBufferSize()) {
            if (0 != outBlockPtr->ensureCapacity(at + chosen->size())) {
                return -1;
            }
        }
        memcpy(outBlockPtr->getBuffer() + at, chosen->data(), chosen->size());
        outBlockPtr->setDataLen((int64_t)(at + chosen->size()));
        Json::Value m;
        m["name"] = "RNEXT";
        m["mode"] = mode;
        m["srclen"] = (Json::Value::UInt)plain->size();
        m["dstlen"] = (Json::Value::UInt)dst;
        m["coder"] = *coder;
        streamMeta.append(m);
        appendColumnChecksum(columnChecksums_, "RNEXT", plain->data(), plain->size(), (int64_t)dst);
        recordBamFieldStats(pbgzEngine, SAM_RNEXT, (uint32_t)plain->size(), dst);
    }
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_RNEXT, tRnext);
    return 0;
}

int32_t BamCodecActuator::encodeMapqColumn(Json::Value& streamMeta)
{
    /* MAPQ: dictionary + bit-packed indices when smaller than the u8 column. */
    const auto tMapq = pbgzprof::nowOrZero();
    {
        auto trialBwt = [&](const std::vector<uint8_t>& b, std::vector<uint8_t>& bytes,
                            Json::Value& coderMeta) -> uint32_t {
            if (b.empty()) return UINT32_MAX;
            std::vector<uint8_t> out(b.size() * 2 + 1024);
            coder_err_sink sink;
            coder_io io(out.data(), (int32_t)out.size(), &sink, "trial");
            CoderFactory::applyLevel(&io, CoderType::BWT_CM, engineCompressLevel());
            std::shared_ptr<coder> c = CoderFactory::makeEncoder(CoderType::BWT_CM, &io);
            if (!c) return UINT32_MAX;
            c->encode_line(b.data(), (uint32_t)b.size());
            c->encode_flush();
            if (!sink.ok()) return UINT32_MAX;
            bytes.assign(out.data(), out.data() + io.data_len);
            coderMeta = io.meta;
            return (uint32_t)io.data_len;
        };
        auto canReuseTrial = [&](size_t sz) -> bool {
            if (compressMode() != PBGZ_MODE_DEFAULT) return false;
            CoderType picked = pickedCoder(SAM_MAPQ, CoderType::BWT_CM, PBGZ_MODE_DEFAULT);
            if (picked == CoderType::FC && (sz <= kBamFcMin || sz >= FC_MAX_LEN)) {
                picked = CoderType::BWT_CM;
            }
            return picked == CoderType::BWT_CM;
        };
        std::vector<uint8_t> table;
        std::vector<uint32_t> idx(cols->nRecords);
        std::map<uint8_t, uint32_t> seen;
        for (uint32_t i = 0; i < cols->nRecords; ++i) {
            auto it = seen.find(cols->mapq[i]);
            if (it == seen.end()) {
                uint32_t id = (uint32_t)table.size();
                seen.emplace(cols->mapq[i], id);
                table.push_back(cols->mapq[i]);
                idx[i] = id;
            } else {
                idx[i] = it->second;
            }
        }
        uint32_t width = 1;
        const uint32_t nvals = (uint32_t)table.size();
        while ((1u << width) < nvals && width < 8) ++width;
        std::vector<uint8_t> packed;
        uint32_t acc = 0, bits = 0;
        for (uint32_t i = 0; i < cols->nRecords; ++i) {
            acc |= (idx[i] & ((1u << width) - 1)) << bits;
            bits += width;
            while (bits >= 8) { packed.push_back((uint8_t)(acc & 0xff)); acc >>= 8; bits -= 8; }
        }
        if (bits) packed.push_back((uint8_t)(acc & 0xff));
        std::vector<uint8_t> rawBytes, dictBytes;
        Json::Value rawCoder, dictCoder;
        const uint32_t rawDst = trialBwt(cols->mapq, rawBytes, rawCoder);
        const uint32_t dictDst = trialBwt(packed, dictBytes, dictCoder);
        if (dictDst != UINT32_MAX && dictDst + 8 < rawDst) {
            const int32_t encRc = canReuseTrial(packed.size())
                                      ? encodeColumnFromBytes(SAM_MAPQ, packed.data(), packed.size(),
                                                              dictBytes, dictCoder, streamMeta,
                                                              "MAPQ", "dictpack")
                                      : encodeColumn(SAM_MAPQ, CoderType::BWT_CM, packed.data(),
                                                     packed.size(), streamMeta, "MAPQ", "dictpack");
            if (encRc < 0) {
                return -1;
            }
            Json::Value& mm = streamMeta[streamMeta.size() - 1];
            mm["width"] = (Json::Value::UInt)width;
            Json::Value tab(Json::arrayValue);
            for (uint32_t i = 0; i < nvals; ++i) tab.append((Json::Value::UInt)table[i]);
            mm["table"] = tab;
        } else {
            const int32_t encRc = (rawDst != UINT32_MAX && canReuseTrial(cols->mapq.size()))
                                      ? encodeColumnFromBytes(SAM_MAPQ, cols->mapq.data(),
                                                              cols->mapq.size(), rawBytes, rawCoder,
                                                              streamMeta, "MAPQ", "u8")
                                      : encodeColumn(SAM_MAPQ, CoderType::BWT_CM, cols->mapq.data(),
                                                     cols->mapq.size(), streamMeta, "MAPQ", "u8");
            if (encRc < 0) {
                return -1;
            }
        }
    }
    pbgzprof::addSince(pbgzprof::FIELD_BASE + (int)SAM_MAPQ, tMapq);
    return 0;
}

int32_t BamCodecActuator::finalizeBamBlockMeta(const Json::Value& streamMeta)
{
    /* One block checksum derived from the per-column payload hashes.  The
       per-column values themselves stay in memory only. */
    const std::string blockHash = checksumHex(ChecksumType::FarmHash128,
                                              columnChecksums_);

    Json::Value bamMeta;
    bamMeta["records"] = cols->nRecords;
    bamMeta["streams"] = streamMeta;
    bamMeta["colchk"] = (Json::Value::UInt)1;
    if (qnameSplitNseg_ > 0) {
        Json::Value qs(Json::objectValue);
        qs["sep"] = qnameSplitSep_;
        qs["nseg"] = (Json::Value::UInt)qnameSplitNseg_;
        bamMeta["qname_split"] = qs;
    }
    meta["bam"] = bamMeta;
    setChecksumMeta(meta, ChecksumType::FarmHash128, blockHash);

    coder_json metaCoder;
    const int32_t metaLen = metaCoder.encoder(meta, outBlockPtr->getMetaBuffer(), outBlockPtr->getRemain());
    if (metaLen <= 0) {
        LOG_ERROR("BamActuator: encode meta failed");
        return -1;
    }
    outBlockPtr->setMetaLen(metaLen);
    outBlockPtr->setBlockId(inBlockPtr->getBlockId());
    outBlockPtr->setBlockType(inBlockPtr->getBlockType());
    return 0;
    return 0;
}


namespace {
/* read one LEB128 varint */
inline bool readVarintPtr(const uint8_t*& p, const uint8_t* end, uint64_t& out)
{
    out = 0;
    unsigned shift = 0;
    while (p < end && shift < 64) {
        const uint8_t b = *p++;
        out |= (uint64_t)(b & 0x7f) << shift;
        if ((b & 0x80) == 0) {
            return true;
        }
        shift += 7;
    }
    return false;
}

/* zig-zag decode of a signed varint */
inline int64_t readSvarint(const uint8_t*& p, const uint8_t* end, bool& ok)
{
    uint64_t zz = 0;
    ok = readVarintPtr(p, end, zz);
    return (int64_t)((zz >> 1) ^ -(int64_t)(zz & 1));
}

/* Decodes one structured BAM block in single-purpose steps.  The stream loop and
   each column family live in their own method; per-record state is shared here. */
class BamBlockDecoder {
public:
    BamBlockDecoder(PbgzEngine* engine, Reference* ref, RoughIOBlock* in, RoughIOBlock* out,
                    const Json::Value& blockMeta)
        : pbgzEngine(engine), pRefeGene(ref), inBlockPtr(in), outBlockPtr(out),
          meta(blockMeta), bamMeta(blockMeta["bam"]), streams(bamMeta["streams"]),
          nRec(bamMeta["records"].asUInt()),
          refCount(SamInfo::getInstance().getAllChromosomeInfo().size()),
          dataBase(in->getBuffer()),
          qnameSplit(bamMeta.isMember("qname_split")),
          qnameNseg(qnameSplit ? bamMeta["qname_split"]["nseg"].asUInt() : 0),
          qnameSep(qnameSplit ? bamMeta["qname_split"]["sep"].asString() : std::string()),
          qnameSegs(qnameNseg),
          qname(nRec), flag(nRec), refId(nRec), pos(nRec), mapq(nRec),
          nextRefId(nRec), nextPos(nRec), tlen(nRec), lSeq(nRec), cigar(nRec),
          tagsLen(nRec), seqOff(nRec + 1, 0), qualMissing(nRec, 0) {}

    static void putSvarint(std::vector<uint8_t>& out, int64_t v) {
        uint64_t zz = (v < 0) ? (~((uint64_t)v) << 1) | 1u : ((uint64_t)v << 1);
        while (zz >= 0x80) {
            out.push_back((uint8_t)(zz | 0x80));
            zz >>= 7;
        }
        out.push_back((uint8_t)zz);
    }

    int32_t run() {
        initRegionFilter();
        if (decodeStreams() != 0) return -1;
        if (verifyColumnChecksum() != 0) return -1;
        if (rebuildTags() != 0) return -1;
        if (rebuildSplitQname() != 0) return -1;
        rebuildTlen();
        return emitBamRecords();
    }

private:
    PbgzEngine* pbgzEngine;
    Reference* pRefeGene;
    RoughIOBlock* inBlockPtr;
    RoughIOBlock* outBlockPtr;
    const Json::Value& meta;
    const Json::Value& bamMeta;
    const Json::Value& streams;
    const uint32_t nRec;
    const size_t refCount;
    const uint8_t* dataBase;
    std::string columnChecksums;
    const bool qnameSplit;
    const uint32_t qnameNseg;
    const std::string qnameSep;
    std::vector<std::vector<std::string>> qnameSegs;

    std::vector<std::string> qname;
    std::vector<uint16_t> flag;
    std::vector<int32_t> refId;
    std::vector<uint32_t> pos;
    std::vector<uint8_t> mapq;
    std::vector<int32_t> nextRefId;
    std::vector<int32_t> nextPos;
    std::vector<int32_t> tlen;
    std::vector<uint32_t> lSeq;
    std::vector<std::vector<uint32_t>> cigar;
    std::vector<uint32_t> tagsLen;

    bool tagStrip = false;
    bool tagTyped = false;
    bool tagSidxText = false;
    bool tagCanonicalTypes = false;
    std::vector<std::vector<std::pair<std::string, std::string>>> tagSeqs;
    std::vector<uint8_t> tagSidxRaw;
    std::vector<uint8_t> tagTidxRaw;
    std::vector<std::string> tagTypeSeqs;
    std::vector<uint32_t> tagSeqDef;
    std::map<uint32_t, uint32_t> tagTypeExc;
    std::vector<uint8_t> tagValsRaw;
    std::map<std::string, std::vector<uint8_t>> tagColDerived;
    std::map<std::string, uint32_t> tagColNValues;
    std::map<std::string, std::vector<uint8_t>> tagColVals;
    std::map<std::string, bool> tagColTyped;
    std::map<std::string, bool> tagColDelta;
    std::map<std::string, int64_t> tagColPrev;
    std::map<std::string, size_t> tagColPos;
    std::map<std::string, uint32_t> tagColIdx;
    std::map<std::string, size_t> tagColExcPos;
    std::vector<CigarOp> deriveTagOps;
    std::vector<uint8_t> deriveTagScratch;

    bool tlenHasConv = false;
    bool tlenConvMinusOne = false;
    std::vector<uint32_t> tlenExcLine;
    std::vector<int32_t> tlenExcVal;

    std::vector<uint8_t> seqAll;
    std::vector<uint32_t> seqOff;
    std::vector<uint8_t> qualAll;
    std::vector<uint8_t> qualMissing;
    bool qualMissingKnown = false;
    std::vector<uint8_t> tagAll;
    std::vector<SeqConsensusWindow> seqSelfRefWindows;
    bool regionActive = false;
    int32_t regionChr = -1;
    GenomicRegion region;

    void initRegionFilter() {
        if (pbgzEngine == nullptr) {
            return;
        }
        const std::string& spec = pbgzEngine->getParameter().refeGenePos;
        if (spec.empty()) {
            return;
        }
        regionActive = true;
        regionChr = -1;
        region = GenomicRegion{};
        if (!parseGenomicRegion(spec, region)) {
            LOG_WARNING("Invalid region \"%s\"; no records will be selected", spec.c_str());
            return;
        }
        const uint16_t idx = SamInfo::getInstance().getChrNameIndex(region.chrom);
        regionChr = (idx == 65535) ? -1 : (int32_t)idx;
    }

    bool recordInRegion(uint32_t r) const {
        if (!regionActive) {
            return true;
        }
        if (regionChr < 0 || refId[r] != regionChr) {
            return false;
        }
        const uint64_t pos1 = (pos[r] == 0xFFFFFFFFu) ? 0 : (uint64_t)pos[r] + 1;
        const uint32_t refSpan = bamCigRefSpan(cigar[r].data(), cigar[r].size());
        return region.overlaps(pos1, refSpan);
    }

    bool rebuildSeqFromDiff(const std::vector<uint8_t>& matchDiff,
                            const std::vector<uint8_t>& rawDiff,
                            bool haveSplit, bool xorMode,
                            const std::vector<uint8_t>* insDiff, bool codes) {
            const bool haveIns = insDiff != nullptr;
            if (pRefeGene == nullptr && seqSelfRefWindows.empty()) {
                LOG_ERROR("BamCodecActuator::decompress: SEQR needs a reference genome");
                return false;
            }
            const int64_t refMaxBase =
                (pRefeGene != nullptr) ? ((int64_t)pRefeGene->getSquashLength() << 2) : 0;
            seqAll.clear();
            seqAll.reserve(matchDiff.size() + rawDiff.size());
            std::vector<uint8_t> refBuf;
            size_t dfiMatch = 0;
            size_t dfiRaw = 0;
            size_t dfiIns = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                const uint32_t len = (uint32_t)lSeq[r];
                seqOff[r + 1] = seqOff[r] + len;
                if (len == 0)
                    continue;
                const uint32_t nOps = (uint32_t)cigar[r].size();
                int64_t chrStart = -1, refBase = -1;
                uint32_t refConsumed = 0;
                bool canRef = false;
                int wi = -1;
                if (!seqSelfRefWindows.empty()) {
                    const int32_t p0 = (int32_t)pos[r];
                    const uint32_t rc = bamCigRefSpan(cigar[r].data(), nOps);
                    wi = (p0 >= 0 && rc != 0)
                             ? seqConsensusWindowForRecord(seqSelfRefWindows, (uint16_t)refId[r],
                                                           flag[r], (uint64_t)p0 + 1, rc, refBase)
                             : -1;
                    canRef = wi >= 0;
                    refConsumed = rc;
                } else {
                    canRef = seqRefEligible(flag[r], refId[r], pos[r],
                                            cigar[r].data(), nOps, (int32_t)len,
                                            chrStart, refBase, refConsumed);
                    if (canRef && (refBase + (int64_t)refConsumed + 8 > refMaxBase))
                        canRef = false;
                }
                const bool useRaw = haveSplit && !canRef;
                const std::vector<uint8_t>& src = useRaw ? rawDiff : matchDiff;
                size_t& dfi = useRaw ? dfiRaw : dfiMatch;
                uint32_t rd = 0;
                int64_t rl = canRef ? refBase : 0;
                for (uint32_t oi = 0; oi < nOps; ++oi) {
                    const uint32_t op = cigOp(cigar[r][oi]);
                    uint32_t n = cigLen(cigar[r][oi]);
                    switch (op) {
                    case 0: case 7: case 8: {
                        if (rd + n > len) n = len - rd;
                        if (canRef) {
                            if (refBuf.size() < (size_t)n + 4) refBuf.resize(n + 4);
                            if (!seqSelfRefWindows.empty()) {
                                seqSquashStretch(seqSelfRefWindows[(size_t)wi].squash.data(),
                                                 refBuf.data(), n, (uint64_t)rl);
                            } else {
                                pRefeGene->getStretch2Bits1Char(refBuf.data(), n, (uint64_t)rl);
                            }
                            for (uint32_t k = 0; k < n; ++k) {
                                const uint8_t d = src[dfi++];
                                if (xorMode) {
                                    seqAll.push_back(d <= 3
                                        ? (uint8_t)kBamRefActg4[d ^ (uint8_t)(refBuf[k] & 3)]
                                        : d);
                                } else {
                                    seqAll.push_back(d ? d
                                        : (uint8_t)kBamRefActg4[refBuf[k] & 3]);
                                }
                            }
                            rl += n;
                        } else {
                            for (uint32_t k = 0; k < n; ++k) {
                                const uint8_t d = src[dfi++];
                                seqAll.push_back(codes && d <= 3 ? (uint8_t)kBamRefActg4[d] : d);
                            }
                        }
                        rd += n;
                        break;
                    }
                    case 1: case 4: {
                        if (rd + n > len) n = len - rd;
                        const bool useIns = haveIns && canRef;
                        for (uint32_t k = 0; k < n; ++k) {
                            const uint8_t d = useIns ? (*insDiff)[dfiIns++] : src[dfi++];
                            if (xorMode && !useRaw) {
                                seqAll.push_back(d <= 3 ? (uint8_t)kBamRefActg4[d & 3] : d);
                            } else if (codes && d <= 3) {
                                seqAll.push_back((uint8_t)kBamRefActg4[d]);
                            } else {
                                seqAll.push_back(d);
                            }
                        }
                        rd += n;
                        break;
                    }
                    case 2: case 3:
                        if (canRef) rl += n;
                        break;
                    default:
                        break;
                    }
                }
                while (rd < len) {
                    /* Advance the read offset like the encoder's tail loop, or it spins on one base. */
                    if (dfi >= src.size()) {
                        LOG_ERROR("BamCodecActuator::decompress: SEQR diff stream exhausted");
                        return false;
                    }
                    const uint8_t d = src[dfi++];
                    if (xorMode && !useRaw) {
                        seqAll.push_back(d <= 3 ? (uint8_t)kBamRefActg4[d & 3] : d);
                    } else if (codes && d <= 3) {
                        seqAll.push_back((uint8_t)kBamRefActg4[d]);
                    } else {
                        seqAll.push_back(d);
                    }
                    ++rd;
                }
            }
            if (dfiMatch != matchDiff.size() || (haveSplit && dfiRaw != rawDiff.size()) ||
                (haveIns && dfiIns != insDiff->size())) {
                LOG_ERROR("BamCodecActuator::decompress: SEQR stream length mismatch");
                return false;
            }
        return true;
    }

    bool decodeFollowingStream(Json::ArrayIndex& si, size_t& off, const char* expected,
                               std::vector<uint8_t>& out) {
            if (si + 1 >= (Json::ArrayIndex)streams.size() ||
                streams[si + 1]["name"].asString() != expected) {
                return false;
            }
            const Json::Value& am = streams[si + 1];
            const uint32_t adst = am["dstlen"].asUInt();
            const uint32_t asrc = am["srclen"].asUInt();
            std::shared_ptr<coder_io> aio = std::make_shared<coder_io>(
                (uint8_t*)(dataBase + off), (int32_t)adst);
            aio->meta = am["coder"];
            aio->meta["coder"] = am["coder"];
            aio->meta["dstlen"] = (Json::Value::UInt)adst;
            std::shared_ptr<coder> adec =
                CoderFactory::makeDecoder(am["coder"]["magic"].asString(), aio.get());
            if (adec == nullptr) {
                LOG_ERROR("BAM SEQ: no decoder for the %s stream", expected);
                return false;
            }
            out.resize(asrc);
            const int32_t agot = adec->decode_line(out.data(), asrc, UINT8_MAX, false);
            if (agot < 0 || (uint32_t)agot != asrc) {
                LOG_ERROR("BAM SEQ: %s stream decode failed", expected);
                return false;
            }
            appendColumnChecksum(columnChecksums, expected, out.data(), out.size(),
                                 (int64_t)adst);
            off += adst;
            ++si;
            return true;
    }

    int32_t decodePnextQnameRebuild(const Json::Value& sm, size_t dst, size_t& off) {
            /* SAM archive's PNEXT: exceptions store pnext - pos, everything else
               comes from the other record in the QNAME group. */
            const uint8_t* excBase = dataBase + off;
            off += dst;
            std::unordered_map<uint32_t, int64_t> pnExc;
            const uint32_t pairCount = sm["exceptions"].asUInt();
            if (pairCount > 0) {
                const Json::Value& es = sm["streams"][0];
                const uint32_t edst = es["dstlen"].asUInt();
                const uint32_t esrc = es["srclen"].asUInt();
                std::shared_ptr<coder_io> eio = std::make_shared<coder_io>(
                    (uint8_t*)excBase, (int32_t)edst);
                eio->meta = es["coder"];
                FieldDecoderArgs eargs;
                if (es["coder"].isMember("level")) {
                    eargs.level = es["coder"]["level"].asInt();
                }
                std::shared_ptr<coder> edec = CoderFactory::makeFieldDecoder(
                    es["coder"]["magic"].asString(), eio.get(), eargs);
                if (edec == nullptr) {
                    LOG_ERROR("BAM PNEXT: no decoder for the exception stream");
                    return -1;
                }
                std::vector<uint8_t> excRaw((size_t)esrc + 16, 0);
                const int32_t got = edec->decode_line(excRaw.data(),
                                                      (uint32_t)excRaw.size(), UINT8_MAX, false);
                if (got < 0) {
                    LOG_ERROR("BAM PNEXT: exception stream decode failed");
                    return -1;
                }
                const uint8_t* rp = excRaw.data();
                const uint8_t* rend = excRaw.data() + (size_t)got;
                std::vector<uint32_t> ordinals(pairCount);
                uint32_t ordinal = 0;
                for (uint32_t i = 0; i < pairCount; ++i) {
                    uint64_t step = 0;
                    if (!readVarintPtr(rp, rend, step)) {
                        LOG_ERROR("BAM PNEXT: exception ordinal truncated");
                        return -1;
                    }
                    ordinal += (uint32_t)step;
                    ordinals[i] = ordinal;
                }
                const bool constDelta = sm.isMember("exc_delta");
                const uint64_t constZ = constDelta ? sm["exc_delta"].asUInt64() : 0;
                for (uint32_t i = 0; i < pairCount; ++i) {
                    uint64_t z = constZ;
                    if (!constDelta && !readVarintPtr(rp, rend, z)) {
                        LOG_ERROR("BAM PNEXT: exception delta truncated");
                        return -1;
                    }
                    const int64_t delta = (int64_t)(z >> 1) ^ -(int64_t)(z & 1);
                    pnExc[ordinals[i]] = delta;
                }
            }

            std::unordered_map<std::string, std::vector<uint32_t>> groups;
            groups.reserve(nRec);
            for (uint32_t r = 0; r < nRec; ++r) {
                if ((flag[r] & 0x1u) != 0 && (flag[r] & 0x8u) == 0) {
                    groups[qname[r]].push_back(r);
                }
            }
            for (uint32_t r = 0; r < nRec; ++r) {
                const auto it = pnExc.find(r);
                if (it != pnExc.end()) {
                    nextPos[r] = (int32_t)((int64_t)pos[r] + it->second);
                    continue;
                }
                nextPos[r] = -1;
                const bool valid = (flag[r] & 0x1u) != 0 && (flag[r] & 0x8u) == 0;
                if (valid && !qname[r].empty()) {
                    const auto git = groups.find(qname[r]);
                    if (git != groups.end() && git->second.size() == 2) {
                        for (uint32_t m : git->second) {
                            if (m != r) {
                                nextPos[r] = pos[m];
                                break;
                            }
                        }
                    }
                }
            }

            std::vector<uint8_t> canon;
            canon.reserve(nRec * 2);
            int64_t prev = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                putSvarint(canon, (int64_t)nextPos[r] - prev);
                prev = nextPos[r];
            }
            appendColumnChecksum(columnChecksums, "PNEXT", canon.data(), canon.size(),
                                 (int64_t)dst);
        return 0;
    }

    int32_t decodeQnameSamqname(const Json::Value& sm, const uint8_t* payload, size_t dst) {
            const uint32_t qrecs = sm.isMember("qrecs") ? sm["qrecs"].asUInt() : nRec;
            const uint32_t qbase = sm.isMember("qbase") ? sm["qbase"].asUInt() : 0;
            if (qbase > nRec || qrecs > nRec - qbase) {
                LOG_ERROR("BAM QNAME: chunk range out of the block");
                return -1;
            }
            std::vector<std::string> names;
            if (!bamQnameDecodeColumn(sm["qmeta"], payload, dst, qrecs, names)) {
                LOG_ERROR("BAM QNAME: archive column decode failed");
                return -1;
            }
            std::vector<uint8_t> qs;
            size_t qsLen = 0;
            for (uint32_t r = 0; r < qrecs; ++r) {
                qsLen += names[r].size() + 1;
            }
            qs.reserve(qsLen);
            for (uint32_t r = 0; r < qrecs; ++r) {
                qname[qbase + r] = std::move(names[r]);
                qs.insert(qs.end(), qname[qbase + r].begin(), qname[qbase + r].end());
                qs.push_back('\n');
            }
            appendColumnChecksum(columnChecksums, "QNAME", qs.data(), qs.size(), (int64_t)dst);
        return 0;
    }

    int32_t decodeQualColumn(const Json::Value& sm, const uint8_t* payload, size_t dst,
                             const std::string& magic, const std::string& name) {
        std::shared_ptr<coder_io> io = std::make_shared<coder_io>(
            (uint8_t*)payload, (int32_t)dst);
        io->meta = sm["coder"];
        io->meta["coder"] = sm["coder"];
        io->meta["dstlen"] = (Json::Value::UInt)dst;
            qualMissingKnown = sm.isMember("qmiss_known") && sm["qmiss_known"].asUInt() != 0;
            std::vector<std::pair<uint16_t, uint16_t>> freq;
            if (sm.isMember("qual_freq")) {
                const Json::Value& fj = sm["qual_freq"];
                for (Json::ArrayIndex k = 0; k < fj.size(); ++k) {
                    freq.emplace_back((uint16_t)fj[k][0].asUInt(),
                                      (uint16_t)fj[k][1].asUInt());
                }
            }
            QualDecoderArgs args;
            args.freqTable = &freq;
            args.priorRequired = sm.isMember("prior");
            args.priorAddress = args.priorRequired ? sm["prior"].asInt64() : -1;
            AuxPayloadPtr priorBlob =
                (args.priorRequired && pbgzEngine != nullptr)
                    ? pbgzEngine->getQualPrior(inBlockPtr->getPackageIndex())
                    : AuxPayloadPtr();
            args.priorBlob = priorBlob.get();
            std::shared_ptr<qual_record_decoder> qdec =
                CoderFactory::makeQualDecoder(magic, io.get(), args);
            if (qdec == nullptr) {
                LOG_ERROR("BAM QUAL: no decoder for %s", magic.c_str());
                return -1;
            }
            size_t need = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                need += (size_t)lSeq[r];
            }
            const size_t oldSize = qualAll.size();
            qualAll.resize(oldSize + need);
            size_t qo = oldSize;
            for (uint32_t r = 0; r < nRec; ++r) {
                const uint32_t len = (uint32_t)lSeq[r];
                if (len == 0) {
                    continue;
                }
                if (qdec->decode_record(qualAll.data() + qo, len,
                                        seqAll.data() + seqOff[r], len) < 0) {
                    LOG_ERROR("BAM QUAL: record %u decode failed", r);
                    return -1;
                }
                qo += len;
            }
            appendColumnChecksum(columnChecksums, name.c_str(), qualAll.data() + oldSize,
                                 need, (int64_t)dst);
        return 0;
    }

    int32_t decodeCigarText(const Json::Value& sm, const uint8_t* payload, size_t dst,
                            size_t src, const std::string& magic) {
        std::shared_ptr<coder_io> io = std::make_shared<coder_io>(
            (uint8_t*)payload, (int32_t)dst);
        io->meta = sm["coder"];
        io->meta["coder"] = sm["coder"];
        io->meta["dstlen"] = (Json::Value::UInt)dst;
            std::shared_ptr<coder> cdec =
                CoderFactory::makeFieldDecoder(magic, io.get(), FieldDecoderArgs());
            if (cdec == nullptr) {
                LOG_ERROR("BAM CIGAR: no decoder for %s", magic.c_str());
                return -1;
            }
            const uint32_t lineCap = (uint32_t)std::max<size_t>(src + 1, 1024);
            std::vector<uint8_t> line(lineCap);
            std::vector<uint8_t> allText;
            allText.reserve(src);
            auto opChar = [](uint32_t op) -> char {
                switch (op) {
                    case 0: return 'M';
                    case 1: return 'I';
                    case 2: return 'D';
                    case 3: return 'N';
                    case 4: return 'S';
                    case 5: return 'H';
                    case 6: return 'P';
                    case 7: return '=';
                    case 8: return 'X';
                    default: return '?';
                }
            };
            for (uint32_t r = 0; r < nRec; ++r) {
                const int32_t n = cdec->decode_line(line.data(), lineCap, '\t', false);
                if (n <= 0) {
                    LOG_ERROR("BAM CIGAR: record %u decode failed", r);
                    return -1;
                }
                cigar[r].clear();
                const uint8_t* cp = line.data();
                const uint8_t* ce = line.data() + n;
                if (!(cp < ce && *cp == '*')) {
                    uint64_t len = 0;
                    bool inNum = false;
                    while (cp < ce && *cp != '\t' && *cp != '\n') {
                        const uint8_t ch = *cp++;
                        if (ch >= '0' && ch <= '9') {
                            len = len * 10 + (uint64_t)(ch - '0');
                            inNum = true;
                            continue;
                        }
                        uint32_t op;
                        switch (ch) {
                            case 'M': op = 0; break;
                            case 'I': op = 1; break;
                            case 'D': op = 2; break;
                            case 'N': op = 3; break;
                            case 'S': op = 4; break;
                            case 'H': op = 5; break;
                            case 'P': op = 6; break;
                            case '=': op = 7; break;
                            case 'X': op = 8; break;
                            default:
                                LOG_ERROR("BAM CIGAR: bad op '%c' in record %u", ch, r);
                                return -1;
                        }
                        if (!inNum || len == 0) {
                            LOG_ERROR("BAM CIGAR: bad length in record %u", r);
                            return -1;
                        }
                        cigar[r].push_back(((uint32_t)len << 4) | op);
                        len = 0;
                        inNum = false;
                    }
                    if (inNum) {
                        LOG_ERROR("BAM CIGAR: truncated op in record %u", r);
                        return -1;
                    }
                }
                std::string canon;
                for (uint32_t v : cigar[r]) {
                    canon += std::to_string(cigLen(v));
                    canon.push_back(opChar(cigOp(v)));
                }
                if (canon.empty()) {
                    canon = "*";
                }
                canon.push_back('\t');
                allText.insert(allText.end(), canon.begin(), canon.end());
            }
            appendColumnChecksum(columnChecksums, "CIGAR", allText.data(), allText.size(),
                                 (int64_t)dst);
        return 0;
    }

    int32_t decodeColumnRaw(const Json::Value& sm, const uint8_t* payload, size_t dst,
                            size_t src, const std::string& magic, const std::string& name,
                            std::vector<uint8_t>& raw) {
        std::shared_ptr<coder_io> io = std::make_shared<coder_io>(
            (uint8_t*)payload, (int32_t)dst);
        io->meta = sm["coder"];
        io->meta["coder"] = sm["coder"];
        io->meta["dstlen"] = (Json::Value::UInt)dst;
        FieldDecoderArgs decArgs;
        AuxPayloadPtr posPrior;
        if (name == "POS") {
            /* The POS encoder used the file-level prior whenever it was trained; the
               decoder must attach the same prior or coder_arith diverges. */
            posPrior = (pbgzEngine != nullptr) ? pbgzEngine->getPosPrior() : AuxPayloadPtr();
            LOG_DEBUG("POSDEC magic=%s engine_prior=%zu", magic.c_str(),
                      posPrior ? posPrior->size() : 0);
            decArgs.posPrior = posPrior.get();
            LOG_DEBUG("POSDEC passed_prior=%zu",
                      decArgs.posPrior ? decArgs.posPrior->size() : 0);
            if (sm["coder"].isMember("level")) {
                decArgs.level = sm["coder"]["level"].asInt();
            }
        }
        std::shared_ptr<coder> dec =
            CoderFactory::makeFieldDecoder(magic, io.get(), decArgs);
        if (dec == nullptr) {
            LOG_ERROR("BamCodecActuator::decompress: no decoder for magic %s", magic.c_str());
            return -1;
        }

        /* Whole-block columns: encoded with a single encode_line, decoded in one shot.
           coder_qname is the exception: it is line-based, so decode it one name at a
           time until the declared column length is filled. */
        raw.assign(src, 0);
        int32_t got = 0;
        if (magic == "coder_qname" || magic == "coder_affix_match") {
            size_t filled = 0;
            while (filled < (size_t)src) {
                const int32_t n = dec->decode_line(raw.data() + filled,
                                                   (uint32_t)(src - filled), UINT8_MAX, false);
                if (n <= 0) {
                    got = n < 0 ? n : -1;
                    break;
                }
                filled += (size_t)n;
            }
            if (got >= 0) {
                got = (int32_t)filled;
            }
        } else {
            got = dec->decode_line(raw.data(), (uint32_t)raw.size(), UINT8_MAX, false);
        }
        if (got < 0 || (size_t)got != src) {
            LOG_ERROR("BamCodecActuator::decompress: column %s decode failed (got %d of %llu)",
                      name.c_str(), got, (unsigned long long)src);
            return -1;
        }
        /* Hash the decoded column payload exactly as the encoder hashed it. */
        appendColumnChecksum(columnChecksums, name.c_str(), raw.data(), raw.size(),
                             (int64_t)dst);
        return 0;
    }

    int32_t applyQsegColumn(const Json::Value& sm, const std::string& name,
                            const std::vector<uint8_t>& raw) {
            const uint32_t seg = (uint32_t)std::strtoul(name.c_str() + 4, nullptr, 10);
            if (seg >= qnameNseg) {
                LOG_ERROR("BAM QNAME split segment index %u out of range", seg);
                return -1;
            }
            std::vector<std::string>& outSeg = qnameSegs[seg];
            outSeg.reserve(nRec);
            const std::string segMode = sm["mode"].asString();
            if (segMode == "num") {
                const uint8_t* rp = raw.data();
                const uint8_t* rend = raw.data() + raw.size();
                for (uint32_t r = 0; r < nRec; ++r) {
                    uint64_t v = 0;
                    if (!readVarintPtr(rp, rend, v)) {
                        LOG_ERROR("BAM QNAME split: numeric segment %u truncated", seg);
                        return -1;
                    }
                    outSeg.push_back(std::to_string(v));
                }
                if (rp != rend) {
                    LOG_ERROR("BAM QNAME split: numeric segment %u has trailing bytes", seg);
                    return -1;
                }
            } else if (segMode == "bin") {
                const uint8_t* rp = raw.data();
                const uint8_t* rend = raw.data() + raw.size();
                int64_t acc = 0;
                for (uint32_t r = 0; r < nRec; ++r) {
                    uint64_t zz = 0;
                    if (!readVarintPtr(rp, rend, zz)) {
                        LOG_ERROR("BAM QNAME split: binary segment %u truncated", seg);
                        return -1;
                    }
                    acc += (int64_t)(zz >> 1) ^ -(int64_t)(zz & 1);
                    outSeg.push_back(std::to_string(acc));
                }
                if (rp != rend) {
                    LOG_ERROR("BAM QNAME split: binary segment %u has trailing bytes", seg);
                    return -1;
                }
            } else if (segMode == "delta") {
                int64_t acc = 0;
                size_t start = 0;
                for (size_t i = 0; i < raw.size(); ++i) {
                    if (raw[i] == '\n') {
                        if (i > start) {
                            const std::string text((const char*)raw.data() + start, i - start);
                            acc += std::strtoll(text.c_str(), nullptr, 10);
                        }
                        outSeg.push_back(std::to_string(acc));
                        start = i + 1;
                    }
                }
                if (start < raw.size()) {
                    const std::string text((const char*)raw.data() + start, raw.size() - start);
                    acc += std::strtoll(text.c_str(), nullptr, 10);
                    outSeg.push_back(std::to_string(acc));
                }
                if (outSeg.size() != nRec) {
                    LOG_ERROR("BAM QNAME split: delta segment %u has %zu names, expected %u",
                              seg, outSeg.size(), nRec);
                    return -1;
                }
            } else {
                size_t start = 0;
                for (size_t i = 0; i < raw.size(); ++i) {
                    if (raw[i] == '\n') {
                        outSeg.emplace_back((const char*)raw.data() + start, i - start);
                        start = i + 1;
                    }
                }
                if (start < raw.size()) {
                    outSeg.emplace_back((const char*)raw.data() + start, raw.size() - start);
                }
            }
        return 0;
    }

    int32_t applyBasicColumns(const Json::Value& sm, const std::string& name,
                             const std::vector<uint8_t>& raw) {
        const uint8_t* p = raw.data();
        const uint8_t* end = raw.data() + raw.size();
        if (name == "QNAME") {
            size_t line = 0;
            size_t seg = 0;
            for (size_t i = 0; i < raw.size() && line < nRec; ++i) {
                if (raw[i] == '\n') {
                    qname[line].assign((const char*)raw.data() + seg, i - seg);
                    seg = i + 1;
                    ++line;
                }
            }
            if (line < nRec) {
                qname[line].assign((const char*)raw.data() + seg, raw.size() - seg);
            }
        } else if (name == "FLAG") {
            if (sm["mode"].asString() == "dictpack") {
                const uint32_t width = sm["width"].asUInt();
                const Json::Value& tab = sm["table"];
                const uint32_t mask = (width >= 16) ? 0xffffu : ((1u << width) - 1);
                uint32_t acc = 0, bits = 0;
                size_t bi = 0;
                for (uint32_t r = 0; r < nRec; ++r) {
                    while (bits < width && bi < raw.size()) {
                        acc |= (uint32_t)raw[bi++] << bits;
                        bits += 8;
                    }
                    const uint32_t id = acc & mask;
                    acc >>= width;
                    bits -= width;
                    flag[r] = (id < tab.size()) ? (uint16_t)tab[id].asUInt() : 0;
                }
            } else {
                for (uint32_t r = 0; r < nRec; ++r) {
                    flag[r] = (uint16_t)(raw[r * 2] | (raw[r * 2 + 1] << 8));
                }
            }
        } else if (name == "RNAME") {
            int64_t prev = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                bool ok = false;
                prev += readSvarint(p, end, ok);
                if (!ok) { return -1; }
                refId[r] = (int32_t)prev;
            }
        } else if (name == "RNEXT") {
            if (sm["mode"].asString() == "const") {
                bool ok = false;
                const int64_t v = readSvarint(p, end, ok);
                if (!ok) { return -1; }
                for (uint32_t r = 0; r < nRec; ++r) {
                    nextRefId[r] = (int32_t)v;
                }
            } else if (sm["mode"].asString() == "diffexc") {
                uint64_t nExc = 0;
                if (!readVarintPtr(p, end, nExc)) { return -1; }
                for (uint32_t r = 0; r < nRec; ++r) {
                    nextRefId[r] = refId[r];
                }
                uint32_t prevRec = 0;
                for (uint64_t k = 0; k < nExc; ++k) {
                    uint64_t d = 0;
                    if (!readVarintPtr(p, end, d)) { return -1; }
                    bool ok = false;
                    const int64_t v = readSvarint(p, end, ok);
                    if (!ok) { return -1; }
                    prevRec += (uint32_t)d;
                    if (prevRec >= nRec) {
                        LOG_ERROR("BAM RNEXT: exception index out of range");
                        return -1;
                    }
                    nextRefId[prevRec] = (int32_t)v;
                }
            } else {
                int64_t prev = 0;
                for (uint32_t r = 0; r < nRec; ++r) {
                    bool ok = false;
                    prev += readSvarint(p, end, ok);
                    if (!ok) { return -1; }
                    nextRefId[r] = (int32_t)prev;
                }
            }
        } else if (name == "POS") {
            int64_t prev = 0;
            int32_t prevRef = -1;
            for (uint32_t r = 0; r < nRec; ++r) {
                if (refId[r] != prevRef) {
                    prev = 0;
                    prevRef = refId[r];
                }
                uint64_t d = 0;
                if (!readVarintPtr(p, end, d)) { return -1; }
                prev += (int64_t)d;
                pos[r] = (int32_t)(prev == 0 ? -1 : prev - 1);
            }
        } else if (name == "MAPQ") {
            if (sm["mode"].asString() == "dictpack") {
                const uint32_t width = sm["width"].asUInt();
                const Json::Value& tab = sm["table"];
                const uint32_t mask = (width >= 8) ? 0xffu : ((1u << width) - 1);
                uint32_t acc = 0, bits = 0;
                size_t bi = 0;
                for (uint32_t r = 0; r < nRec; ++r) {
                    while (bits < width && bi < raw.size()) {
                        acc |= (uint32_t)raw[bi++] << bits;
                        bits += 8;
                    }
                    const uint32_t id = acc & mask;
                    acc >>= width;
                    bits -= width;
                    mapq[r] = (id < tab.size()) ? (uint8_t)tab[id].asUInt() : 0;
                }
            } else {
                for (uint32_t r = 0; r < nRec; ++r) {
                    mapq[r] = raw[r];
                }
            }
        } else {
            return 0;
        }
        return 1;
    }

    int32_t applyLengthCigarColumns(const Json::Value& sm, const std::string& name,
                                    const std::vector<uint8_t>& raw) {
        const uint8_t* p = raw.data();
        const uint8_t* end = raw.data() + raw.size();
        if (name == "L_SEQ" && sm["mode"].asString() == "derived") {
            for (uint32_t r = 0; r < nRec; ++r) {
                uint32_t derived = 0;
                for (uint32_t v : cigar[r]) {
                    const uint32_t op = cigOp(v);
                    if (op == 0 || op == 1 || op == 4 || op == 7 || op == 8) {
                        derived += cigLen(v);
                    }
                }
                lSeq[r] = derived;
            }
            const uint32_t cnt = sm["count"].asUInt();
            if (cnt > 0) {
                const uint8_t* rp = raw.data();
                const uint8_t* rend = raw.data() + raw.size();
                std::vector<uint32_t> lines(cnt);
                uint32_t ordinal = 0;
                for (uint32_t i = 0; i < cnt; ++i) {
                    uint64_t step = 0;
                    if (!readVarintPtr(rp, rend, step)) {
                        LOG_ERROR("BAM L_SEQ: exception ordinal truncated");
                        return -1;
                    }
                    ordinal += (uint32_t)step;
                    lines[i] = ordinal;
                }
                for (uint32_t i = 0; i < cnt; ++i) {
                    uint64_t len = 0;
                    if (!readVarintPtr(rp, rend, len) || lines[i] >= nRec) {
                        LOG_ERROR("BAM L_SEQ: exception length truncated");
                        return -1;
                    }
                    lSeq[lines[i]] = (uint32_t)len;
                }
                if (rp != rend) {
                    LOG_ERROR("BAM L_SEQ: trailing exception bytes");
                    return -1;
                }
            }
        } else if (name == "L_SEQ") {
            for (uint32_t r = 0; r < nRec; ++r) {
                uint64_t v = 0;
                if (!readVarintPtr(p, end, v)) { return -1; }
                lSeq[r] = (uint32_t)v;
            }
        } else if (name == "CIGAR_N") {
            for (uint32_t r = 0; r < nRec; ++r) {
                uint64_t v = 0;
                if (!readVarintPtr(p, end, v)) { return -1; }
                cigar[r].resize((size_t)v);
            }
        } else if (name == "CIGAR") {
            uint64_t v = 0;
            size_t used = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                for (size_t k = 0; k < cigar[r].size(); ++k) {
                    if (!readVarintPtr(p, end, v)) { return -1; }
                    cigar[r][k] = (uint32_t)v;
                    used++;
                }
            }
            (void)used;
        } else if (name == "PNEXT") {
            int64_t prev = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                bool ok = false;
                prev += readSvarint(p, end, ok);
                if (!ok) { return -1; }
                nextPos[r] = (int32_t)prev;
            }
        } else if (name == "TLEN") {
            for (uint32_t r = 0; r < nRec; ++r) {
                bool ok = false;
                const int64_t v = readSvarint(p, end, ok);
                if (!ok) { return -1; }
                tlen[r] = (int32_t)v;
            }
        } else if (name == "TLEN_R") {
            if (raw.empty()) { return -1; }
            tlenConvMinusOne = (raw[0] != 0);
            tlenHasConv = true;
            size_t xi = 1;
            uint64_t d = 0;
            uint32_t prev = 0;
            while (xi < raw.size()) {
                bool ok = false;
                d = 0;
                /* varint (line delta) */
                uint32_t shift = 0;
                while (xi < raw.size()) {
                    const uint8_t c = raw[xi++];
                    d |= (uint64_t)(c & 0x7f) << shift;
                    if (!(c & 0x80)) break;
                    shift += 7;
                }
                prev += (uint32_t)d;
                ok = false;
                int64_t val = 0;
                shift = 0;
                while (xi < raw.size()) {
                    const uint8_t c = raw[xi++];
                    val |= (int64_t)(c & 0x7f) << shift;
                    if (!(c & 0x80)) { ok = true; break; }
                    shift += 7;
                }
                if (!ok) { return -1; }
                const uint64_t zz = (uint64_t)val;
                const int32_t v = (int32_t)((zz & 1) ? (~(zz >> 1)) : (zz >> 1));
                tlenExcLine.push_back(prev);
                tlenExcVal.push_back(v);
            }
        } else {
            return 0;
        }
        return 1;
    }

    int32_t applyQualSeqColumns(const Json::Value& sm, const std::string& name,
                                const std::vector<uint8_t>& raw) {
        if (name == "QUAL") {
            qualAll.assign(raw.begin(), raw.end());
            qualMissingKnown = sm.isMember("qmiss_known") && sm["qmiss_known"].asUInt() != 0;
        } else if (name == "Q_MISS") {
            for (uint32_t r = 0; r < nRec && (size_t)(r >> 3) < raw.size(); ++r) {
                qualMissing[r] = (uint8_t)((raw[r >> 3] >> (r & 7)) & 1u);
            }
            qualMissingKnown = true;
        } else if (name == "SEQ_SELFREF") {
            SeqConsensusWindow w;
            w.windowStart = sm["wstart"].asInt64();
            w.windowBases = sm["wbases"].asInt64();
            if (sm.isMember("sparse") && sm["sparse"].asUInt() != 0) {
                const uint32_t wb = (uint32_t)w.windowBases;
                w.squash.assign((size_t)(wb >> 2) + !!(wb & 0x3) + 1, 0);
                const uint8_t* sp = raw.data();
                const uint8_t* se = raw.data() + raw.size();
                uint32_t pos = 0;
                while (sp < se) {
                    uint64_t delta = 0;
                    if (!readVarintPtr(sp, se, delta) || sp >= se) {
                        LOG_ERROR("BAM SEQ: sparse consensus truncated");
                        return -1;
                    }
                    pos += (uint32_t)delta;
                    const uint8_t code = *sp++;
                    if (pos < wb) {
                        w.squash[(size_t)(pos >> 2)] |=
                            (uint8_t)((code & 3) << (6 - 2 * (pos & 3)));
                    }
                }
            } else if (sm.isMember("unpacked") && sm["unpacked"].asUInt() != 0) {
                const uint32_t wb = (uint32_t)w.windowBases;
                w.squash.assign((size_t)(wb >> 2) + !!(wb & 0x3) + 1, 0);
                for (uint32_t i = 0; i < wb && i < raw.size(); ++i) {
                    w.squash[(size_t)(i >> 2)] |=
                        (uint8_t)((raw[i] & 3) << (6 - 2 * (i & 3)));
                }
            } else {
                w.squash.assign(raw.begin(), raw.end());
            }
            seqSelfRefWindows.push_back(std::move(w));
        } else if (name == "SEQ_NPOS") {
            const uint32_t count = sm["ncount"].asUInt();
            const bool runForm = sm["nform"].asUInt() != 0;
            const uint8_t* np = raw.data();
            const uint8_t* ne = raw.data() + raw.size();
            uint32_t pos = 0;
            if (!runForm) {
                for (uint32_t i = 0; i < count; ++i) {
                    uint64_t d = 0;
                    if (!readVarintPtr(np, ne, d)) {
                        LOG_ERROR("BAM SEQ: N positions truncated");
                        return -1;
                    }
                    pos += (uint32_t)d;
                    if (pos < seqAll.size()) {
                        seqAll[pos] = 'N';
                    }
                }
            } else {
                /* Two sections: nruns gaps, then nruns lengths. */
                const uint32_t runs = sm["nruns"].asUInt();
                std::vector<uint32_t> gaps(runs), lens(runs);
                for (uint32_t i = 0; i < runs; ++i) {
                    uint64_t v = 0;
                    if (!readVarintPtr(np, ne, v)) {
                        LOG_ERROR("BAM SEQ: N run gap section truncated");
                        return -1;
                    }
                    gaps[i] = (uint32_t)v;
                }
                for (uint32_t i = 0; i < runs; ++i) {
                    uint64_t v = 0;
                    if (!readVarintPtr(np, ne, v)) {
                        LOG_ERROR("BAM SEQ: N run length section truncated");
                        return -1;
                    }
                    lens[i] = (uint32_t)v;
                }
                uint32_t prevEnd = 0;
                for (uint32_t i = 0; i < runs; ++i) {
                    pos = prevEnd + gaps[i];
                    for (uint32_t k = 0; k < lens[i]; ++k) {
                        if (pos + k < seqAll.size()) {
                            seqAll[pos + k] = 'N';
                        }
                    }
                    prevEnd = pos + lens[i];
                }
            }
        } else if (name == "SEQ_EXC") {
            const uint32_t count = sm["exccount"].asUInt();
            const uint8_t* xp = raw.data();
            const uint8_t* xe = raw.data() + raw.size();
            uint32_t xpos = 0;
            for (uint32_t i = 0; i < count; ++i) {
                uint64_t delta = 0;
                if (!readVarintPtr(xp, xe, delta) || xp >= xe) {
                    LOG_ERROR("BAM SEQ: exception list truncated at %u", i);
                    return -1;
                }
                xpos += (uint32_t)delta;
                if (xpos >= seqAll.size()) {
                    LOG_ERROR("BAM SEQ: exception position %u out of range", xpos);
                    return -1;
                }
                seqAll[xpos] = *xp++;
            }
        } else if (name == "SEQ") {
            seqAll.assign(raw.begin(), raw.end());
            if (sm.isMember("codes") && sm["codes"].asUInt() != 0) {
                for (uint8_t& ch : seqAll) {
                    if (ch <= 3) {
                        ch = (uint8_t)kBamRefActg4[ch];
                    }
                }
            }
            for (uint32_t r = 0; r < nRec; ++r) {
                seqOff[r + 1] = seqOff[r] + lSeq[r];
            }
        } else {
            return 0;
        }
        return 1;
    }

    int32_t applySeqrColumns(const Json::Value& sm, const std::string& name,
                               const std::vector<uint8_t>& raw,
                               Json::ArrayIndex& si, size_t& off) {
        if (name == "SEQR_RUN") {
            /* Run/value split of the reference diff: "raw" holds the zero-run
               lengths, the following SEQR_VAL stream the surviving bytes. */
            const uint32_t org = sm["orgrawlen"].asUInt();
            std::vector<uint8_t> valBuf;
            if (si + 1 < (Json::ArrayIndex)streams.size() &&
                streams[si + 1]["name"].asString() == "SEQR_VAL") {
                const Json::Value& vm = streams[si + 1];
                const uint32_t vdst = vm["dstlen"].asUInt();
                const uint32_t vsrc = vm["srclen"].asUInt();
                std::shared_ptr<coder_io> vio = std::make_shared<coder_io>(
                    (uint8_t*)(dataBase + off), (int32_t)vdst);
                vio->meta = vm["coder"];
                vio->meta["coder"] = vm["coder"];
                vio->meta["dstlen"] = (Json::Value::UInt)vdst;
                std::shared_ptr<coder> vdec =
                    CoderFactory::makeDecoder(vm["coder"]["magic"].asString(), vio.get());
                if (vdec == nullptr) {
                    LOG_ERROR("BAM SEQ: no decoder for the value stream");
                    return -1;
                }
                valBuf.resize(vsrc);
                const int32_t vgot = vdec->decode_line(valBuf.data(), vsrc, UINT8_MAX, false);
                if (vgot < 0 || (uint32_t)vgot != vsrc) {
                    LOG_ERROR("BAM SEQ: value stream decode failed");
                    return -1;
                }
                appendColumnChecksum(columnChecksums, "SEQR_VAL", valBuf.data(),
                                     valBuf.size(), (int64_t)vdst);
                off += vdst;
                ++si;
            }

            std::vector<uint8_t> diff;
            diff.reserve(org);
            const uint8_t* rp = raw.data();
            const uint8_t* rend = raw.data() + raw.size();
            size_t vi = 0;
            while (rp < rend) {
                uint64_t run = 0;
                if (!readVarintPtr(rp, rend, run)) {
                    LOG_ERROR("BAM SEQ: run stream truncated");
                    return -1;
                }
                if (diff.size() + (size_t)run > org) {
                    LOG_ERROR("BAM SEQ: run overruns the diff column");
                    return -1;
                }
                diff.insert(diff.end(), (size_t)run, 0);
                if (vi < valBuf.size()) {
                    diff.push_back(valBuf[vi++]);
                }
            }
            if (vi != valBuf.size() || diff.size() != org) {
                LOG_ERROR("BAM SEQ: run/value streams do not rebuild the column");
                return -1;
            }
            std::vector<uint8_t> insBuf;
            const bool insSplit = sm.isMember("insep") && sm["insep"].asUInt() != 0;
            if (insSplit && !decodeFollowingStream(si, off, "SEQR_INS", insBuf)) {
                LOG_ERROR("BAM SEQ: missing ins stream after the reference half");
                return -1;
            }
            const bool rawSplit = sm.isMember("rawsplit") && sm["rawsplit"].asUInt() != 0;
            std::vector<uint8_t> rawBuf;
            if (rawSplit) {
                if (si + 1 >= (Json::ArrayIndex)streams.size() ||
                    streams[si + 1]["name"].asString() != "SEQR_RAW") {
                    LOG_ERROR("BAM SEQ: missing raw stream after the reference half");
                    return -1;
                }
                const Json::Value& rm = streams[si + 1];
                const uint32_t rdst = rm["dstlen"].asUInt();
                const uint32_t rsrc = rm["srclen"].asUInt();
                std::shared_ptr<coder_io> rio = std::make_shared<coder_io>(
                    (uint8_t*)(dataBase + off), (int32_t)rdst);
                rio->meta = rm["coder"];
                rio->meta["coder"] = rm["coder"];
                rio->meta["dstlen"] = (Json::Value::UInt)rdst;
                std::shared_ptr<coder> rdec =
                    CoderFactory::makeDecoder(rm["coder"]["magic"].asString(), rio.get());
                if (rdec == nullptr) {
                    LOG_ERROR("BAM SEQ: no decoder for the raw stream");
                    return -1;
                }
                rawBuf.resize(rsrc);
                const int32_t rgot = rdec->decode_line(rawBuf.data(), rsrc, UINT8_MAX, false);
                if (rgot < 0 || (uint32_t)rgot != rsrc) {
                    LOG_ERROR("BAM SEQ: raw stream decode failed");
                    return -1;
                }
                appendColumnChecksum(columnChecksums, "SEQR_RAW", rawBuf.data(),
                                     rawBuf.size(), (int64_t)rdst);
                off += rdst;
                ++si;
            }
            if (!rebuildSeqFromDiff(diff, rawBuf, rawSplit,
                                          sm.isMember("xor") && sm["xor"].asUInt() != 0,
                                          insSplit ? &insBuf : nullptr,
                                          sm.isMember("codes") && sm["codes"].asUInt() != 0)) {
                return -1;
            }
        } else if (name == "SEQR_M") {
            std::vector<uint8_t> insBuf;
            const bool insSplit = sm.isMember("insep") && sm["insep"].asUInt() != 0;
            if (insSplit && !decodeFollowingStream(si, off, "SEQR_INS", insBuf)) {
                LOG_ERROR("BAM SEQ: missing ins stream after the reference half");
                return -1;
            }
            const bool rawSplit = sm.isMember("rawsplit") && sm["rawsplit"].asUInt() != 0;
            std::vector<uint8_t> rawBuf;
            if (rawSplit) {
                if (si + 1 >= (Json::ArrayIndex)streams.size() ||
                    streams[si + 1]["name"].asString() != "SEQR_RAW") {
                    LOG_ERROR("BAM SEQ: missing raw stream after the reference half");
                    return -1;
                }
                const Json::Value& rm = streams[si + 1];
                const uint32_t rdst = rm["dstlen"].asUInt();
                const uint32_t rsrc = rm["srclen"].asUInt();
                std::shared_ptr<coder_io> rio = std::make_shared<coder_io>(
                    (uint8_t*)(dataBase + off), (int32_t)rdst);
                rio->meta = rm["coder"];
                rio->meta["coder"] = rm["coder"];
                rio->meta["dstlen"] = (Json::Value::UInt)rdst;
                std::shared_ptr<coder> rdec =
                    CoderFactory::makeDecoder(rm["coder"]["magic"].asString(), rio.get());
                if (rdec == nullptr) {
                    LOG_ERROR("BAM SEQ: no decoder for the raw stream");
                    return -1;
                }
                rawBuf.resize(rsrc);
                const int32_t rgot = rdec->decode_line(rawBuf.data(), rsrc, UINT8_MAX, false);
                if (rgot < 0 || (uint32_t)rgot != rsrc) {
                    LOG_ERROR("BAM SEQ: raw stream decode failed");
                    return -1;
                }
                appendColumnChecksum(columnChecksums, "SEQR_RAW", rawBuf.data(),
                                     rawBuf.size(), (int64_t)rdst);
                off += rdst;
                ++si;
            }
            if (!rebuildSeqFromDiff(raw, rawBuf, rawSplit,
                                          sm.isMember("xor") && sm["xor"].asUInt() != 0,
                                          insSplit ? &insBuf : nullptr,
                                          sm.isMember("codes") && sm["codes"].asUInt() != 0)) {
                return -1;
            }
        } else if (name == "SEQR") {
            std::vector<uint8_t> insBuf;
            const bool insSplit = sm.isMember("insep") && sm["insep"].asUInt() != 0;
            if (insSplit && !decodeFollowingStream(si, off, "SEQR_INS", insBuf)) {
                LOG_ERROR("BAM SEQ: missing ins stream after the reference column");
                return -1;
            }
            if (!rebuildSeqFromDiff(raw, raw, false,
                                      sm.isMember("xor") && sm["xor"].asUInt() != 0,
                                      insSplit ? &insBuf : nullptr,
                                      sm.isMember("codes") && sm["codes"].asUInt() != 0)) {
                return -1;
            }
        } else {
            return 0;
        }
        return 1;
    }

    int32_t applyTagColumns(const Json::Value& sm, const std::string& name,
                              const std::vector<uint8_t>& raw) {
        const uint8_t* p = raw.data();
        const uint8_t* end = raw.data() + raw.size();
        if (name == "TAGS_SIDX" &&
                   (sm.isMember("optseq") || sm.isMember("optseqs"))) {
            tagSeqs.clear();
            if (sm.isMember("optseq")) {
                const std::string table = sm["optseq"].asString();
                size_t pos = 0;
                while (pos < table.size()) {
                    size_t e = table.find('\n', pos);
                    if (e == std::string::npos) {
                        e = table.size();
                    }
                    std::vector<std::pair<std::string, std::string>> seq;
                    for (size_t k = pos; k + 3 <= e; k += 3) {
                        seq.emplace_back(table.substr(k, 2), table.substr(k + 2, 1));
                    }
                    tagSeqs.push_back(std::move(seq));
                    pos = e + 1;
                }
            } else {
                const Json::Value& seqs = sm["optseqs"];
                for (Json::ArrayIndex s = 0; s < seqs.size(); ++s) {
                    std::vector<std::pair<std::string, std::string>> seq;
                    const Json::Value& one = seqs[s];
                    for (Json::ArrayIndex k = 0; k < one.size(); ++k) {
                        seq.emplace_back(one[k][0].asString(), one[k][1].asString());
                    }
                    tagSeqs.push_back(std::move(seq));
                }
            }
            tagSidxRaw.assign(raw.begin(), raw.end());
            tagTyped = sm.isMember("tagtyped") && sm["tagtyped"].asUInt() != 0;
            tagSidxText = sm.isMember("sidxtext") && sm["sidxtext"].asUInt() != 0;
            tagCanonicalTypes = sm.isMember("canontype") && sm["canontype"].asUInt() != 0;
            tagTypeSeqs.clear();
            if (sm.isMember("opttypes")) {
                const std::string tt = sm["opttypes"].asString();
                size_t pos = 0;
                while (pos < tt.size()) {
                    const size_t e = tt.find('\n', pos);
                    const size_t endp = (e == std::string::npos) ? tt.size() : e;
                    tagTypeSeqs.emplace_back(tt.substr(pos, endp - pos));
                    pos = (e == std::string::npos) ? tt.size() : e + 1;
                }
            }
            tagSeqDef.clear();
            if (sm.isMember("optdef")) {
                const Json::Value& defs = sm["optdef"];
                for (Json::ArrayIndex i = 0; i < defs.size(); ++i) {
                    tagSeqDef.push_back((uint32_t)defs[i].asUInt());
                }
            }
            tagStrip = true;
        } else if (name == "TAGS_TIDX") {
            tagTidxRaw.assign(raw.begin(), raw.end());
            if (!tagSeqDef.empty()) {
                const uint8_t* ep = tagTidxRaw.data();
                const uint8_t* ee = ep + tagTidxRaw.size();
                uint32_t rec = 0;
                tagTypeExc.clear();
                while (ep < ee) {
                    uint64_t dr = 0, tv = 0;
                    if (!readVarintPtr(ep, ee, dr) || !readVarintPtr(ep, ee, tv)) {
                        break;
                    }
                    rec += (uint32_t)dr;
                    tagTypeExc[rec] = (uint32_t)tv;
                }
            }
        } else if (name == "TAGS_VALS") {
            tagValsRaw.assign(raw.begin(), raw.end());
        } else if (name.rfind("TAGV_", 0) == 0) {
            const std::string key = name.substr(5);
            tagColVals[key] = raw;
            const std::string tmode = sm["mode"].asString();
            tagColTyped[key] = tmode != "tag-vals-text";
            tagColDelta[key] = tmode == "tag-dvarint";
        } else if (name.rfind("TAGD_", 0) == 0) {
            const std::string key = name.substr(5);
            tagColDerived[key] = raw;
            tagColNValues[key] = sm["nvalues"].asUInt();
        } else if (name == "TAGS_N") {
            for (uint32_t r = 0; r < nRec; ++r) {
                uint64_t v = 0;
                if (!readVarintPtr(p, end, v)) { return -1; }
                tagsLen[r] = (uint32_t)v;
            }
        } else if (name == "TAGS") {
            tagAll.assign(raw.begin(), raw.end());
        } else {
            return 0;
        }
        return 1;
    }

    int32_t decodeStreams() {
        size_t off = 0;
        for (Json::ArrayIndex si = 0; si < streams.size(); ++si) {
            const Json::Value& sm = streams[si];
            const std::string name = sm["name"].asString();
            const size_t dst = sm["dstlen"].asUInt64();
            const size_t src = sm["srclen"].asUInt64();
            const std::string magic = sm["coder"]["magic"].asString();
            LOG_DEBUG("DECSTREAM name=%s src=%u dst=%u", name.c_str(), (unsigned)src,
                      (unsigned)dst);
            if (name == "PNEXT" && sm["mode"].asString() == "pnext_qname_rebuild") {
                if (decodePnextQnameRebuild(sm, dst, off) != 0) {
                    return -1;
                }
                continue;
            }
            if (dst == 0) {
                continue;
            }
            const uint8_t* payload = dataBase + off;
            off += dst;
            if (name == "QNAME" && sm["mode"].asString() == "samqname") {
                if (decodeQnameSamqname(sm, payload, dst) != 0) return -1;
                continue;
            }
            if (name == "QUAL" && sm["mode"].asString() == "qual") {
                if (decodeQualColumn(sm, payload, dst, magic, name) != 0) return -1;
                continue;
            }
            if (name == "CIGAR" && sm["mode"].asString() == "cigar-text") {
                if (decodeCigarText(sm, payload, dst, src, magic) != 0) return -1;
                continue;
            }
            std::vector<uint8_t> raw;
            if (decodeColumnRaw(sm, payload, dst, src, magic, name, raw) != 0) return -1;
            if (applyColumn(sm, name, dst, src, magic, raw, si, off) != 0) return -1;
        }
        return 0;
    }

    int32_t applyColumn(const Json::Value& sm, const std::string& name, size_t dst,
                        size_t src, const std::string& magic, const std::vector<uint8_t>& raw,
                        Json::ArrayIndex& si, size_t& off) {
        (void)dst;
        (void)src;
        (void)magic;
        if (name.rfind("QSEG", 0) == 0 && qnameNseg > 0) {
            return applyQsegColumn(sm, name, raw);
        }
        int32_t r = applyBasicColumns(sm, name, raw);
        if (r != 0) return r > 0 ? 0 : -1;
        r = applyLengthCigarColumns(sm, name, raw);
        if (r != 0) return r > 0 ? 0 : -1;
        r = applyQualSeqColumns(sm, name, raw);
        if (r != 0) return r > 0 ? 0 : -1;
        r = applySeqrColumns(sm, name, raw, si, off);
        if (r != 0) return r > 0 ? 0 : -1;
        r = applyTagColumns(sm, name, raw);
        if (r != 0) return r > 0 ? 0 : -1;
        LOG_ERROR("BamCodecActuator::decompress: unknown column %s", name.c_str());
        return -1;
    }

    int32_t verifyColumnChecksum() {
    if (bamMeta.isMember("colchk")) {
        ChecksumType checksumType = ChecksumType::MD5;
        const std::string expected = getChecksumMeta(meta, checksumType);
        const std::string actual = checksumHex(checksumType, columnChecksums);
        if (expected.empty() || actual != expected) {
            LOG_ERROR("BAM block aggregate checksum failed: blockid=%ld, expected=%s, got=%s",
                      (long)inBlockPtr->getBlockId(), expected.c_str(), actual.c_str());
            return -1;
        }
    }
        return 0;
    }

    bool deriveTagValue(uint32_t r, bool isMd, std::string& out) {
        if (pRefeGene == nullptr || refId[r] < 0 || lSeq[r] <= 0 || cigar[r].empty()) {
            return false;
        }
        const int64_t chrStart =
            SamInfo::getInstance().getPositionByIndex((uint16_t)refId[r]);
        if (chrStart < 0) {
            return false;
        }
        static const char kOpChars[] = "MIDNSHP=X";
        deriveTagOps.clear();
        deriveTagOps.reserve(cigar[r].size());
        for (size_t oi = 0; oi < cigar[r].size(); ++oi) {
            const uint32_t code = cigOp(cigar[r][oi]);
            if (code > 8) {
                return false;
            }
            deriveTagOps.push_back({kOpChars[code], cigLen(cigar[r][oi])});
        }
        std::string md;
        int64_t nm = 0;
        if (!deriveMdNm(pRefeGene, chrStart, (uint64_t)pos[r] + 1, flag[r], deriveTagOps,
                        seqAll.data() + seqOff[r], (uint32_t)lSeq[r], deriveTagScratch, md, nm)) {
            return false;
        }
        out = isMd ? md : std::to_string((long long)nm);
        return true;
    }

    static bool signedText(const uint8_t*& vp, const uint8_t* ve, int64_t& out) {
            bool neg = false;
            if (vp < ve && *vp == '-') {
                neg = true;
                ++vp;
            }
            uint64_t v = 0;
            bool any = false;
            while (vp < ve && *vp >= '0' && *vp <= '9') {
                v = v * 10 + (uint64_t)(*vp - '0');
                ++vp;
                any = true;
            }
            if (!any) {
                return false;
            }
            out = neg ? -(int64_t)v : (int64_t)v;
            return true;
    }

    static bool unsignedText(const uint8_t*& vp, const uint8_t* ve, uint64_t& out) {
            uint64_t v = 0;
            bool any = false;
            while (vp < ve && *vp >= '0' && *vp <= '9') {
                v = v * 10 + (uint64_t)(*vp - '0');
                ++vp;
                any = true;
            }
            out = v;
            return any;
    }

    static bool takeDelim(const uint8_t*& vp, const uint8_t* ve) {
            if (vp < ve && (*vp == '\t' || *vp == '\n')) {
                ++vp;
                return true;
            }
            return false;
    }

    int32_t appendDerivedTag(uint32_t r, const std::string& efirst, const std::string& etype,
                             const std::string& tk) {
                    auto dit = tagColDerived.find(tk);
                    if (dit == tagColDerived.end()) return -1;
                    const std::vector<uint8_t>& db = dit->second;
                    const uint32_t nv = tagColNValues[tk];
                    const uint32_t idx = tagColIdx[tk]++;
                    const uint8_t flagv =
                        (idx < nv && idx < db.size()) ? db[idx] : (uint8_t)1;
                    const bool isMd = (efirst == "MD");
                    std::string val;
                    if (flagv == 0) {
                        if (!deriveTagValue(r, isMd, val)) {
                            LOG_ERROR("BAM TAGS: cannot regenerate %s for record %u",
                                      tk.c_str(), r);
                            return -1;
                        }
                    } else {
                        auto eit = tagColExcPos.find(tk);
                        if (eit == tagColExcPos.end()) {
                            /* Exceptions start after the nvalues flag bytes. */
                            eit = tagColExcPos.emplace(tk, (size_t)nv).first;
                        }
                        size_t& ep = eit->second;
                        const size_t st = ep;
                        while (ep < db.size() && db[ep] != '\n') {
                            ++ep;
                        }
                        val.assign((const char*)db.data() + st, ep - st);
                        if (ep < db.size()) {
                            ++ep;
                        }
                    }
                    const uint8_t dtype = (uint8_t)etype[0];
                    tagAll.insert(tagAll.end(), efirst.begin(), efirst.end());
                    if (tagCanonicalTypes && dtype == 'i') {
                        const int64_t v = strtoll(val.c_str(), nullptr, 10);
                        appendCanonicalBamInt(tagAll, v);
                    } else {
                        tagAll.push_back(dtype);
                        if (dtype == 'Z' || dtype == 'H') {
                            tagAll.insert(tagAll.end(), val.begin(), val.end());
                            tagAll.push_back(0);
                        } else {
                            const int64_t v = strtoll(val.c_str(), nullptr, 10);
                            const size_t width =
                                (dtype == 'c' || dtype == 'C') ? 1
                                                               : (dtype == 's' || dtype == 'S') ? 2 : 4;
                            appendLe(tagAll, (uint32_t)(uint64_t)v, width);
                        }
                    }
                    return 0;
        return 0;
    }

    int32_t appendValueTag(uint32_t r, const std::string& tk, const std::string& vk,
                           const std::string& efirst, const std::string& etype,
                           bool& curTyped, const uint8_t*& vp, const uint8_t*& ve) {
                (void)r;
                tagAll.insert(tagAll.end(), efirst.begin(), efirst.end());
                const uint8_t type = (uint8_t)etype[0];
                const uint8_t* curTagBase = nullptr;
                const bool canonicalInt = tagCanonicalTypes && type == 'i';
                if (!canonicalInt) {
                    tagAll.push_back(type);
                }
                if (!tagColVals.empty()) {
                    auto vit = tagColVals.find(vk);
                    if (vit == tagColVals.end()) {
                        LOG_ERROR("BAM TAGS: missing value column for tag %s", vk.c_str());
                        return -1;
                    }
                    const std::vector<uint8_t>& arr = vit->second;
                    size_t& tp = tagColPos[vk];
                    vp = arr.data() + tp;
                    ve = arr.data() + arr.size();
                    curTagBase = arr.data();
                    curTyped = tagColTyped[vk];
                    if (tagColDelta[vk]) {
                        bool dok = false;
                        const int64_t d = readSvarint(vp, ve, dok);
                        if (!dok) {
                            LOG_ERROR("BAM TAGS: delta value truncated for tag %s", tk.c_str());
                            return -1;
                        }
                        int64_t& prev = tagColPrev[vk];
                        prev += d;
                        const int64_t v = prev;
                        switch (type) {
                            case 'c': appendLe(tagAll, (uint32_t)(uint8_t)v, 1); break;
                            case 'C': appendLe(tagAll, (uint32_t)(uint8_t)v, 1); break;
                            case 's': appendLe(tagAll, (uint32_t)(uint16_t)v, 2); break;
                            case 'S': appendLe(tagAll, (uint32_t)(uint16_t)v, 2); break;
                            case 'i': appendLe(tagAll, (uint32_t)(int32_t)v, 4); break;
                            case 'I': appendLe(tagAll, (uint32_t)(uint32_t)v, 4); break;
                            default:
                                LOG_ERROR("BAM TAGS: delta layout on non-integer tag %s",
                                          tk.c_str());
                                return -1;
                        }
                        tagColPos[vk] = (size_t)(vp - curTagBase);
                        curTagBase = nullptr;
                        return 0;
                    }
                }
                if (!curTyped && canonicalInt) {
                    int64_t v = 0;
                    if (!signedText(vp, ve, v) || !takeDelim(vp, ve)) {
                        LOG_ERROR("BAM TAGS: bad canonical integer text value");
                        return -1;
                    }
                    appendCanonicalBamInt(tagAll, v);
                } else if (curTyped) {
                    switch (type) {
                        case 'c': case 's': case 'i': {
                            bool ok = false;
                            const int64_t v = readSvarint(vp, ve, ok);
                            if (!ok) {
                                LOG_ERROR("BAM TAGS: signed value truncated");
                                return -1;
                            }
                            if (type == 'c') {
                                appendLe(tagAll, (uint32_t)(uint8_t)v, 1);
                            } else if (type == 's') {
                                appendLe(tagAll, (uint32_t)(uint16_t)v, 2);
                            } else {
                                appendLe(tagAll, (uint32_t)(int32_t)v, 4);
                            }
                            break;
                        }
                        case 'C': case 'S': case 'I': {
                            uint64_t v = 0;
                            if (!readVarintPtr(vp, ve, v)) {
                                LOG_ERROR("BAM TAGS: unsigned value truncated");
                                return -1;
                            }
                            appendLe(tagAll, (uint32_t)v,
                                     (type == 'C') ? 1 : (type == 'S') ? 2 : 4);
                            break;
                        }
                        case 'A': {
                            if (vp >= ve) {
                                LOG_ERROR("BAM TAGS: 'A' value truncated");
                                return -1;
                            }
                            tagAll.push_back(*vp++);
                            break;
                        }
                        case 'Z': case 'H': {
                            uint64_t len = 0;
                            if (!readVarintPtr(vp, ve, len) || len > (uint64_t)(ve - vp)) {
                                LOG_ERROR("BAM TAGS: value length truncated");
                                return -1;
                            }
                            tagAll.insert(tagAll.end(), vp, vp + (size_t)len);
                            vp += (size_t)len;
                            tagAll.push_back(0);
                            break;
                        }
                        case 'f': case 'B': {
                            uint64_t len = 0;
                            if (!readVarintPtr(vp, ve, len) || len > (uint64_t)(ve - vp)) {
                                LOG_ERROR("BAM TAGS: value length truncated");
                                return -1;
                            }
                            tagAll.insert(tagAll.end(), vp, vp + (size_t)len);
                            vp += (size_t)len;
                            break;
                        }
                        default:
                            LOG_ERROR("BAM TAGS: typed layout cannot carry type '%c'", type);
                            return -1;
                    }
                } else {
                    /* Text values: decimal integers, one char for A, and the
                       string bytes (without NUL) for Z/H. */
                    switch (type) {
                        case 'c': case 's': case 'i': {
                            int64_t v = 0;
                            if (!signedText(vp, ve, v) || !takeDelim(vp, ve)) {
                                LOG_ERROR("BAM TAGS: bad signed text value");
                                return -1;
                            }
                            if (type == 'c') {
                                appendLe(tagAll, (uint32_t)(uint8_t)v, 1);
                            } else if (type == 's') {
                                appendLe(tagAll, (uint32_t)(uint16_t)v, 2);
                            } else {
                                appendLe(tagAll, (uint32_t)(int32_t)v, 4);
                            }
                            break;
                        }
                        case 'C': case 'S': case 'I': {
                            uint64_t v = 0;
                            if (!unsignedText(vp, ve, v) || !takeDelim(vp, ve)) {
                                LOG_ERROR("BAM TAGS: bad unsigned text value");
                                return -1;
                            }
                            appendLe(tagAll, (uint32_t)v,
                                     (type == 'C') ? 1 : (type == 'S') ? 2 : 4);
                            break;
                        }
                        case 'A': {
                            if (vp >= ve || *vp == '\t' || *vp == '\n') {
                                LOG_ERROR("BAM TAGS: bad 'A' text value");
                                return -1;
                            }
                            tagAll.push_back(*vp++);
                            if (!takeDelim(vp, ve)) {
                                LOG_ERROR("BAM TAGS: missing delimiter");
                                return -1;
                            }
                            break;
                        }
                        case 'Z': case 'H': {
                            const uint8_t* vs = vp;
                            while (vp < ve && *vp != '\t' && *vp != '\n') {
                                ++vp;
                            }
                            tagAll.insert(tagAll.end(), vs, vp);
                            tagAll.push_back(0);
                            if (!takeDelim(vp, ve)) {
                                LOG_ERROR("BAM TAGS: missing delimiter");
                                return -1;
                            }
                            break;
                        }
                        default:
                            LOG_ERROR("BAM TAGS: text layout cannot carry type '%c'", type);
                            return -1;
                    }
                }
                if (curTagBase != nullptr) {
                    tagColPos[vk] = (size_t)(vp - curTagBase);
                    curTagBase = nullptr;
                }
        return 0;
    }

    int32_t rebuildRecordTags(uint32_t r, const uint8_t*& sp, const uint8_t*& se,
                              const uint8_t*& vp, const uint8_t*& ve,
                              const uint8_t*& tip, const uint8_t*& tie,
                              bool perTag, bool& curTyped) {
        (void)se;
        (void)tie;
            uint64_t seqId = 0;
            if (tagSidxText) {
                bool anyDigit = false;
                while (sp < se && *sp != '\n') {
                    if (*sp < '0' || *sp > '9') {
                        LOG_ERROR("BAM TAGS: malformed text sequence index at record %u", r);
                        return -1;
                    }
                    seqId = seqId * 10 + (uint64_t)(*sp - '0');
                    anyDigit = true;
                    ++sp;
                }
                if (!anyDigit || sp >= se || *sp != '\n') {
                    LOG_ERROR("BAM TAGS: truncated text sequence index at record %u", r);
                    return -1;
                }
                ++sp;
            } else if (!readVarintPtr(sp, se, seqId)) {
                LOG_ERROR("BAM TAGS: sequence index truncated at record %u", r);
                return -1;
            }
            if (seqId >= tagSeqs.size()) {
                LOG_ERROR("BAM TAGS: sequence index out of range at record %u", r);
                return -1;
            }
            uint64_t tid = 0;
            if (!tagSeqDef.empty()) {
                auto eit = tagTypeExc.find(r);
                tid = (eit != tagTypeExc.end())
                          ? eit->second
                          : ((seqId < tagSeqDef.size()) ? tagSeqDef[seqId] : 0);
            } else if (!tagTypeSeqs.empty() && !readVarintPtr(tip, tie, tid)) {
                LOG_ERROR("BAM TAGS: type index truncated at record %u", r);
                return -1;
            }
            size_t eidx = 0;
            const size_t start = tagAll.size();
            const bool emptySeq = tagSeqs[(size_t)seqId].empty();
            for (const auto& e : tagSeqs[(size_t)seqId]) {
                const std::string etype =
                    (!tagTypeSeqs.empty() && tid < tagTypeSeqs.size() && eidx < tagTypeSeqs[tid].size())
                        ? std::string(1, tagTypeSeqs[tid][eidx])
                        : e.second;
                ++eidx;
                if (e.first.size() != 2 || etype.size() != 1) {
                    LOG_ERROR("BAM TAGS: malformed sequence table");
                    return -1;
                }
                const std::string tk = e.first + etype;
                const std::string vk = e.first + etype;
                if (tagColDerived.find(tk) != tagColDerived.end()) {
                    if (appendDerivedTag(r, e.first, etype, tk) != 0) return -1;
                    continue;
                }
                if (appendValueTag(r, tk, vk, e.first, etype, curTyped, vp, ve) != 0) return -1;
            }
            if (!perTag && !tagTyped && emptySeq) {
                /* The text encoder writes one newline for a record with no tags. */
                if (vp < ve && *vp == '\n') {
                    ++vp;
                } else {
                    LOG_ERROR("BAM TAGS: missing empty-record newline");
                    return -1;
                }
            }
            tagsLen[r] = (uint32_t)(tagAll.size() - start);
        return 0;
    }

    int32_t rebuildTags() {
        if (!tagStrip) {
            return 0;
        }
        tagAll.clear();
        const uint8_t* sp = tagSidxRaw.data();
        const uint8_t* se = sp + tagSidxRaw.size();
        const uint8_t* vp = tagValsRaw.data();
        const uint8_t* ve = vp + tagValsRaw.size();
        const uint8_t* tip = tagTidxRaw.data();
        const uint8_t* tie = tip + tagTidxRaw.size();
        const bool perTag = !tagColVals.empty() || !tagColDerived.empty();
        bool curTyped = tagTyped;
        for (uint32_t r = 0; r < nRec; ++r) {
            if (rebuildRecordTags(r, sp, se, vp, ve, tip, tie, perTag, curTyped) != 0) {
                return -1;
            }
        }
        if (sp != se || (!perTag && vp != ve)) {
            LOG_ERROR("BAM TAGS: trailing sequence/value data");
            return -1;
        }
        return 0;
    }

    int32_t rebuildSplitQname() {
        if (qnameNseg == 0) {
            return 0;
        }
        for (uint32_t s = 0; s < qnameNseg; ++s) {
            if (qnameSegs[s].size() != nRec) {
                LOG_ERROR("BAM QNAME split: segment %u has %zu names, expected %u",
                          s, qnameSegs[s].size(), nRec);
                return -1;
            }
        }
        for (uint32_t r = 0; r < nRec; ++r) {
            qname[r].clear();
            for (uint32_t s = 0; s < qnameNseg; ++s) {
                if (s != 0) {
                    qname[r] += qnameSep;
                }
                qname[r] += qnameSegs[s][r];
            }
        }
        return 0;
    }

    void rebuildTlen() {
        if (tlenExcLine.empty() && !tlenHasConv) {
            return;
        }
        std::vector<uint32_t> span(nRec, 0);
        for (uint32_t r = 0; r < nRec; ++r) {
            span[r] = bamCigRefSpan(cigar[r].data(), cigar[r].size());
        }
        std::map<std::pair<int64_t, int64_t>, uint32_t> mateMap;
        for (uint32_t r = 0; r < nRec; ++r) {
            const int64_t p = (int32_t)pos[r];
            const int64_t np = nextPos[r];
            if (p >= 0 && np >= 0)
                mateMap[{p, np}] = r;
        }
        for (uint32_t r = 0; r < nRec; ++r) {
            auto it = mateMap.find({nextPos[r], (int32_t)pos[r]});
            const uint32_t m = (it != mateMap.end()) ? it->second : nRec;
            const uint32_t ms = (m < nRec) ? span[m] : 0;
            tlen[r] = bamTlenCompute(flag[r], refId[r], (int64_t)(int32_t)pos[r],
                                     nextRefId[r], nextPos[r],
                                     span[r], ms, tlenConvMinusOne);
        }
        for (size_t i = 0; i < tlenExcLine.size(); ++i)
            tlen[tlenExcLine[i]] = tlenExcVal[i];
    }

    int32_t emitBamRecords() {
        std::vector<uint8_t> rec;
        rec.reserve(128);
        size_t tagOff = 0;
        size_t qualReadOff = 0;
        for (uint32_t r = 0; r < nRec; ++r) {
            if (!recordInRegion(r)) {
                tagOff += tagsLen[r];
                qualReadOff += lSeq[r];
                continue;
            }
            if (appendOneBamRecord(r, rec, tagOff, qualReadOff) != 0) {
                return -1;
            }
        }
        return 0;
    }

    int32_t appendOneBamRecord(uint32_t r, std::vector<uint8_t>& rec,
                               size_t& tagOff, size_t& qualReadOff) {
        const std::string& qn = qname[r];
        if (qn.empty()) {
            return 0;   /* invalid record: the textual path drops it too */
        }
        const uint32_t seqLen = lSeq[r];
        const int32_t rid = (refId[r] >= 0 && (size_t)refId[r] < refCount) ? refId[r] : -1;
        const int32_t bpos = (rid >= 0 && pos[r] != 0xFFFFFFFFu) ? (int32_t)pos[r] : -1;
        const int32_t nrid = (nextRefId[r] >= 0 && (size_t)nextRefId[r] < refCount)
                                 ? nextRefId[r] : -1;
        const int32_t bnext = (nrid >= 0 && nextPos[r] >= 0) ? (int32_t)nextPos[r] : -1;
        const std::vector<uint32_t>& cig = cigar[r];
        const uint16_t nCigar = (uint16_t)cig.size();
        int64_t refSpan = 0;
        for (size_t k = 0; k < cig.size(); ++k) {
            const uint32_t op = cigOp(cig[k]);
            if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) {
                refSpan += cigLen(cig[k]);
            }
        }
        uint16_t bin = bamrec::kUnmappedBin;
        if (bpos >= 0) {
            const int64_t end = (int64_t)bpos + (refSpan > 0 ? refSpan : 1);
            bin = bamrec::samReg2Bin(bpos, end);
        }
        const size_t qnLen = std::min<size_t>(qn.size(), 254);
        const uint8_t lReadName = (uint8_t)(qnLen + 1);

        bool qualIsMissing = false;
        const uint8_t* qseg = nullptr;
        if (seqLen > 0) {
            qseg = qualAll.data() + qualReadOff;
            if (qualMissingKnown) {
                qualIsMissing = qualMissing[r] != 0;
            } else {
                /* Older files: all-'*' is the only missing-quality signal. */
                bool allStar = true;
                for (uint32_t qi = 0; qi < seqLen; ++qi) {
                    if (qseg[qi] != '*') {
                        allStar = false;
                        break;
                    }
                }
                qualIsMissing = allStar;
            }
            qualReadOff += seqLen;
        }

        rec.clear();
        rec.reserve(64 + qnLen + (size_t)nCigar * 4 + ((size_t)seqLen + 1) / 2 +
                    (size_t)seqLen + tagsLen[r] + 8);
        bamrec::putI32(rec, 0);   /* block_size placeholder */
        bamrec::putI32(rec, rid);
        bamrec::putI32(rec, bpos);
        bamrec::putU8(rec, lReadName);
        bamrec::putU8(rec, mapq[r]);
        bamrec::putU16(rec, bin);
        bamrec::putU16(rec, nCigar);
        bamrec::putU16(rec, flag[r]);
        bamrec::putI32(rec, (int32_t)seqLen);
        bamrec::putI32(rec, nrid);
        bamrec::putI32(rec, bnext);
        bamrec::putI32(rec, tlen[r]);
        rec.insert(rec.end(), qn.begin(), qn.begin() + (std::ptrdiff_t)qnLen);
        rec.push_back(0);
        for (size_t k = 0; k < cig.size(); ++k) {
            bamrec::putU32(rec, cig[k]);
        }
        const size_t seqAt = rec.size();
        rec.resize(seqAt + ((size_t)seqLen + 1) / 2, 0);
        for (uint32_t i = 0; i < seqLen; ++i) {
            const int nib = bamrec::baseNibble((char)seqAll[seqOff[r] + i]);
            if (i & 1u) {
                rec[seqAt + (i >> 1)] |= (uint8_t)(nib & 0xF);
            } else {
                rec[seqAt + (i >> 1)] |= (uint8_t)((nib & 0xF) << 4);
            }
        }
        if (seqLen > 0) {
            if (qualIsMissing) {
                rec.insert(rec.end(), seqLen, (uint8_t)0xFF);
            } else {
                /* Keep the original BAM QUAL bytes: phred = ascii - 33. */
                for (uint32_t qi = 0; qi < seqLen; ++qi) {
                    rec.push_back((uint8_t)(qseg[qi] - 33));
                }
            }
        }
        if (tagsLen[r] > 0) {
            rec.insert(rec.end(), tagAll.begin() + (std::ptrdiff_t)tagOff,
                       tagAll.begin() + (std::ptrdiff_t)(tagOff + tagsLen[r]));
            tagOff += tagsLen[r];
        }
        const int32_t blockSize = (int32_t)(rec.size() - 4);
        memcpy(rec.data(), &blockSize, 4);

        if ((size_t)outBlockPtr->getDataLen() + rec.size() > outBlockPtr->getBufferSize()) {
            if (0 != outBlockPtr->ensureCapacity((size_t)outBlockPtr->getDataLen() + rec.size())) {
                LOG_ERROR("BamCodecActuator::decompress: output buffer grow failed");
                return -1;
            }
        }
        memcpy(outBlockPtr->getBuffer() + outBlockPtr->getDataLen(), rec.data(), rec.size());
        outBlockPtr->setDataLen(outBlockPtr->getDataLen() + (int64_t)rec.size());
        return 0;
    }
};

}  // namespace

int32_t BamCodecActuator::decompress()
{
    if (inBlockPtr == nullptr || outBlockPtr == nullptr) {
        LOG_ERROR("Invalid parameter for BAM decompression");
        return -1;
    }

    /* The decompression dispatcher may have decoded the meta already to select
       this actuator; reuse it instead of decoding the JSON a second time. */
    if (meta.isNull()) {
        coder_json metaCoder;
        metaCoder.decoder(inBlockPtr->getMetaBuffer(), (int32_t)inBlockPtr->getMetaLen(), meta);
    }
    if (!meta.isMember("bam")) {
        LOG_ERROR("BamCodecActuator::decompress: non-BAM compressed block");
        return -1;
    }
    if (meta["bam"]["records"].asUInt() == 0) {
        return 0;
    }
    BamBlockDecoder decoder(pbgzEngine, pRefeGene, inBlockPtr, outBlockPtr, meta);
    if (decoder.run() != 0) {
        return -1;
    }
    outBlockPtr->setBamPrebuilt(true);
    return 0;
}

void bamProbeSeqMatchCoder(RoughIOBlock* block, Reference* reference, PreprocessInfo& info,
                           uint8_t level)
{
    if (block == nullptr || block->getBamColumns() == nullptr) {
        return;
    }
    std::lock_guard<std::mutex> probeLock(info.seqProbeMutex);
    /* Same sampling schedule as the SAM actuator's match-coder probe, but driven from the
       serial reader thread so every block sees the same verdict. */
    if (info.seqProbeDone) {
        return;
    }
    const uint32_t probeBlockId = (uint32_t)block->getBlockId();
    const bool probeFirst = (info.seqProbeSamples == 0);
    if (!probeFirst && probeBlockId < info.seqProbeNextBlock) {
        return;
    }
    BamColumns* cols = block->getBamColumns().get();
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
    const bool refUsable = (reference != nullptr) && referenceLinesUpWithHeader(reference);
    const bool splitMode = (info.seqSplitMode.load(std::memory_order_relaxed) == 1);
    std::vector<uint8_t> diff;
    diff.reserve(cols->seq.size());
    std::vector<uint8_t> refBuf;
    size_t sOff = 0;
    size_t cOff = 0;
    if (!refUsable) {
        /* No usable input reference: SAM builds a block consensus and codes against it.
           Sample the same payload here, or the coder verdict is taken from the wrong data. */
        std::vector<SeqConsensusWindow> windows;
        const bool haveCons = bamBuildConsensus(*cols, level, windows);
        std::vector<uint8_t> refBuf;
        for (uint32_t r = 0; r < cols->nRecords; ++r) {
            const uint32_t len = (uint32_t)(cols->lSeq[r] > 0 ? cols->lSeq[r] : 0);
            const uint32_t nOps = cols->cigarLen[r];
            const uint32_t* ops = cols->cigar.data() + cOff;
            int64_t relPos = -1;
            int wi = -1;
            bool use = false;
            if (haveCons && len > 0 && nOps > 0 && cols->refId[r] >= 0 &&
                !(cols->flag[r] & 0x4u) && cols->pos[r] >= 0) {
                wi = seqConsensusWindowForRecord(windows, (uint16_t)cols->refId[r], cols->flag[r],
                                                 cols->pos[r] + 1, bamCigRefSpan(ops, nOps),
                                                 relPos);
                use = wi >= 0;
            }
            uint32_t rd = 0;
            int64_t rp = use ? relPos : 0;
            for (uint32_t oi = 0; oi < nOps; ++oi) {
                const uint32_t op = cigOp(ops[oi]);
                uint32_t n = cigLen(ops[oi]);
                if (op == 0 || op == 7 || op == 8) {
                    if (rd + n > len) n = len - rd;
                    if (use) {
                        if (refBuf.size() < (size_t)n + 4) {
                            refBuf.resize((size_t)n + 4);
                        }
                        seqSquashStretch(windows[(size_t)wi].squash.data(), refBuf.data(), n,
                                         (uint64_t)rp);
                    }
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = cols->seq[sOff + rd + k];
                        if (!bamIsActg(ch)) {
                            return;
                        }
                        diff.push_back(use ? (uint8_t)(bamActgCode(ch) ^ (uint8_t)(refBuf[k] & 3))
                                           : (uint8_t)bamActgCode(ch));
                    }
                    if (use) rp += n;
                    rd += n;
                } else if (op == 1 || op == 4) {
                    if (rd + n > len) n = len - rd;
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = cols->seq[sOff + rd + k];
                        if (!bamIsActg(ch)) {
                            return;
                        }
                        diff.push_back(bamActgCode(ch));
                    }
                    rd += n;
                } else if (op == 2 || op == 3) {
                    if (use) rp += n;
                }
            }
            while (rd < len) {
                const uint8_t ch = cols->seq[sOff + rd];
                if (!bamIsActg(ch)) {
                    return;
                }
                diff.push_back(bamActgCode(ch));
                ++rd;
            }
            sOff += len;
            cOff += nOps;
            if (diff.size() >= (4u << 20)) {
                break;
            }
        }
        /* Reusing the stretch buffer inside the loop is required for correctness. */
        (void)0;
    } else {
    const int64_t refMaxBase = (int64_t)reference->getSquashLength() << 2;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t len = (uint32_t)(cols->lSeq[r] > 0 ? cols->lSeq[r] : 0);
        const uint32_t nOps = cols->cigarLen[r];
        const uint32_t* ops = cols->cigar.data() + cOff;
        int64_t chrStart = -1, refBase = -1;
        uint32_t refConsumed = 0;
        bool canRef = false;
        if (len > 0) {
            canRef = seqRefEligible(cols->flag[r], cols->refId[r], cols->pos[r], ops, nOps,
                                    (int32_t)len, chrStart, refBase, refConsumed);
            if (canRef && (refBase + (int64_t)refConsumed + 8 > refMaxBase)) {
                canRef = false;
            }
        }
        uint32_t rd = 0;
        int64_t rl = canRef ? refBase : 0;
        for (uint32_t oi = 0; oi < nOps; ++oi) {
            const uint32_t op = cigOp(ops[oi]);
            uint32_t n = cigLen(ops[oi]);
            if (op == 0 || op == 7 || op == 8) {
                if (rd + n > len) n = len - rd;
                if (canRef) {
                    if (refBuf.size() < (size_t)n + 4) {
                        refBuf.resize(n + 4);
                    }
                    reference->getStretch2Bits1Char(refBuf.data(), n, (uint64_t)rl);
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = cols->seq[sOff + rd + k];
                        if (!bamIsActg(ch)) {
                            return;   /* mixed payload: keep the pre-selection verdict */
                        }
                        diff.push_back(bamActgCode(ch) ^ (uint8_t)(refBuf[k] & 3));
                    }
                    rl += n;
                } else if (!splitMode) {
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = cols->seq[sOff + rd + k];
                        if (!bamIsActg(ch)) {
                            return;
                        }
                        diff.push_back(bamActgCode(ch));
                    }
                }
                rd += n;
            } else if (op == 1 || op == 4) {
                if (rd + n > len) n = len - rd;
                if (!splitMode) {
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = cols->seq[sOff + rd + k];
                        if (!bamIsActg(ch)) {
                            return;
                        }
                        diff.push_back(bamActgCode(ch));
                    }
                }
                rd += n;
            } else if (op == 2 || op == 3) {
                if (canRef) rl += n;
            }
        }
        if (!splitMode) {
            while (rd < len) {
                const uint8_t ch = cols->seq[sOff + rd];
                if (!bamIsActg(ch)) {
                    return;
                }
                diff.push_back(bamActgCode(ch));
                ++rd;
            }
        }
        sOff += len;
        cOff += nOps;
        if (diff.size() >= (4u << 20)) {
            break;
        }
    }
    }
    if (diff.empty()) {
        return;
    }
    uint32_t fc = 0, ctx = 0, ak = 0;
    uint64_t fcu = 0, ctxu = 0, aku = 0;
    const bool okFc = seqTrialCoder(CoderType::FC, diff.data(), (uint32_t)diff.size(), level,
                                    false, fc, fcu);
    const bool okCtx = seqTrialCoder(CoderType::ARITH_CTX, diff.data(), (uint32_t)diff.size(),
                                     level, false, ctx, ctxu);
    uint32_t bwt = 0;
    uint64_t bwtUs = 0;
    const bool okBwt = seqTrialCoder(CoderType::BWT_CM, diff.data(), (uint32_t)diff.size(),
                                     level, false, bwt, bwtUs);
    const bool okAk = seqTrialCoder(CoderType::ARITH_K, diff.data(), (uint32_t)diff.size(), level,
                                    false, ak, aku);
    if (!okAk) {
        info.seqProbeDone = true;
        info.seqProbeSamples = 1;
        return;
    }
    if (!okFc) { fc = ak; fcu = aku; }
    if (!okCtx) { ctx = ak; ctxu = aku; }

    info.seqProbeFcSize += fc;
    info.seqProbeCtxSize += ctx;
    info.seqProbeAkSize += ak;
    info.seqProbeFcUs += fcu;
    info.seqProbeCtxUs += ctxu;
    info.seqProbeAkUs += aku;
    ++info.seqProbeSamples;
    int32_t chosen;
    if (!refUsable) {
        /* Consensus payload: SAM's raw-split candidate trials FC against BWT and keeps
           the smaller.  Pick the smallest of the candidates we measured. */
        chosen = (int32_t)CoderType::FC;
        uint32_t best = fc;
        if (okBwt && bwt < best) { best = bwt; chosen = (int32_t)CoderType::BWT_CM; }
        if (okCtx && ctx < best) { best = ctx; chosen = (int32_t)CoderType::ARITH_CTX; }
        if (okAk && ak < best) { best = ak; chosen = (int32_t)CoderType::ARITH_K; }
    } else {
        chosen = (int32_t)seqDecideCoder(info.seqProbeFcSize, info.seqProbeCtxSize,
                                        info.seqProbeAkSize, info.inputTotalBytes);
    }
    info.seqChosenCoder.store(chosen, std::memory_order_relaxed);
    info.seqMatchCoder.store(chosen, std::memory_order_relaxed);
    if (probeFirst) {
        info.seqProbeFirstBlock = probeBlockId;
        info.seqProbeNextBlock = probeBlockId + 8;
        info.seqProbeDone = true;
    } else if (info.seqProbeSamples >= 4) {
        info.seqProbeDone = true;
    } else if (info.seqProbeSamples == 2) {
        info.seqProbeNextBlock = info.seqProbeFirstBlock + 32;
    } else if (info.seqProbeSamples == 3) {
        info.seqProbeNextBlock = info.seqProbeFirstBlock + 128;
    }
}
