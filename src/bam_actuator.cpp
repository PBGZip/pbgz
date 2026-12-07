/*
 * bam_actuator.cpp - column-wise BAM compression without SAM text. See bam_actuator.h.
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

#include <algorithm>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include "bam_actuator.h"

#include <string.h>

#include "bam_record.h"

#include <string>
#include <vector>

#include "coder/coder_fc.h"
#include "coder/coder_json.h"
#include "coder/id_int_model.h"
#include "compress_engine.h"
#include "pbgz_stat.h"
#include "coder_factory.h"
#include "sam_field_rules.h"
#include "sam_info.h"
#include "sam_qname_column.h"
#include "sam_seq_payload.h"
#include "seq_stream_util.h"
#include "log/logger.h"
#include "preprocess_info.h"
#include "profile_stats.h"
#include "utils/checksum.h"

namespace {

/* Append v as n little-endian bytes. */
void appendLe(std::vector<uint8_t>& out, uint32_t v, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        out.push_back((uint8_t)((v >> (8 * i)) & 0xff));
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

static inline uint32_t cigLen(uint32_t v) { return v >> 4; }
static inline uint32_t cigOp(uint32_t v) { return v & 0xf; }

/* QUAL byte offset in a serialized BAM record (after var fields). */
static bool bamRecQualOffset(const std::vector<uint8_t>& rec, size_t& off)
{
    if (rec.size() < 36) {
        return false;
    }
    const uint32_t lReadName = rec[12];
    uint16_t nCigar = 0;
    uint32_t lSeq = 0;
    memcpy(&nCigar, rec.data() + 16, sizeof(nCigar));
    memcpy(&lSeq, rec.data() + 20, sizeof(lSeq));
    const size_t q = 36 + (size_t)lReadName + (size_t)nCigar * 4 + ((size_t)lSeq + 1) / 2;
    if (q + lSeq > rec.size()) {
        return false;
    }
    off = q;
    return true;
}

/* coder_fc rejects some very small inputs even above its advertised FC_MIN_LEN
   (fc_encode fails on e.g. 34 bytes); BAM streams use this safer floor. */
static constexpr size_t kBamFcMin = 256;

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
    : CodecActuator(inPtr, outPtr, engine), cols(nullptr), pRefeGene(pRef)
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

uint32_t BamCodecActuator::pickedFor(uint32_t fieldIdx, CoderType fallback) const
{
    const PreprocessInfo* preInfo = (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
    if (preInfo != nullptr) {
        return (uint32_t)preInfo->coderFor(fieldIdx, fallback);
    }
    return (uint32_t)fallback;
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
    if (compressMode() == PBGZ_MODE_ARCHIVE) {
        /* Honour the trial verdict, then fall back for coder_fc's whole-block
           size window (small columns cannot use it). */
        CoderType picked = pickedCoder(fieldIdx, CoderType::BWT_CM, PBGZ_MODE_ARCHIVE);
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
        coder = makeFieldEncoder(fieldIdx, fallback, io.get(), false);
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
    recordBamFieldStats(pbgzEngine, (statFieldIdx == UINT32_MAX) ? fieldIdx : statFieldIdx,
                        (uint32_t)size, (uint32_t)io->data_len);
    return (int32_t)io->data_len;
}


int32_t BamCodecActuator::encodeTagsColumn(Json::Value& streamMeta)
{
    auto rawTags = [&]() -> int32_t {
        std::vector<uint8_t> tagLenStream;
        tagLenStream.reserve(cols->tagsLen.size() * 2);
        for (size_t i = 0; i < cols->tagsLen.size(); ++i) {
            putUvarint(tagLenStream, cols->tagsLen[i]);
        }
        if (encodeColumn(SAM_FIELD_COUNT, CoderType::BWT_CM, tagLenStream.data(),
                         tagLenStream.size(), streamMeta, "TAGS_N", "varint") < 0) {
            return -1;
        }
        return encodeColumn(SAM_FIELD_COUNT, CoderType::BWT_CM, cols->tags.data(),
                            cols->tags.size(), streamMeta, "TAGS", "bytes");
    };

    if (compressMode() != PBGZ_MODE_ARCHIVE || cols->tags.empty()) {
        return rawTags();
    }

    /* The SAM archive's opt_strip layout: a per-block table of tag/type
       sequences, one index per record, and one values stream.  Values are
       tried as typed (varint/length+bytes) and as text; the smaller wins. */
    std::map<std::string, uint32_t> seqMap;
    std::vector<std::vector<std::pair<std::string, std::string>>> seqs;
    std::vector<uint8_t> sidx;
    std::vector<uint8_t> typed;
    std::vector<uint8_t> text;
    bool textOk = true;
    sidx.reserve(cols->nRecords * 2);
    typed.reserve(cols->tags.size());
    text.reserve(cols->tags.size());

    size_t off = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint8_t* p = cols->tags.data() + off;
        const uint8_t* end = p + cols->tagsLen[r];
        off += cols->tagsLen[r];
        std::string key;
        std::vector<std::pair<std::string, std::string>> entries;
        while (p < end) {
            if ((size_t)(end - p) < 3) {
                return rawTags();
            }
            const uint8_t type = p[2];
            size_t vlen = 0;
            if (!bamAuxValueLen(p + 3, end, type, vlen)) {
                return rawTags();
            }
            key.append((const char*)p, 3);
            entries.emplace_back(std::string((const char*)p, 2),
                                 std::string(1, (char)type));
            switch (type) {
                case 'c': {
                    int8_t v = 0;
                    memcpy(&v, p + 3, 1);
                    putSvarint(typed, (int64_t)v);
                    if (textOk) {
                        char buf[16];
                        const int n = snprintf(buf, sizeof(buf), "%d", (int)v);
                        text.insert(text.end(), buf, buf + n);
                    }
                    break;
                }
                case 'C': {
                    const uint8_t v = p[3];
                    putUvarint(typed, v);
                    if (textOk) {
                        char buf[16];
                        const int n = snprintf(buf, sizeof(buf), "%u", (unsigned)v);
                        text.insert(text.end(), buf, buf + n);
                    }
                    break;
                }
                case 's': {
                    int16_t v = 0;
                    memcpy(&v, p + 3, 2);
                    putSvarint(typed, (int64_t)v);
                    if (textOk) {
                        char buf[16];
                        const int n = snprintf(buf, sizeof(buf), "%d", (int)v);
                        text.insert(text.end(), buf, buf + n);
                    }
                    break;
                }
                case 'S': {
                    uint16_t v = 0;
                    memcpy(&v, p + 3, 2);
                    putUvarint(typed, v);
                    if (textOk) {
                        char buf[16];
                        const int n = snprintf(buf, sizeof(buf), "%u", (unsigned)v);
                        text.insert(text.end(), buf, buf + n);
                    }
                    break;
                }
                case 'i': {
                    int32_t v = 0;
                    memcpy(&v, p + 3, 4);
                    putSvarint(typed, (int64_t)v);
                    if (textOk) {
                        char buf[24];
                        const int n = snprintf(buf, sizeof(buf), "%d", v);
                        text.insert(text.end(), buf, buf + n);
                    }
                    break;
                }
                case 'I': {
                    uint32_t v = 0;
                    memcpy(&v, p + 3, 4);
                    putUvarint(typed, v);
                    if (textOk) {
                        char buf[24];
                        const int n = snprintf(buf, sizeof(buf), "%u", v);
                        text.insert(text.end(), buf, buf + n);
                    }
                    break;
                }
                case 'A':
                    typed.push_back(p[3]);
                    if (textOk) {
                        /* A tab/newline in the value is a text-mode delimiter. */
                        if (p[3] == '\t' || p[3] == '\n') {
                            textOk = false;
                        } else {
                            text.push_back(p[3]);
                        }
                    }
                    break;
                case 'Z': case 'H':
                    putUvarint(typed, vlen);
                    typed.insert(typed.end(), p + 3, p + 3 + vlen);
                    if (textOk) {
                        /* SAM text has no trailing NUL. */
                        const uint8_t* vs = p + 3;
                        const size_t vn = vlen - 1;
                        if (memchr(vs, '\t', vn) != nullptr ||
                            memchr(vs, '\n', vn) != nullptr) {
                            textOk = false;
                        } else {
                            text.insert(text.end(), vs, vs + vn);
                        }
                    }
                    break;
                case 'f': case 'B':
                    putUvarint(typed, vlen);
                    typed.insert(typed.end(), p + 3, p + 3 + vlen);
                    textOk = false;
                    break;
                default:
                    return rawTags();
            }
            if (textOk) {
                text.push_back('\t');
            }
            p += 3 + vlen;
        }
        if (textOk) {
            if (entries.empty()) {
                text.push_back('\n');
            } else {
                text.back() = '\n';
            }
        }
        auto it = seqMap.find(key);
        uint32_t id;
        if (it == seqMap.end()) {
            if (seqs.size() >= 4096) {
                return rawTags();
            }
            id = (uint32_t)seqs.size();
            seqMap.emplace(key, id);
            seqs.push_back(std::move(entries));
        } else {
            id = it->second;
        }
        putUvarint(sidx, id);
    }

    auto encodeBlob = [&](const std::vector<uint8_t>& blob, CoderType type,
                          std::vector<uint8_t>& out, Json::Value& coderMeta) -> uint32_t {
        if (blob.empty()) {
            return 0;
        }
        std::vector<uint8_t> buf(blob.size() * 2 + (1u << 20));
        std::shared_ptr<coder_io> io =
            std::make_shared<coder_io>(buf.data(), (int32_t)buf.size(), &ioErrSink, "OPTION");
        std::shared_ptr<coder> c = makeEncoderOfType(type, io.get(), false, type);
        if (c == nullptr) {
            return 0;
        }
        c->encode_line(blob.data(), (uint32_t)blob.size());
        c->encode_flush();
        if (io->err != coder_io::IO_OK) {
            return 0;
        }
        out.assign(buf.data(), buf.data() + io->data_len);
        coderMeta = io->meta;
        return (uint32_t)io->data_len;
    };

    std::vector<uint8_t> sidxBytes, typedBytes, textBytes;
    Json::Value sidxCoder, typedCoder, textCoder;
    const uint32_t sidxDst = encodeBlob(sidx, CoderType::BWT_CM, sidxBytes, sidxCoder);
    uint32_t typedDst = encodeBlob(typed, CoderType::BWT_CM, typedBytes, typedCoder);
    if (typedDst > 0 && typed.size() > kBamFcMin && typed.size() < FC_MAX_LEN) {
        std::vector<uint8_t> fcBytes;
        Json::Value fcCoder;
        const uint32_t fcDst = encodeBlob(typed, CoderType::FC, fcBytes, fcCoder);
        if (fcDst > 0 && fcDst < typedDst) {
            typedBytes.swap(fcBytes);
            typedCoder = fcCoder;
            typedDst = fcDst;
        }
    }
    const uint32_t textDst =
        textOk ? encodeBlob(text, CoderType::BWT_CM, textBytes, textCoder) : 0;
    if (sidxDst == 0 || (typedDst == 0 && textDst == 0)) {
        return rawTags();
    }
    const bool useTyped = (textDst == 0) || (typedDst > 0 && typedDst + 8 < textDst);
    const std::vector<uint8_t>& bestBytes = useTyped ? typedBytes : textBytes;
    const uint32_t bestDst = useTyped ? typedDst : textDst;
    const uint32_t bestSrc =
        useTyped ? (uint32_t)typed.size() : (uint32_t)text.size();

    auto commit = [&](const std::vector<uint8_t>& bytes, const std::vector<uint8_t>& plain,
                      const char* name, const char* mode, uint32_t srcLen, uint32_t dstLen,
                      const Json::Value& coder) -> int32_t {
        if (dstLen > 0) {
            const size_t at = (size_t)outBlockPtr->getDataLen();
            if (at + bytes.size() > outBlockPtr->getBufferSize()) {
                if (0 != outBlockPtr->ensureCapacity(at + bytes.size())) {
                    return -1;
                }
            }
            memcpy(outBlockPtr->getBuffer() + at, bytes.data(), bytes.size());
            outBlockPtr->setDataLen((int64_t)(at + bytes.size()));
        }
        Json::Value m;
        m["name"] = name;
        m["mode"] = mode;
        m["srclen"] = (Json::Value::UInt)srcLen;
        m["dstlen"] = (Json::Value::UInt)dstLen;
        m["coder"] = coder;
        appendColumnChecksum(columnChecksums_, name, plain.data(), plain.size(),
                             (int64_t)dstLen);
        streamMeta.append(m);
        return 0;
    };

    /* Also build the raw candidate: either layout can win depending on how
       constant the tag set is, and the per-block choice keeps both safe. */
    std::vector<uint8_t> rawLens;
    rawLens.reserve(cols->nRecords * 2);
    for (size_t i = 0; i < cols->tagsLen.size(); ++i) {
        putUvarint(rawLens, cols->tagsLen[i]);
    }
    std::vector<uint8_t> rawLensBytes, rawBytesEnc;
    Json::Value rawLensCoder, rawCoderMeta;
    const uint32_t rawLensDst =
        encodeBlob(rawLens, CoderType::BWT_CM, rawLensBytes, rawLensCoder);
    const uint32_t rawDst = encodeBlob(cols->tags, CoderType::BWT_CM, rawBytesEnc,
                                       rawCoderMeta);
    const uint32_t stripDst = sidxDst + bestDst;
    if (rawDst > 0 && (stripDst == 0 || rawDst + rawLensDst <= stripDst)) {
        if (commit(rawLensBytes, rawLens, "TAGS_N", "varint", (uint32_t)rawLens.size(),
                   rawLensDst, rawLensCoder) < 0) {
            return -1;
        }
        if (commit(rawBytesEnc, cols->tags, "TAGS", "bytes",
                   (uint32_t)cols->tags.size(), rawDst, rawCoderMeta) < 0) {
            return -1;
        }
        recordBamFieldStats(pbgzEngine, SAM_FIELD_COUNT, (uint32_t)cols->tags.size(),
                            rawLensDst + rawDst);
        return 0;
    }

    if (commit(sidxBytes, sidx, "TAGS_SIDX", "tag-sidx", (uint32_t)sidx.size(), sidxDst,
               sidxCoder) < 0) {
        return -1;
    }
    Json::Value& head = streamMeta[streamMeta.size() - 1];
    /* Compact table: every entry is "TTt" (tag+type), sequences end with '\n'. */
    std::string seqTable;
    for (const auto& seq : seqs) {
        for (const auto& e : seq) {
            seqTable += e.first;
            seqTable += e.second;
        }
        seqTable.push_back('\n');
    }
    head["optseq"] = seqTable;
    head["tagtyped"] = (Json::Value::UInt)(useTyped ? 1 : 0);

    if (commit(bestBytes, useTyped ? typed : text, "TAGS_VALS",
               useTyped ? "tag-vals" : "tag-vals-text", bestSrc, bestDst,
               useTyped ? typedCoder : textCoder) < 0) {
        return -1;
    }
    recordBamFieldStats(pbgzEngine, SAM_FIELD_COUNT, (uint32_t)cols->tags.size(),
                        sidxDst + bestDst);
    return 0;
}

int32_t BamCodecActuator::encodeQnameColumn(const uint8_t* qnameStream, size_t qnameStreamSize,
                                            uint32_t nRecords, Json::Value& streamMeta)
{
    if (compressMode() == PBGZ_MODE_ARCHIVE) {
        /* Recover the per-record names from the newline-separated column. */
        std::vector<std::string> names;
        names.reserve(nRecords);
        size_t start = 0;
        for (size_t i = 0; i < qnameStreamSize; ++i) {
            if (qnameStream[i] == '\n') {
                names.emplace_back((const char*)qnameStream + start, i - start);
                start = i + 1;
            }
        }
        if (start < qnameStreamSize) {
            names.emplace_back((const char*)qnameStream + start, qnameStreamSize - start);
        }

        /* Feed the whole column through the SAM archive QNAME layouts, but keep
           the records as columns: build the same line shape the SAM parser sees
           (name + tab) and let sam_qname_column.cpp pick the per-segment layout
           (text / numeric / counter / model / dict / fixed alphabet) or the
           dedup repeat stream.  The decoder below walks the same sub-streams
           straight into per-record names. */
        if (names.size() == nRecords && nRecords != 0) {
            std::vector<uint8_t> samBuf;
            samBuf.reserve(qnameStreamSize + (size_t)nRecords * 2);
            std::vector<size_t> npos;
            std::vector<LineTabs> fieldTabs;
            npos.reserve(nRecords);
            fieldTabs.reserve(nRecords);
            for (uint32_t r = 0; r < nRecords; ++r) {
                const std::string& name = names[r];
                samBuf.insert(samBuf.end(), name.begin(), name.end());
                LineTabs tabs;
                tabs.push_back((int64_t)name.size());
                fieldTabs.push_back(tabs);
                samBuf.push_back('\t');
                samBuf.push_back('\n');
                npos.push_back(samBuf.size() - 1);
            }

            IdSplitAnalysis analysis;
            bool analyzed = false;
            for (uint32_t r = 0; r < nRecords; ++r) {
                const size_t lineStart = (r == 0) ? 0 : npos[r - 1] + 1;
                const uint32_t qnameLen = (uint32_t)fieldTabs[r][0] + 1;
                if (!analyzed) {
                    analyzeQnameFirstLine(samBuf.data() + lineStart, qnameLen, analysis);
                    analyzed = true;
                } else {
                    analyzeQnameLine(samBuf.data() + lineStart, qnameLen, analysis);
                }
            }
            const bool splittable = analyzed && !analysis.symbols.empty() &&
                                    !analysis.unavailable &&
                                    analysis.posLength != UINT32_MAX;
            if (splittable) {
                QnameColumnInput in;
                in.buffer = samBuf.data();
                in.npos = &npos;
                in.headEndLine = 0;
                in.fieldTabs = &fieldTabs;

                const PreprocessInfo* preInfo =
                    (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
                const int32_t verdict = (preInfo != nullptr)
                                            ? preInfo->qnameUseAffix.load(std::memory_order_relaxed)
                                            : -1;

                Json::Value qmeta;
                uint32_t fieldSrcLen = 0;
                const int64_t before = outBlockPtr->getDataLen();
                int32_t encLen = -1;
                if (verdict == 2) {
                    encLen = encodeQnameDedup(in, analysis, outBlockPtr, &ioErrSink, 0, qmeta,
                                              fieldSrcLen);
                } else if (verdict == 0) {
                    encLen = encodeQnameByQname(in, outBlockPtr, &ioErrSink, 0, qmeta,
                                                fieldSrcLen);
                } else {
                    encLen = encodeQnameSplit(in, analysis, outBlockPtr, &ioErrSink, 0, qmeta,
                                              fieldSrcLen);
                }
                if (encLen >= 0) {
                    const uint32_t dst =
                        (uint32_t)(outBlockPtr->getDataLen() - before);
                    Json::Value m;
                    m["name"] = "QNAME";
                    m["mode"] = "samqname";
                    m["srclen"] = (Json::Value::UInt)qnameStreamSize;
                    m["dstlen"] = (Json::Value::UInt)dst;
                    m["qmeta"] = qmeta;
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
        return encodeQnameArchive(qnameStream, qnameStreamSize, streamMeta);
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
    if (compressMode() == PBGZ_MODE_ARCHIVE) {
        CoderType picked = pickedCoder(fieldIdx, CoderType::BWT_CM, PBGZ_MODE_ARCHIVE);
        if (picked == CoderType::FC && (size <= kBamFcMin || size >= FC_MAX_LEN)) {
            picked = CoderType::BWT_CM;
        }
        coder = makeEncoderOfType(picked, io.get(), false, CoderType::BWT_CM);
    } else {
        coder = makeFieldEncoder(fieldIdx, CoderType::BWT_CM, io.get(), false);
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
                                            const char* mode)
{
    std::shared_ptr<coder_io> io = makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), name);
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
    recordBamFieldStats(pbgzEngine, fieldIdx, (uint32_t)size, (uint32_t)io->data_len);
    return (int32_t)io->data_len;
}

int32_t BamCodecActuator::encodeQnameArchive(const uint8_t* qnameStream, size_t qnameStreamSize,
                                             Json::Value& streamMeta, const char* name,
                                             CoderType type, const char* mode)
{
    std::shared_ptr<coder_io> io = makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), name);
    std::shared_ptr<coder> coder = makeEncoderOfType(type, io.get(), false,
                                                     CoderType::BWT_CM);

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
    /* POS: zigzag-varint delta against the previous record, reset on a chromosome switch. */
    std::vector<uint8_t> buf;
    buf.reserve(cols->pos.size() * 2);
    int64_t prev = 0;
    int32_t prevRef = -1;
    for (size_t i = 0; i < cols->pos.size(); ++i) {
        if (cols->refId[i] != prevRef) {
            prev = 0;
            prevRef = cols->refId[i];
        }
        const int64_t d = (int64_t)cols->pos[i] - prev;
        putSvarint(buf, d);
        prev = cols->pos[i];
    }
    return encodeColumn(SAM_POS, CoderType::BWT_CM, buf.data(), buf.size(), streamMeta, "POS", "varint-delta");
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

    std::unordered_map<std::string, PnGroup> groups;
    groups.reserve(cols->nRecords);
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        if (!validPair(r)) {
            continue;
        }
        std::string key((const char*)nameOf(r), cols->qnameLen[r]);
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
            std::string key((const char*)nameOf(r), cols->qnameLen[r]);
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
    auto mateOf = [&](uint32_t r) -> uint32_t {
        auto it = mateMap.find({cols->nextPos[r], cols->pos[r]});
        return (it != mateMap.end()) ? it->second : cols->nRecords;
    };
    auto computeFor = [&](uint32_t r, bool minusOne) -> int32_t {
        const uint32_t m = mateOf(r);
        const uint32_t ms = (m < cols->nRecords) ? span[m] : 0;
        return bamTlenCompute(cols->flag[r], cols->refId[r], cols->pos[r],
                              cols->nextRefId[r], cols->nextPos[r],
                              span[r], ms, minusOne);
    };
    uint64_t convM1 = 0, convP = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const int32_t v = cols->tlen[r];
        if (computeFor(r, true) == v) convM1++;
        if (computeFor(r, false) == v) convP++;
    }
    const bool minusOne = (convM1 >= convP);

    std::vector<uint32_t> excLines;
    std::vector<int32_t> excVals;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const int32_t v = cols->tlen[r];
        if (computeFor(r, minusOne) != v) {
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
        makeFieldEncoder(SAM_CIGAR, CoderType::BWT_CM, io.get(), true);

    std::vector<uint8_t> allText;
    size_t cOff = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t nOps = cols->cigarLen[r];
        std::string line;
        for (uint32_t k = 0; k < nOps; ++k) {
            const uint32_t v = cols->cigar[cOff + k];
            line += std::to_string(cigLen(v));
            line.push_back(opChar(cigOp(v)));
        }
        cOff += nOps;
        if (line.empty()) {
            line = "*";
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
    if (compressMode() == PBGZ_MODE_ARCHIVE) {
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

bool BamCodecActuator::seqReferenceUsable()
{
    if (pRefeGene == nullptr) {
        return false;
    }
    if (!refeUsableChecked) {
        refeUsableChecked = true;
        refeUsableForSeq = referenceLinesUpWithHeader(pRefeGene);
        if (!refeUsableForSeq) {
            warnReferenceNotUsableForSeq();
        }
    }
    return refeUsableForSeq;
}

int32_t BamCodecActuator::encodeLseqColumn(Json::Value& streamMeta)
{
    if (compressMode() != PBGZ_MODE_ARCHIVE) {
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
        if (derived != cols->lSeq[r]) {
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

int32_t BamCodecActuator::encodeSeqColumnRef(Json::Value& streamMeta)
{
    /* seqRefEligible addresses the reference by @SQ index, so only use it when the FASTA matches the header; else fall to the raw path. */
    const bool noRef = !seqReferenceUsable();
    const int64_t refMaxBase = noRef ? 0 : ((int64_t)pRefeGene->getSquashLength() << 2);

    /* pass 1: does any record qualify for the reference path? */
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
    if (!anyRef) {
        if (compressMode() == PBGZ_MODE_ARCHIVE) {
            /* With no usable reference, a block-local consensus over the reads
               restores most of the SAM path's advantage on sorted alignments. */
            if (noRef) {
                std::vector<uint8_t> squash;
                int64_t consStart = 0;
                int64_t consBases = 0;
                if (buildBamConsensus(squash, consStart, consBases)) {
                    LOG_INFO("BAM SEQ block %lld coded against its own consensus: window %lld + %lld",
                             (long long)inBlockPtr->getBlockId(), (long long)consStart,
                             (long long)consBases);
                    return encodeSeqConsensus(squash, consStart, consBases, streamMeta);
                }
            }
            /* No usable reference: write the bases with the coder the trial pass
               chose for this file (coder_fc is only the fallback). */
            CoderType picked = pickedCoder(SAM_SEQ, CoderType::FC, PBGZ_MODE_ARCHIVE);
            if (picked == CoderType::FC &&
                (cols->seq.size() <= kBamFcMin || cols->seq.size() >= FC_MAX_LEN)) {
                picked = CoderType::BWT_CM;
            }
            return encodeTypedColumn(SAM_SEQ, picked, cols->seq.data(), cols->seq.size(),
                                     streamMeta, "SEQ", "bytes");
        }
        return encodeRawBwtColumn(SAM_SEQ, cols->seq.data(), cols->seq.size(),
                                  streamMeta, "SEQ");
    }
    if (pbgzEngine != nullptr) {
        pbgzEngine->markReferenceUsed();
    }

    const bool xorPayload = (compressMode() == PBGZ_MODE_ARCHIVE);
    std::vector<uint8_t> diff;      /* reference-coded records */
    std::vector<uint8_t> diffRaw;   /* records that cannot use the reference */
    diff.reserve(cols->seq.size());
    std::vector<uint8_t> refRecord(cols->nRecords, 0);
    std::vector<uint8_t> refBuf;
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
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = cols->seq[sOff + rd + k];
                        if (xorPayload) {
                            diff.push_back(bamIsActg(ch)
                                               ? (bamActgCode(ch) ^ (uint8_t)(refBuf[k] & 3))
                                               : ch);
                        } else {
                            diff.push_back(ch == (uint8_t)kBamRefActg4[refBuf[k] & 3] ? 0 : ch);
                        }
                    }
                    rl += n;
                } else {
                    for (uint32_t k = 0; k < n; ++k)
                        diffRaw.push_back(cols->seq[sOff + rd + k]);
                }
                rd += n;
                break;
            }
            case 1: case 4: { /* I S */
                if (rd + n > len) n = len - rd;
                if (canRef) {
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = cols->seq[sOff + rd + k];
                        diff.push_back(xorPayload
                                           ? (bamIsActg(ch) ? bamActgCode(ch) : ch)
                                           : ch);
                    }
                } else {
                    for (uint32_t k = 0; k < n; ++k)
                        diffRaw.push_back(cols->seq[sOff + rd + k]);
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
                diff.push_back(xorPayload
                                   ? (bamIsActg(ch) ? bamActgCode(ch) : ch)
                                   : ch);
            } else {
                diffRaw.push_back(cols->seq[sOff + rd]);
            }
            ++rd;
        }
        sOff += len;
        cOff += nOps;
    }
    if (compressMode() == PBGZ_MODE_ARCHIVE && !diff.empty() && !diffRaw.empty()) {
        return encodeSeqSplitDiffColumn(diff, diffRaw, streamMeta);
    }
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
    return encodeSeqDiffColumn(diff, streamMeta, xorPayload && diffRaw.empty());
}

int32_t BamCodecActuator::encodeSeqDiffColumn(const std::vector<uint8_t>& diff,
                                              Json::Value& streamMeta, bool xorMode)
{
    /* Archive SEQ uses the SAM layout's run/value split: the diff is mostly zeros
       (reference matches), so the zero runs and the surviving bytes travel in two
       entropy-coded streams.  A non-sparse diff keeps the single whole-column form. */
    if (compressMode() == PBGZ_MODE_ARCHIVE && !diff.empty()) {
        const SeqRleSplit rle = splitSeqMatchStream(diff.data(), (uint32_t)diff.size());
        if (rle.useRle) {
            const int32_t runDst = encodeColumn(SAM_SEQ, CoderType::BWT_CM, rle.run.get(),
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
            rm["orgrawlen"] = (Json::Value::UInt)diff.size();
            rm["rlelen"] = (Json::Value::UInt)rle.runLength;
            if (rle.valLength > 0) {
                if (encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, rle.val.get(), rle.valLength,
                                      streamMeta, "SEQR_VAL", "rle-vals") < 0) {
                    return -1;
                }
                streamMeta[streamMeta.size() - 1]["rleval"] = (Json::Value::UInt)1;
            }
            return (int32_t)outBlockPtr->getDataLen();
        }
    }
    int32_t rc;
    if (compressMode() == PBGZ_MODE_ARCHIVE &&
        diff.size() > kBamFcMin && diff.size() < FC_MAX_LEN) {
        rc = encodeTypedColumn(SAM_SEQ, CoderType::FC, diff.data(), diff.size(),
                               streamMeta, "SEQR", "ref");
    } else {
        rc = encodeColumn(SAM_SEQ, CoderType::BWT_CM, diff.data(), diff.size(),
                          streamMeta, "SEQR", "ref");
    }
    if (rc >= 0 && xorMode) {
        streamMeta[streamMeta.size() - 1]["xor"] = (Json::Value::UInt)1;
    }
    return rc;
}

int32_t BamCodecActuator::encodeSeqSplitDiffColumn(const std::vector<uint8_t>& match,
                                                   const std::vector<uint8_t>& raw,
                                                   Json::Value& streamMeta)
{
    /* The reference-coded half is sparse; the records that cannot use the
       reference travel separately so the run/value split sees the sparse half. */
    const Json::Value::ArrayIndex first = streamMeta.size();
    const SeqRleSplit rle = splitSeqMatchStream(match.data(), (uint32_t)match.size());
    if (rle.useRle) {
        if (encodeColumn(SAM_SEQ, CoderType::BWT_CM, rle.run.get(), rle.runLength, streamMeta,
                         "SEQR_RUN", "rle-runs") < 0) {
            return -1;
        }
        Json::Value& rm = streamMeta[first];
        rm["rle"] = (Json::Value::UInt)1;
        rm["xor"] = (Json::Value::UInt)1;
        rm["orgrawlen"] = (Json::Value::UInt)match.size();
        rm["rlelen"] = (Json::Value::UInt)rle.runLength;
        rm["rawsplit"] = (Json::Value::UInt)1;
        rm["rawsrclen"] = (Json::Value::UInt)raw.size();
        if (rle.valLength > 0) {
            if (encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, rle.val.get(), rle.valLength,
                                  streamMeta, "SEQR_VAL", "rle-vals") < 0) {
                return -1;
            }
            streamMeta[streamMeta.size() - 1]["rleval"] = (Json::Value::UInt)1;
        }
    } else {
        int32_t rc;
        if (match.size() > kBamFcMin && match.size() < FC_MAX_LEN) {
            rc = encodeTypedColumn(SAM_SEQ, CoderType::FC, match.data(), match.size(),
                                   streamMeta, "SEQR_M", "ref-match");
        } else {
            rc = encodeColumn(SAM_SEQ, CoderType::BWT_CM, match.data(), match.size(),
                              streamMeta, "SEQR_M", "ref-match");
        }
        if (rc < 0) {
            return -1;
        }
        streamMeta[first]["rawsplit"] = (Json::Value::UInt)1;
        streamMeta[first]["rawsrclen"] = (Json::Value::UInt)raw.size();
        streamMeta[first]["xor"] = (Json::Value::UInt)1;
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

bool BamCodecActuator::buildBamConsensus(std::vector<uint8_t>& squash, int64_t& windowStart,
                                         int64_t& windowBases)
{
    const int64_t maxWindowBases = (engineCompressLevel() >= 8) ? (32LL << 20) : (2LL << 20);
    auto atcg = [](uint8_t ch) -> int {
        switch (ch) {
            case 'A': return 0;
            case 'C': return 1;
            case 'T': return 2;
            case 'G': return 3;
            default: return -1;
        }
    };

    /* Pass 1: the window every mapped record covers. */
    int64_t winStart = INT64_MAX;
    int64_t winEnd = 0;
    int64_t alignedBases = 0;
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
        const int64_t refStart = chrStart + cols->pos[r];
        alignedBases += refConsumed;
        if (refStart < winStart) {
            winStart = refStart;
        }
        if (refStart + (int64_t)refConsumed > winEnd) {
            winEnd = refStart + (int64_t)refConsumed;
        }
    }
    if (winStart == INT64_MAX) {
        return false;
    }
    const int64_t wb = winEnd - winStart;
    if (wb <= 0 || wb > maxWindowBases) {
        return false;
    }

    uint32_t voteStride = 1;
    if (engineCompressLevel() >= 8 && wb > (2LL << 20)) {
        const int64_t voteBudget = 8 * wb;
        if (alignedBases > voteBudget) {
            voteStride =
                (uint32_t)std::max<int64_t>(1, alignedBases / voteBudget);
        }
    }

    /* Pass 2: one saturating counter per base. */
    std::vector<uint8_t> count[4];
    for (int k = 0; k < 4; ++k) {
        count[k].assign((size_t)wb, 0);
    }
    uint32_t mappedIdx = 0;
    size_t sOff = 0;
    cOff = 0;
    for (uint32_t r = 0; r < cols->nRecords; ++r) {
        const uint32_t nOps = cols->cigarLen[r];
        const uint32_t* ops = cols->cigar.data() + cOff;
        cOff += nOps;
        const uint32_t len = cols->lSeq[r];
        const uint8_t* seq = cols->seq.data() + sOff;
        if (len == 0 || nOps == 0 || cols->refId[r] < 0 || (cols->flag[r] & 0x4u) ||
            cols->pos[r] < 0) {
            sOff += len;
            continue;
        }
        if ((mappedIdx++ % voteStride) != 0) {
            sOff += len;
            continue;
        }
        const int64_t chrStart =
            SamInfo::getInstance().getPositionByIndex((uint32_t)cols->refId[r]);
        if (chrStart < 0 || bamCigRefSpan(ops, nOps) == 0) {
            sOff += len;
            continue;
        }
        int64_t refPos = chrStart + cols->pos[r] - winStart;
        uint32_t readPos = 0;
        for (uint32_t oi = 0; oi < nOps && readPos < len; ++oi) {
            const uint32_t op = cigOp(ops[oi]);
            uint32_t n = cigLen(ops[oi]);
            if (op == 0 || op == 7 || op == 8) {
                for (uint32_t i = 0; i < n && readPos < len; ++i, ++readPos, ++refPos) {
                    const int k = atcg(seq[readPos]);
                    if (k >= 0 && refPos >= 0 && refPos < wb) {
                        uint8_t& c = count[k][(size_t)refPos];
                        if (c < 255) {
                            ++c;
                        }
                    }
                }
            } else if (op == 1 || op == 4) {
                readPos += n;
            } else if (op == 2 || op == 3) {
                refPos += n;
            }
        }
        sOff += len;
    }

    const uint64_t squashLen = (uint64_t)(wb >> 2) + !!(wb & 0x3) + 1;
    squash.assign((size_t)squashLen, 0);
    int64_t covered = 0;
    for (int64_t i = 0; i < wb; ++i) {
        int best = 4;
        uint8_t bestCount = 0;
        for (int k = 0; k < 4; ++k) {
            if (count[k][(size_t)i] > bestCount) {
                bestCount = count[k][(size_t)i];
                best = k;
            }
        }
        if (best >= 4) {
            continue;
        }
        ++covered;
        squash[(size_t)(i >> 2)] |= (uint8_t)(best << (6 - 2 * (i & 0x3)));
    }
    if ((covered << 3) < wb) {
        return false;
    }
    windowStart = winStart;
    windowBases = wb;
    return true;
}

int32_t BamCodecActuator::encodeSeqConsensus(const std::vector<uint8_t>& squash,
                                             int64_t windowStart, int64_t windowBases,
                                             Json::Value& streamMeta)
{
    /* The consensus travels first, so the decoder has it before the diff streams. */
    if (encodeTypedColumn(SAM_SEQ, CoderType::BWT_CM, squash.data(), squash.size(), streamMeta,
                          "SEQ_SELFREF", "selfref") < 0) {
        return -1;
    }
    Json::Value& selfMeta = streamMeta[streamMeta.size() - 1];
    selfMeta["wstart"] = (Json::Value::Int64)windowStart;
    selfMeta["wbases"] = (Json::Value::Int64)windowBases;

    std::vector<uint8_t> matchDiff;
    std::vector<uint8_t> rawDiff;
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
        bool use = len > 0 && nOps > 0 && cols->refId[r] >= 0 &&
                   (cols->flag[r] & 0x4u) == 0 && cols->pos[r] >= 0;
        if (use) {
            const uint32_t refConsumed = bamCigRefSpan(ops, nOps);
            use = refConsumed != 0 &&
                  seqRecordUsesSquashWindow((uint16_t)cols->refId[r], cols->flag[r],
                                            cols->pos[r] + 1, refConsumed, windowStart,
                                            windowBases, relPos);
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
                    seqSquashStretch(squash.data(), refBuf.data(), n, (uint64_t)rp);
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = seq[rd + k];
                        matchDiff.push_back(bamIsActg(ch)
                                                ? (bamActgCode(ch) ^ (uint8_t)(refBuf[k] & 3))
                                                : ch);
                    }
                    rp += n;
                } else {
                    for (uint32_t k = 0; k < n; ++k) {
                        rawDiff.push_back(seq[rd + k]);
                    }
                }
                rd += n;
            } else if (op == 1 || op == 4) {
                if (rd + n > len) n = len - rd;
                if (use) {
                    for (uint32_t k = 0; k < n; ++k) {
                        const uint8_t ch = seq[rd + k];
                        matchDiff.push_back(bamIsActg(ch) ? bamActgCode(ch) : ch);
                    }
                } else {
                    for (uint32_t k = 0; k < n; ++k) {
                        rawDiff.push_back(seq[rd + k]);
                    }
                }
                rd += n;
            } else if (op == 2 || op == 3) {
                if (use) {
                    rp += n;
                }
            }
        }
        while (rd < len) {
            if (use) {
                const uint8_t ch = seq[rd];
                matchDiff.push_back(bamIsActg(ch) ? bamActgCode(ch) : ch);
            } else {
                rawDiff.push_back(seq[rd]);
            }
            ++rd;
        }
        sOff += len;
        cOff += nOps;
    }

    if (!matchDiff.empty() && !rawDiff.empty()) {
        return encodeSeqSplitDiffColumn(matchDiff, rawDiff, streamMeta);
    }
    if (!matchDiff.empty()) {
        return encodeSeqDiffColumn(matchDiff, streamMeta, true);
    }
    return encodeColumn(SAM_SEQ, CoderType::BWT_CM, rawDiff.data(), rawDiff.size(), streamMeta,
                        "SEQR", "ref");
}

int32_t BamCodecActuator::encodeQualColumn(Json::Value& streamMeta)
{
    if (compressMode() == PBGZ_MODE_ARCHIVE) {
        /* SAM archive's QUAL path: frequency table + a record-level QUAL coder.
           coder_qual uses each record's SEQ as context; this is the same encoder
           that SamActuator uses for its archive QUAL column. */
        std::vector<uint32_t> counts(256, 0);
        for (uint8_t ch : cols->qual) {
            counts[ch]++;
        }
        std::vector<std::pair<uint16_t, uint16_t>> freq;
        for (uint32_t b = 0; b < 256; ++b) {
            if (counts[b] != 0) {
                freq.emplace_back((uint16_t)(b - '!'), (uint16_t)1);
            }
        }
        std::sort(freq.begin(), freq.end(), [&](const auto& a, const auto& b) {
            return counts[(uint8_t)('!' + a.first)] > counts[(uint8_t)('!' + b.first)];
        });

        CoderType picked = pickedCoder(SAM_QUAL, CoderType::QUAL, PBGZ_MODE_ARCHIVE);
        const PreprocessInfo* preInfo =
            (pbgzEngine != nullptr) ? pbgzEngine->getPreprocessInfo() : nullptr;
        const FieldCodecSelection* sel =
            (preInfo != nullptr) ? preInfo->getField(SAM_QUAL) : nullptr;

        std::shared_ptr<coder_io> io =
            makeCoderIo(outBlockPtr->getCurrent(), outBlockPtr->getRemain(), "QUAL");
        QualCoderArgs args;
        args.freqTable = &freq;
        if (picked == CoderType::FCV2 && sel != nullptr) {
            args.fcv2Params = &sel->fcv2Params;
        }
        std::shared_ptr<qual_record_encoder> enc =
            CoderFactory::makeQualEncoder(picked, io.get(), args,
                                          engineCompressLevel());
        if (enc == nullptr) {
            LOG_ERROR("BAM QUAL: failed to create archive QUAL coder");
            return -1;
        }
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
        PBGZ_PROF_SCOPE(pbgzprof::CODER_PARSE);
        const uint8_t* stream = inBlockPtr->getBuffer() + cols->recordStreamOffset;
        const size_t streamLen = (size_t)inBlockPtr->getDataLen() - cols->recordStreamOffset;
        if (0 != bamcol::parseRecordStream(stream, streamLen, *cols)) {
            LOG_ERROR("BamActuator: block %ld failed to parse its raw record stream",
                      (long)inBlockPtr->getBlockId());
            return -1;
        }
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

    /* QNAME: '\n'-separated, self-delimiting, so no length column is needed. */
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

    /* FLAG: uint16 stream. */
    std::vector<uint8_t> flagStream;
    flagStream.reserve(cols->flag.size() * 2);
    for (size_t i = 0; i < cols->flag.size(); ++i) {
        appendLe(flagStream, cols->flag[i], 2);
    }
    if (encodeColumn(SAM_FLAG, CoderType::BWT_CM, flagStream.data(), flagStream.size(), streamMeta,
                     "FLAG", "u16") < 0) {
        return -1;
    }

    /* RNAME / RNEXT: reference ids, delta-varint (records are sorted). */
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
    if (encodeColumn(SAM_RNEXT, CoderType::BWT_CM, nextRefStream.data(), nextRefStream.size(), streamMeta,
                     "RNEXT", "varint-delta") < 0) {
        return -1;
    }

    if (encodePosColumn(streamMeta) < 0) {
        return -1;
    }

    /* MAPQ: uint8 stream. */
    if (encodeColumn(SAM_MAPQ, CoderType::BWT_CM, cols->mapq.data(), cols->mapq.size(), streamMeta,
                     "MAPQ", "u8") < 0) {
        return -1;
    }

    if (encodeCigarColumn(streamMeta) < 0) {
        return -1;
    }
    /* Read lengths must follow CIGAR: the archive stores only the exceptions. */
    if (encodeLseqColumn(streamMeta) < 0) {
        return -1;
    }
    if (encodePnextColumn(streamMeta) < 0) {
        return -1;
    }
    if (encodeTlenColumn(streamMeta) < 0) {
        return -1;
    }

    /* SEQ: per-base diff against the reference when available, else the whole text column. */
    if (encodeSeqColumnRef(streamMeta) < 0) {
        return -1;
    }

    if (encodeQualColumn(streamMeta) < 0) {
        return -1;
    }

    /* Aux tags: archive uses the SAM opt_strip_t layout. */
    if (encodeTagsColumn(streamMeta) < 0) {
        return -1;
    }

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
}


namespace {
/* read one LEB128 varint */
inline bool readVarint(const uint8_t*& p, const uint8_t* end, uint64_t& out)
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
    ok = readVarint(p, end, zz);
    return (int64_t)((zz >> 1) ^ -(int64_t)(zz & 1));
}

/* one BAM cigar op (len<<4 | code) -> "100M" */
inline void cigarOpText(uint32_t op, std::string& out)
{
    static const char* kOps = "MIDNSHP=XB";
    const uint32_t len = op >> 4;
    const unsigned code = op & 0xf;
    out += std::to_string(len);
    out += (code < 11) ? kOps[code] : 'M';
}

/* Render raw BAM aux bytes into SAM tag text appended to 'line'. */
void renderBamTags(const uint8_t* p, const uint8_t* end, std::string& line)
{
    while (p + 3 <= end) {
        char tag[3] = {(char)p[0], (char)p[1], 0};
        const char type = (char)p[2];
        p += 3;
        line += "\t";
        line += tag;
        line += ":";
        line += 'i';            /* SAM integer subtypes are always printed as 'i' */
        line += ":";
        switch (type) {
        case 'A':
            line[line.size() - 2] = 'A';
            line += (char)*p;
            p += 1;
            break;
        case 'c':
            line += std::to_string((int)(int8_t)*p);
            p += 1;
            break;
        case 'C':
            line += std::to_string((int)*p);
            p += 1;
            break;
        case 's': { int16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
        case 'S': { uint16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
        case 'i': { int32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
        case 'I': { uint32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
        case 'f': { float v; memcpy(&v, p, 4); char bf[64]; line[line.size() - 2] = 'f'; snprintf(bf, sizeof(bf), "%g", (double)v); line += bf; p += 4; } break;
        case 'Z':
        case 'H': {
            const size_t n = strnlen((const char*)p, end - p);
            line[line.size() - 2] = type;
            line.append((const char*)p, n);
            p += n + 1;
            break;
        }
        case 'B': {
            const char sub = (char)*p++;
            int32_t count = 0;
            if (p + 4 <= end) {
                memcpy(&count, p, 4);
            }
            p += 4;
            line[line.size() - 2] = 'B';
            line += sub;
            for (int32_t i = 0; i < count && p + 1 <= end; ++i) {
                line += ',';
                switch (sub) {
                case 'c': line += std::to_string((int)(int8_t)*p); p += 1; break;
                case 'C': line += std::to_string((int)*p); p += 1; break;
                case 's': { int16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
                case 'S': { uint16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
                case 'i': { int32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
                case 'I': { uint32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
                case 'f': { float v; memcpy(&v, p, 4); char bf[64]; snprintf(bf, sizeof(bf), "%g", (double)v); line += bf; p += 4; } break;
                default: return;
                }
            }
            break;
        }
        default:
            return;
        }
    }
}
}  // namespace

/* Build one SAM-text sample from a structured BAM block.  This is used only by
   CodecSelector's trial pass; the real block keeps its column representation. */
int32_t buildBamSamSample(const BamColumns& cols, RoughIOBlock& sample)
{
    uint8_t* out = sample.getBuffer();
    const size_t cap = sample.getBufferSize();
    size_t outLen = 0;
    uint32_t maxLine = 0;
    size_t qOff = 0, sOff = 0, qQualOff = 0, cOff = 0, tagOff = 0;
    const auto& allChr = SamInfo::getInstance().getAllChromosomeInfo();
    std::string line;
    for (uint32_t r = 0; r < cols.nRecords; ++r) {
        const uint32_t lSeq = (uint32_t)cols.lSeq[r];
        const uint32_t nQ = cols.qnameLen[r];
        const uint32_t nOps = cols.cigarLen[r];
        const uint32_t nTags = cols.tagsLen[r];
        line.clear();
        line.reserve(64 + 2 * lSeq + nTags);
        line.append((const char*)cols.qname.data() + qOff, nQ);
        qOff += nQ;
        line += '\t';
        line += std::to_string(cols.flag[r]);
        line += '\t';
        if (cols.refId[r] >= 0 && (size_t)cols.refId[r] < allChr.size()) {
            line += allChr[cols.refId[r]].name;
        } else {
            line += '*';
        }
        line += '\t';
        line += (cols.pos[r] < 0) ? "0" : std::to_string(cols.pos[r] + 1);
        line += '\t';
        line += std::to_string(cols.mapq[r]);
        line += '\t';
        if (nOps == 0) {
            line += '*';
        } else {
            for (uint32_t i = 0; i < nOps; ++i) {
                cigarOpText(cols.cigar[cOff + i], line);
            }
        }
        cOff += nOps;
        line += '\t';
        if (cols.nextRefId[r] < 0) {
            line += '*';
        } else if (cols.nextRefId[r] == cols.refId[r]) {
            line += '=';
        } else if ((size_t)cols.nextRefId[r] < allChr.size()) {
            line += allChr[cols.nextRefId[r]].name;
        } else {
            line += '*';
        }
        line += '\t';
        line += (cols.nextPos[r] < 0) ? "0" : std::to_string(cols.nextPos[r] + 1);
        line += '\t';
        line += std::to_string(cols.tlen[r]);
        line += '\t';
        if (lSeq > 0) {
            line.append((const char*)cols.seq.data() + sOff, lSeq);
        } else {
            line += '*';
        }
        sOff += lSeq;
        line += '\t';
        if (lSeq > 0) {
            line.append((const char*)cols.qual.data() + qQualOff, lSeq);
        } else {
            line += '*';
        }
        qQualOff += lSeq;
        if (nTags > 0) {
            renderBamTags(cols.tags.data() + tagOff, cols.tags.data() + tagOff + nTags, line);
        }
        tagOff += nTags;
        if (outLen + line.size() + 1 > cap) {
            break;
        }
        memcpy(out + outLen, line.data(), line.size());
        sample.getNpos().push_back(outLen + line.size());
        outLen += line.size();
        out[outLen++] = '\n';
        if (line.size() > maxLine) {
            maxLine = (uint32_t)line.size();
        }
    }
    sample.setDataLen((int64_t)outLen);
    sample.setBlockType(SAM);
    if (maxLine > 0) {
        sample.setMaxLineLen(maxLine);
    }
    return (int32_t)outLen;
}

int32_t BamCodecActuator::decompress()
{
    if (inBlockPtr == nullptr || outBlockPtr == nullptr) {
        LOG_ERROR("Invalid parameter for BAM decompression");
        return -1;
    }

    coder_json metaCoder;
    metaCoder.decoder(inBlockPtr->getMetaBuffer(), (int32_t)inBlockPtr->getMetaLen(), meta);
    if (!meta.isMember("bam")) {
        LOG_ERROR("BamCodecActuator::decompress: not a structured BAM block");
        return -1;
    }
    const Json::Value& bamMeta = meta["bam"];
    const Json::Value& streams = bamMeta["streams"];
    const uint32_t nRec = bamMeta["records"].asUInt();
    if (nRec == 0) {
        return 0;
    }

    /* Chromosome names in the order BAM stores the references. */
    std::vector<std::string> chrNames;
    {
        const std::vector<ChromosomeInfo>& all =
            SamInfo::getInstance().getAllChromosomeInfo();
        chrNames.reserve(all.size());
        for (size_t i = 0; i < all.size(); ++i) {
            chrNames.push_back(all[i].name);
        }
    }

    /* `-b` output: build BAM records here on the decompression worker instead of re-parsing SAM text on the writer thread. */
    const bool bamOut = (pbgzEngine != nullptr) && pbgzEngine->getParameter().isDecToBam;
    std::map<std::string, int32_t> refIndex;
    if (bamOut) {
        for (size_t i = 0; i < chrNames.size(); ++i) {
            refIndex[chrNames[i]] = (int32_t)i;
        }
    }

    const uint8_t* dataBase = inBlockPtr->getBuffer();

    /* Rebuilt column payload hashes, in stream order, for the block aggregate. */
    std::string columnChecksums;

    const bool qnameSplit = bamMeta.isMember("qname_split");
    const uint32_t qnameNseg = qnameSplit ? bamMeta["qname_split"]["nseg"].asUInt() : 0;
    const std::string qnameSep = qnameSplit ? bamMeta["qname_split"]["sep"].asString()
                                            : std::string();
    std::vector<std::vector<std::string>> qnameSegs(qnameNseg);

    /* per-record containers */
    std::vector<std::string> qname(nRec);
    std::vector<uint16_t> flag(nRec);
    std::vector<int32_t> refId(nRec);
    std::vector<uint32_t> pos(nRec);
    std::vector<uint8_t> mapq(nRec);
    std::vector<int32_t> nextRefId(nRec);
    std::vector<int32_t> nextPos(nRec);
    std::vector<int32_t> tlen(nRec);
    std::vector<uint32_t> lSeq(nRec);
    std::vector<std::vector<uint32_t>> cigar(nRec);
    std::vector<uint32_t> tagsLen(nRec);

    /* Archive opt_strip_t state. */
    bool tagStrip = false;
    bool tagTyped = false;
    std::vector<std::vector<std::pair<std::string, std::string>>> tagSeqs;
    std::vector<uint8_t> tagSidxRaw;
    std::vector<uint8_t> tagValsRaw;

    /* TLEN rebuild state (TLEN_R column) */
    bool tlenHasConv = false;
    bool tlenConvMinusOne = false;
    std::vector<uint32_t> tlenExcLine;
    std::vector<int32_t> tlenExcVal;

    std::vector<uint8_t> seqAll;   /* concatenated base text */
    std::vector<uint32_t> seqOff(nRec + 1, 0);
    std::vector<uint8_t> qualAll;  /* concatenated quality text */
    std::vector<uint8_t> qualMissing(nRec, 0);
    bool qualMissingKnown = false;
    std::vector<uint8_t> tagAll;   /* concatenated raw aux bytes */

    /* A block-local consensus, when the file's reference is unusable. */
    bool seqSelfRefActive = false;
    std::vector<uint8_t> seqSelfRefSquash;
    int64_t seqSelfRefWStart = 0;
    int64_t seqSelfRefWBases = 0;

    /* Rebuild SEQ for one block's reference-diff payload (0 = matches the
       reference, otherwise the record's own base).  Shared by the plain and
       RLE-split stream layouts. */
    auto rebuildSeqFromDiff = [&](const std::vector<uint8_t>& matchDiff,
                                  const std::vector<uint8_t>& rawDiff,
                                  bool haveSplit, bool xorMode) -> bool {
            if (pRefeGene == nullptr && !seqSelfRefActive) {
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
            for (uint32_t r = 0; r < nRec; ++r) {
                const uint32_t len = (uint32_t)lSeq[r];
                seqOff[r + 1] = seqOff[r] + len;
                if (len == 0)
                    continue;
                const uint32_t nOps = (uint32_t)cigar[r].size();
                int64_t chrStart = -1, refBase = -1;
                uint32_t refConsumed = 0;
                bool canRef = false;
                if (seqSelfRefActive) {
                    const int32_t p0 = (int32_t)pos[r];
                    const uint32_t rc = bamCigRefSpan(cigar[r].data(), nOps);
                    canRef = p0 >= 0 && rc != 0 &&
                             seqRecordUsesSquashWindow((uint16_t)refId[r], flag[r],
                                                       (uint64_t)p0 + 1, rc, seqSelfRefWStart,
                                                       seqSelfRefWBases, refBase);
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
                            if (seqSelfRefActive) {
                                seqSquashStretch(seqSelfRefSquash.data(), refBuf.data(), n,
                                                 (uint64_t)rl);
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
                            for (uint32_t k = 0; k < n; ++k)
                                seqAll.push_back(src[dfi++]);
                        }
                        rd += n;
                        break;
                    }
                    case 1: case 4: {
                        if (rd + n > len) n = len - rd;
                        for (uint32_t k = 0; k < n; ++k) {
                            const uint8_t d = src[dfi++];
                            if (xorMode && !useRaw) {
                                seqAll.push_back(d <= 3 ? (uint8_t)kBamRefActg4[d & 3] : d);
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
                    } else {
                        seqAll.push_back(d);
                    }
                    ++rd;
                }
            }
            if (dfiMatch != matchDiff.size() || (haveSplit && dfiRaw != rawDiff.size())) {
                LOG_ERROR("BamCodecActuator::decompress: SEQR stream length mismatch");
                return false;
            }
        return true;
    };

    size_t off = 0;
    for (Json::ArrayIndex si = 0; si < streams.size(); ++si) {
        const Json::Value& sm = streams[si];
        const std::string name = sm["name"].asString();
        const size_t dst = sm["dstlen"].asUInt64();
        const size_t src = sm["srclen"].asUInt64();
        const std::string magic = sm["coder"]["magic"].asString();
        if (name == "PNEXT" && sm["mode"].asString() == "pnext_qname_rebuild") {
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
                    if (!readVarint(rp, rend, step)) {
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
                    if (!constDelta && !readVarint(rp, rend, z)) {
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
            continue;
        }

        if (dst == 0) {
            continue;
        }
        std::shared_ptr<coder_io> io = std::make_shared<coder_io>(
            (uint8_t*)dataBase + off, (int32_t)dst);
        off += dst;
        /* Coders such as coder_fc and coder_bwt_cm read their parameters from the
           stream meta; coder_fc also needs dstlen to find its trailing index and
           reads its fields under a nested "coder" object (see its decode_line). */
        io->meta = sm["coder"];
        io->meta["coder"] = sm["coder"];
        io->meta["dstlen"] = (Json::Value::UInt)dst;

        if (name == "QNAME" && sm["mode"].asString() == "samqname") {
            std::vector<std::string> names;
            if (!bamQnameDecodeColumn(sm["qmeta"], dataBase + off - dst, dst, nRec, names)) {
                LOG_ERROR("BAM QNAME: archive column decode failed");
                return -1;
            }
            std::vector<uint8_t> qs;
            size_t qsLen = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                qsLen += names[r].size() + 1;
            }
            qs.reserve(qsLen);
            for (uint32_t r = 0; r < nRec; ++r) {
                qname[r] = std::move(names[r]);
                qs.insert(qs.end(), qname[r].begin(), qname[r].end());
                qs.push_back('\n');
            }
            appendColumnChecksum(columnChecksums, "QNAME", qs.data(), qs.size(), (int64_t)dst);
            continue;
        }

        if (name == "QUAL" && sm["mode"].asString() == "qual") {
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
            continue;
        }

        if (name == "CIGAR" && sm["mode"].asString() == "cigar-text") {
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
            continue;
        }

        std::shared_ptr<coder> dec = CoderFactory::makeDecoder(magic, io.get());
        if (dec == nullptr) {
            LOG_ERROR("BamCodecActuator::decompress: no decoder for magic %s", magic.c_str());
            return -1;
        }

        /* Whole-block columns: encoded with a single encode_line, decoded in one shot.
           coder_qname is the exception: it is line-based, so decode it one name at a
           time until the declared column length is filled. */
        std::vector<uint8_t> raw(src);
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
        if (name.rfind("QSEG", 0) == 0 && qnameNseg > 0) {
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
                    if (!readVarint(rp, rend, v)) {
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
                    if (!readVarint(rp, rend, zz)) {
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
            continue;
        }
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
            for (uint32_t r = 0; r < nRec; ++r) {
                flag[r] = (uint16_t)(raw[r * 2] | (raw[r * 2 + 1] << 8));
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
            int64_t prev = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                bool ok = false;
                prev += readSvarint(p, end, ok);
                if (!ok) { return -1; }
                nextRefId[r] = (int32_t)prev;
            }
        } else if (name == "POS") {
            int64_t prev = 0;
            int32_t prevRef = -1;
            for (uint32_t r = 0; r < nRec; ++r) {
                if (refId[r] != prevRef) {
                    prev = 0;
                    prevRef = refId[r];
                }
                bool ok = false;
                prev += readSvarint(p, end, ok);
                if (!ok) { return -1; }
                pos[r] = (uint32_t)prev;
            }
        } else if (name == "MAPQ") {
            for (uint32_t r = 0; r < nRec; ++r) {
                mapq[r] = raw[r];
            }
        } else if (name == "L_SEQ" && sm["mode"].asString() == "derived") {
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
                    if (!readVarint(rp, rend, step)) {
                        LOG_ERROR("BAM L_SEQ: exception ordinal truncated");
                        return -1;
                    }
                    ordinal += (uint32_t)step;
                    lines[i] = ordinal;
                }
                for (uint32_t i = 0; i < cnt; ++i) {
                    uint64_t len = 0;
                    if (!readVarint(rp, rend, len) || lines[i] >= nRec) {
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
                if (!readVarint(p, end, v)) { return -1; }
                lSeq[r] = (uint32_t)v;
            }
        } else if (name == "CIGAR_N") {
            for (uint32_t r = 0; r < nRec; ++r) {
                uint64_t v = 0;
                if (!readVarint(p, end, v)) { return -1; }
                cigar[r].resize((size_t)v);
            }
        } else if (name == "CIGAR") {
            uint64_t v = 0;
            size_t used = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                for (size_t k = 0; k < cigar[r].size(); ++k) {
                    if (!readVarint(p, end, v)) { return -1; }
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
        } else if (name == "QUAL") {
            qualAll.assign(raw.begin(), raw.end());
            qualMissingKnown = sm.isMember("qmiss_known") && sm["qmiss_known"].asUInt() != 0;
        } else if (name == "Q_MISS") {
            for (uint32_t r = 0; r < nRec && (size_t)(r >> 3) < raw.size(); ++r) {
                qualMissing[r] = (uint8_t)((raw[r >> 3] >> (r & 7)) & 1u);
            }
            qualMissingKnown = true;
        } else if (name == "SEQ_SELFREF") {
            seqSelfRefSquash.assign(raw.begin(), raw.end());
            seqSelfRefWStart = sm["wstart"].asInt64();
            seqSelfRefWBases = sm["wbases"].asInt64();
            seqSelfRefActive = true;
        } else if (name == "SEQ") {
            seqAll.assign(raw.begin(), raw.end());
            for (uint32_t r = 0; r < nRec; ++r) {
                seqOff[r + 1] = seqOff[r] + lSeq[r];
            }
        } else if (name == "SEQR_RUN") {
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
                if (!readVarint(rp, rend, run)) {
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
                                          sm.isMember("xor") && sm["xor"].asUInt() != 0)) {
                return -1;
            }
        } else if (name == "SEQR_M") {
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
                                          sm.isMember("xor") && sm["xor"].asUInt() != 0)) {
                return -1;
            }
        } else if (name == "SEQR") {
            if (!rebuildSeqFromDiff(raw, raw, false,
                                      sm.isMember("xor") && sm["xor"].asUInt() != 0)) {
                return -1;
            }
        } else if (name == "TAGS_SIDX" &&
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
            tagStrip = true;
        } else if (name == "TAGS_VALS") {
            tagValsRaw.assign(raw.begin(), raw.end());
        } else if (name == "TAGS_N") {
            for (uint32_t r = 0; r < nRec; ++r) {
                uint64_t v = 0;
                if (!readVarint(p, end, v)) { return -1; }
                tagsLen[r] = (uint32_t)v;
            }
        } else if (name == "TAGS") {
            tagAll.assign(raw.begin(), raw.end());
        } else {
            LOG_ERROR("BamCodecActuator::decompress: unknown column %s", name.c_str());
            return -1;
        }
    }

    /* New fast-BAM files store one aggregate checksum over the per-column
       payload hashes.  Older fast-BAM files have no marker and keep their old
       behaviour (no content check). */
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

    /* Rebuild the aux byte stream from the opt_strip sequence table. */
    if (tagStrip) {
        tagAll.clear();
        const uint8_t* sp = tagSidxRaw.data();
        const uint8_t* se = sp + tagSidxRaw.size();
        const uint8_t* vp = tagValsRaw.data();
        const uint8_t* ve = vp + tagValsRaw.size();

        auto signedText = [&](int64_t& out) -> bool {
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
        };
        auto unsignedText = [&](uint64_t& out) -> bool {
            uint64_t v = 0;
            bool any = false;
            while (vp < ve && *vp >= '0' && *vp <= '9') {
                v = v * 10 + (uint64_t)(*vp - '0');
                ++vp;
                any = true;
            }
            out = v;
            return any;
        };
        auto takeDelim = [&]() -> bool {
            if (vp < ve && (*vp == '\t' || *vp == '\n')) {
                ++vp;
                return true;
            }
            return false;
        };

        for (uint32_t r = 0; r < nRec; ++r) {
            uint64_t seqId = 0;
            if (!readVarint(sp, se, seqId) || seqId >= tagSeqs.size()) {
                LOG_ERROR("BAM TAGS: sequence index truncated at record %u", r);
                return -1;
            }
            const size_t start = tagAll.size();
            const bool emptySeq = tagSeqs[(size_t)seqId].empty();
            for (const auto& e : tagSeqs[(size_t)seqId]) {
                if (e.first.size() != 2 || e.second.size() != 1) {
                    LOG_ERROR("BAM TAGS: malformed sequence table");
                    return -1;
                }
                tagAll.insert(tagAll.end(), e.first.begin(), e.first.end());
                const uint8_t type = (uint8_t)e.second[0];
                tagAll.push_back(type);
                if (tagTyped) {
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
                            if (!readVarint(vp, ve, v)) {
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
                        default: {
                            uint64_t len = 0;
                            if (!readVarint(vp, ve, len) || len > (uint64_t)(ve - vp)) {
                                LOG_ERROR("BAM TAGS: value length truncated");
                                return -1;
                            }
                            tagAll.insert(tagAll.end(), vp, vp + (size_t)len);
                            vp += (size_t)len;
                            break;
                        }
                    }
                } else {
                    /* Text values: decimal integers, one char for A, and the
                       string bytes (without NUL) for Z/H. */
                    switch (type) {
                        case 'c': case 's': case 'i': {
                            int64_t v = 0;
                            if (!signedText(v) || !takeDelim()) {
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
                            if (!unsignedText(v) || !takeDelim()) {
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
                            if (!takeDelim()) {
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
                            if (!takeDelim()) {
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
            }
            if (!tagTyped && emptySeq) {
                /* The text encoder writes one newline for a record with no tags. */
                if (vp < ve && *vp == '\n') {
                    ++vp;
                } else {
                    LOG_ERROR("BAM TAGS: missing empty-record newline");
                    return -1;
                }
            }
            tagsLen[r] = (uint32_t)(tagAll.size() - start);
        }
        if (sp != se || vp != ve) {
            LOG_ERROR("BAM TAGS: trailing sequence/value data");
            return -1;
        }
    }

    /* Rebuild the split QNAME column from its per-segment streams. */
    if (qnameNseg > 0) {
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
    }

    /* Decoder-side TLEN rebuild (when the TLEN_R column is present). */
    if (!tlenExcLine.empty() || tlenHasConv) {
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

    /* Render SAM text lines, byte-identical to the textual BAM->SAM path; with bamOut the line is an intermediate. */
    bamrec::BamRecordScratch bamScratch;
    size_t tagOff = 0;
    size_t qualReadOff = 0;
    for (uint32_t r = 0; r < nRec; ++r) {
        std::string line;
        line.reserve(64 + 2 * lSeq[r]);
        line += qname[r];
        line += "\t";
        line += std::to_string(flag[r]);
        line += "\t";
        if (refId[r] < 0 || (size_t)refId[r] >= chrNames.size()) {
            line += "*";
        } else {
            line += chrNames[refId[r]];
        }
        line += "\t";
        line += (pos[r] == 0xFFFFFFFFu) ? "0" : std::to_string(pos[r] + 1);
        line += "\t";
        line += std::to_string(mapq[r]);
        line += "\t";
        if (cigar[r].empty()) {
            line += "*";
        } else {
            for (size_t k = 0; k < cigar[r].size(); ++k) {
                cigarOpText(cigar[r][k], line);
            }
        }
        line += "\t";
        if (nextRefId[r] < 0 || (size_t)nextRefId[r] >= chrNames.size()) {
            line += "*";
        } else if (nextRefId[r] == refId[r]) {
            line += "=";
        } else {
            line += chrNames[nextRefId[r]];
        }
        line += "\t";
        line += (nextPos[r] < 0) ? "0" : std::to_string((uint32_t)nextPos[r] + 1);
        line += "\t";
        line += std::to_string(tlen[r]);
        line += "\t";
        if (lSeq[r] > 0) {
            line.append((const char*)seqAll.data() + seqOff[r], lSeq[r]);
        } else {
            line += "*";
        }
        line += "\t";
        bool qualIsMissing = false;
        if (lSeq[r] > 0) {
            const uint8_t* qseg = qualAll.data() + qualReadOff;
            if (qualMissingKnown) {
                qualIsMissing = qualMissing[r] != 0;
            } else {
                /* Older files: all-'*' is the only signal available. */
                bool allStar = true;
                for (uint32_t qi = 0; qi < lSeq[r]; ++qi) {
                    if (qseg[qi] != '*') {
                        allStar = false;
                        break;
                    }
                }
                qualIsMissing = allStar;
            }
            qualReadOff += lSeq[r];
        }
        if (lSeq[r] == 0 || qualIsMissing) {
            line += "*";
        } else {
            line.append((const char*)qualAll.data() + qualReadOff - lSeq[r], lSeq[r]);
        }
        if (tagsLen[r] > 0) {
            renderBamTags(tagAll.data() + tagOff, tagAll.data() + tagOff + tagsLen[r], line);
            tagOff += tagsLen[r];
        }
        line += "\n";

        const uint8_t* payload = (const uint8_t*)line.data();
        size_t payloadLen = line.size();
        if (bamOut) {
            const int32_t built = bamrec::buildBamRecordFromSamLine(
                (const uint8_t*)line.data(), line.size(), refIndex, bamScratch);
            if (built < 0) {
                LOG_ERROR("BamCodecActuator::decompress: BAM record build failed");
                return -1;
            }
            if (built == 0) {
                continue;   /* invalid record: the text path drops it in BamWriter too */
            }
            /* Keep the original BAM QUAL bytes instead of re-quantizing from SAM
               text: CRAM does the same. Missing stays 0xFF; everything else is
               the parser's ASCII+33 byte minus 33. */
            if (lSeq[r] > 0) {
                size_t qoff = 0;
                if (bamRecQualOffset(bamScratch.rec, qoff)) {
                    const uint8_t* src = qualAll.data() + qualReadOff - lSeq[r];
                    for (uint32_t qi = 0; qi < lSeq[r]; ++qi) {
                        bamScratch.rec[qoff + qi] =
                            qualIsMissing ? (uint8_t)0xFF : (uint8_t)(src[qi] - 33);
                    }
                }
            }
            payload = bamScratch.rec.data();
            payloadLen = bamScratch.rec.size();
        }

        if ((size_t)outBlockPtr->getDataLen() + payloadLen > outBlockPtr->getBufferSize()) {
            if (0 != outBlockPtr->ensureCapacity((size_t)outBlockPtr->getDataLen() + payloadLen)) {
                LOG_ERROR("BamCodecActuator::decompress: output buffer grow failed");
                return -1;
            }
        }
        memcpy(outBlockPtr->getBuffer() + outBlockPtr->getDataLen(), payload, payloadLen);
        outBlockPtr->setDataLen(outBlockPtr->getDataLen() + (int64_t)payloadLen);
    }
    if (bamOut) {
        outBlockPtr->setBamPrebuilt(true);
    }
    return 0;
}
