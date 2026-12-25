/*
 * pbgz_hts.cpp - htslib record bridge over the pbgz C ABI.
 *
 * Both directions use the raw BAM record API: sam_hdr_t/bam1_t are converted
 * directly to/from the native BAM byte stream and the structured BAM columns,
 * without a SAM-text round-trip.
 */
#include "pbgz/pbgz_hts.h"
#include "hts/pbgz_direct.h"
#include "bam_columns.h"

#include <htslib/sam.h>

#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <set>
#include <string>
#include <vector>

struct pbgz_hts_writer {
    pbgz_session *session = nullptr;
    bool fastMode = false;
    bool bamInput = false;
    bool directMode = false;
    bool rawOnly = false;
    kstring_t line{0, 0, nullptr};

    /* Direct structured BAM path: accumulate BamColumns, never a raw byte batch. */
    BamColumns directCols;
    uint64_t directRawLen = 0;
    uint32_t directRecords = 0;
    uint64_t directBases = 0;
    int32_t directRefCount = -1;
    uint32_t readsPerBlock = 10000;
    size_t blockMaxBases = 5000000;
    int level = 5;

    /* Rare malformed-record fallback keeps the old raw record stream for this file. */
    std::vector<uint8_t> rawFallback;
};

static void updateDirectBlockLimits(pbgz_hts_writer *w)
{
    if (w == nullptr) {
        return;
    }
    w->readsPerBlock = pbgz_bam_direct_reads_per_block(w->level);
    w->blockMaxBases = pbgz_bam_direct_block_max_bases(w->readsPerBlock);
}

static int flushDirectBlock(pbgz_hts_writer *w)
{
    if (w == nullptr || !w->directMode) {
        return PBGZ_OK;
    }
    int rc = PBGZ_OK;
    if (w->rawOnly) {
        if (!w->rawFallback.empty()) {
            rc = pbgz_session_bam_direct_push_raw(w->session, w->rawFallback.data(),
                                                  w->rawFallback.size());
            if (rc == PBGZ_OK) {
                w->rawFallback.clear();
            }
        }
    } else if (!w->directCols.lSeq.empty()) {
        w->directCols.columnsBuilt = true;
        w->directCols.nRecords = (uint32_t)w->directCols.lSeq.size();
        w->directCols.recordStreamOffset = 0;
        w->directCols.refCount = w->directRefCount;
        rc = pbgz_session_bam_direct_push(w->session, std::move(w->directCols),
                                          w->directRawLen);
        w->directCols = BamColumns();
    }
    if (rc == PBGZ_OK) {
        w->directRawLen = 0;
        w->directRecords = 0;
        w->directBases = 0;
    }
    return rc;
}

static std::string makeBamHeaderText(const sam_hdr_t *hdr)
{
    std::string out;
    std::set<std::string> sqRefs;
    const char *text = sam_hdr_str((sam_hdr_t *)hdr);
    if (text != nullptr) {
        const size_t len = std::strlen(text);
        size_t start = 0;
        while (start < len) {
            size_t end = start;
            while (end < len && text[end] != '\n') {
                ++end;
            }
            std::string line(text + start, end - start);
            while (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            if (!line.empty()) {
                if (line.rfind("@SQ", 0) == 0) {
                    const size_t sn = line.find("SN:");
                    if (sn != std::string::npos) {
                        const size_t s = sn + 3;
                        size_t e = line.find('\t', s);
                        if (e == std::string::npos) {
                            e = line.size();
                        }
                        sqRefs.insert(line.substr(s, e - s));
                    }
                }
                out += line;
                out.push_back('\n');
            }
            if (end == len) {
                break;
            }
            start = end + 1;
        }
    }
    const int32_t nRef = sam_hdr_nref((sam_hdr_t *)hdr);
    for (int32_t i = 0; i < nRef; ++i) {
        const char *name = sam_hdr_tid2name((sam_hdr_t *)hdr, i);
        if (name == nullptr || sqRefs.find(name) != sqRefs.end()) {
            continue;
        }
        out += "@SQ\tSN:";
        out += name;
        out += "\tLN:";
        out += std::to_string(sam_hdr_tid2len((sam_hdr_t *)hdr, i));
        out.push_back('\n');
    }
    if (out.empty()) {
        out = "@HD\tVN:1.6\n";
    }
    return out;
}

static inline void putLE32(uint8_t *&p, uint32_t v)
{
    *p++ = (uint8_t)(v & 0xff);
    *p++ = (uint8_t)((v >> 8) & 0xff);
    *p++ = (uint8_t)((v >> 16) & 0xff);
    *p++ = (uint8_t)((v >> 24) & 0xff);
}

static inline void putLE16(uint8_t *&p, uint16_t v)
{
    *p++ = (uint8_t)(v & 0xff);
    *p++ = (uint8_t)((v >> 8) & 0xff);
}

static void appendBamRecord(std::vector<uint8_t> &out, const bam1_t *b)
{
    /* Mirror htslib bam_write1(): l_qname may include padding NULs
       (l_extranul); BAM's l_read_name excludes them and the padding bytes are
       not written.  The queue format is [LE32 body length][BAM record]. */
    const uint32_t qnameLen = (uint32_t)b->core.l_qname - b->core.l_extranul;
    const uint32_t bodyLen = (uint32_t)b->l_data - b->core.l_extranul;
    const uint32_t recordLen = 32 + bodyLen;
    const size_t need = out.size() + 4 + (size_t)recordLen;
    if (need > out.capacity()) {
        /* Grow geometrically.  Reserving exactly need here made each record copy
           the whole growing batch (quadratic in the batch size, which made larger
           PBGZ_BRIDGE_BATCH values catastrophic). */
        size_t cap = out.capacity() ? out.capacity() : 4096u;
        while (cap < need) {
            size_t grow = cap >> 1;
            if (grow < 4096u) {
                grow = 4096u;
            }
            cap += grow;
        }
        out.reserve(cap);
    }
    const size_t oldSize = out.size();
    out.resize(need);
    uint8_t *p = out.data() + oldSize;
    putLE32(p, recordLen);
    putLE32(p, (uint32_t)b->core.tid);
    putLE32(p, (uint32_t)b->core.pos);
    *p++ = (uint8_t)qnameLen;
    *p++ = (uint8_t)b->core.qual;
    putLE16(p, (uint16_t)b->core.bin);
    putLE16(p, (uint16_t)b->core.n_cigar);
    putLE16(p, (uint16_t)b->core.flag);
    putLE32(p, (uint32_t)b->core.l_qseq);
    putLE32(p, (uint32_t)b->core.mtid);
    putLE32(p, (uint32_t)b->core.mpos);
    putLE32(p, (uint32_t)b->core.isize);
    if (qnameLen > 0) {
        std::memcpy(p, b->data, qnameLen);
        p += qnameLen;
    }
    const size_t rest = (size_t)b->l_data - b->core.l_qname;
    if (rest > 0) {
        std::memcpy(p, b->data + b->core.l_qname, rest);
        p += rest;
    }
}

/* Convert a decoded bam1_t directly into the structured column layout expected by
   BamCodecActuator.  Validation mirrors bamcol::parseRecord(); on any malformed
   field the writer falls back to the raw record stream for the rest of the file. */
static bool bam1ToColumns(const bam1_t *b, int32_t refCount, BamColumns &cols)
{
    if (b == nullptr || b->data == nullptr || b->l_data < 0) {
        return false;
    }
    const bam1_core_t &core = b->core;
    if (core.l_qseq < 0 || core.l_qname < (uint32_t)core.l_extranul + 2u ||
        (size_t)core.l_qname > (size_t)b->l_data) {
        return false;
    }
    const uint32_t qnameField = (uint32_t)core.l_qname - (uint32_t)core.l_extranul;
    if (qnameField < 2u || qnameField > 255u || qnameField > (size_t)b->l_data) {
        return false;
    }
    if (b->data[qnameField - 1] != 0) {
        return false;
    }
    const uint32_t nameLen = qnameField - 1u;
    for (uint32_t i = 0; i < nameLen; ++i) {
        const uint8_t ch = b->data[i];
        if (ch < (uint8_t)' ' || ch > (uint8_t)'~') {
            return false;
        }
    }
    if (core.tid < -1 || core.mtid < -1 || core.pos < -1 || core.mpos < -1) {
        return false;
    }
    if (refCount >= 0 && (core.tid >= refCount || core.mtid >= refCount)) {
        return false;
    }

    const size_t nCigar = core.n_cigar;
    const size_t cigarBytes = nCigar * 4u;
    const size_t lSeq = (size_t)core.l_qseq;
    const size_t seqBytes = (lSeq + 1u) / 2u;
    const size_t dataLen = (size_t)b->l_data;
    const size_t cigarOff = (size_t)core.l_qname;
    if (cigarOff > dataLen || cigarBytes > dataLen - cigarOff) {
        return false;
    }
    const size_t seqOff = cigarOff + cigarBytes;
    if (seqBytes > dataLen - seqOff) {
        return false;
    }
    const size_t qualOff = seqOff + seqBytes;
    if (lSeq > dataLen - qualOff) {
        return false;
    }
    const size_t tagsOff = qualOff + lSeq;
    const size_t tagsLen = dataLen - tagsOff;

    const size_t cigarBase = cols.cigar.size();
    if (nCigar > 0) {
        cols.cigar.resize(cigarBase + nCigar);
    }
    uint32_t *cigarDst = (nCigar > 0) ? cols.cigar.data() + cigarBase : nullptr;
    uint64_t queryConsumed = 0;
    const uint8_t *cigarData = b->data + cigarOff;
    for (size_t i = 0; i < nCigar; ++i) {
        uint32_t v = 0;
        std::memcpy(&v, cigarData + i * 4u, 4);
        const uint32_t opCode = v & 0xfu;
        const uint32_t opLen = v >> 4;
        if (opCode > 8u || opLen == 0u) {
            cols.cigar.resize(cigarBase);
            return false;
        }
        if (opCode == 0u || opCode == 1u || opCode == 4u ||
            opCode == 7u || opCode == 8u) {
            queryConsumed += opLen;
        }
        cigarDst[i] = v;
    }
    if (nCigar > 0 && lSeq > 0 && queryConsumed != lSeq) {
        cols.cigar.resize(cigarBase);
        return false;
    }

    bool qualMissing = false;
    const uint8_t *qualData = (lSeq > 0) ? (b->data + qualOff) : nullptr;
    if (lSeq > 0) {
        if (qualData[0] == 0xFF) {
            for (size_t i = 0; i < lSeq; ++i) {
                if (qualData[i] != 0xFF) {
                    cols.cigar.resize(cigarBase);
                    return false;
                }
            }
            qualMissing = true;
        } else {
            uint8_t maxQual = 0;
            for (size_t i = 0; i < lSeq; ++i) {
                if (qualData[i] > maxQual) {
                    maxQual = qualData[i];
                }
            }
            if (maxQual > 93u) {
                cols.cigar.resize(cigarBase);
                return false;
            }
        }
    }

    cols.flag.push_back(core.flag);
    cols.refId.push_back(core.tid);
    cols.pos.push_back(core.pos);
    cols.mapq.push_back(core.qual);
    cols.nextRefId.push_back(core.mtid);
    cols.nextPos.push_back(core.mpos);
    cols.tlen.push_back(core.isize);
    cols.bin.push_back(core.bin);

    if (nameLen > 0) {
        cols.qname.insert(cols.qname.end(), b->data, b->data + nameLen);
    }
    cols.qnameLen.push_back(nameLen);
    cols.cigarLen.push_back((uint32_t)nCigar);

    const size_t seqBase = cols.seq.size();
    cols.seq.resize(seqBase + lSeq);
    if (lSeq > 0) {
        const uint8_t *packed = b->data + seqOff;
        uint8_t *dst = cols.seq.data() + seqBase;
        const size_t pairs = lSeq >> 1;
        for (size_t i = 0; i < pairs; ++i) {
            const uint8_t byte = packed[i];
            dst[i * 2] = (uint8_t)bamcol::kBaseMap[byte >> 4];
            dst[i * 2 + 1] = (uint8_t)bamcol::kBaseMap[byte & 0x0f];
        }
        if (lSeq & 1u) {
            dst[pairs * 2] = (uint8_t)bamcol::kBaseMap[packed[pairs] >> 4];
        }
    }
    cols.seqLen.push_back((uint32_t)lSeq);
    cols.lSeq.push_back(core.l_qseq);

    cols.qualMissing.push_back(qualMissing ? 1u : 0u);
    if (lSeq > 0) {
        const size_t qualBase = cols.qual.size();
        cols.qual.resize(qualBase + lSeq);
        uint8_t *dst = cols.qual.data() + qualBase;
        if (qualMissing) {
            std::memset(dst, '*', lSeq);
        } else {
            for (size_t i = 0; i < lSeq; ++i) {
                dst[i] = (uint8_t)(qualData[i] + 33);
            }
        }
    }

    if (tagsLen > 0) {
        cols.tags.insert(cols.tags.end(), b->data + tagsOff, b->data + tagsOff + tagsLen);
    }
    cols.tagsLen.push_back((uint32_t)tagsLen);
    return true;
}

struct pbgz_hts_reader {
    pbgz_session *session = nullptr;
};

extern "C" pbgz_hts_writer *pbgz_hts_writer_open(const pbgz_io *io, const pbgz_options *opt)
{
    if (io == nullptr) {
        return nullptr;
    }
    auto *w = new (std::nothrow) pbgz_hts_writer();
    if (w == nullptr) {
        return nullptr;
    }
    w->fastMode = (opt != nullptr && opt->mode == PBGZ_COMPRESS_MODE_FAST);
    pbgz_options bamOpt;
    if (opt != nullptr) {
        bamOpt = *opt;
    } else {
        pbgz_options_init(&bamOpt);
    }
    bamOpt.src_file_type = PBGZ_SRC_BAM;
    w->bamInput = true;
    w->level = (bamOpt.level >= 1 && bamOpt.level <= 9) ? bamOpt.level : 5;
    updateDirectBlockLimits(w);
    w->session = pbgz_writer_open(io, &bamOpt);
    if (w->session == nullptr) {
        delete w;
        return nullptr;
    }
    if (pbgz_session_enable_bam_direct(w->session) != PBGZ_OK) {
        pbgz_writer_close(w->session);
        delete w;
        return nullptr;
    }
    w->directMode = true;
    return w;
}

extern "C" int pbgz_hts_writer_header(pbgz_hts_writer *w, const sam_hdr_t *hdr)
{
    if (w == nullptr || hdr == nullptr) {
        return PBGZ_ERR_ARG;
    }
    if (w->bamInput && w->directMode) {
        w->directRefCount = sam_hdr_nref((sam_hdr_t *)hdr);
        const std::string header = makeBamHeaderText(hdr);
        return pbgz_session_bam_direct_header(w->session, header.data(), header.size(),
                                              w->directRefCount);
    }
    const char *text = sam_hdr_str((sam_hdr_t *)hdr);
    if (text == nullptr) {
        return PBGZ_ERR_ARG;
    }
    return pbgz_writer_header(w->session, text, std::strlen(text));
}

extern "C" int pbgz_hts_writer_write(pbgz_hts_writer *w, const sam_hdr_t *hdr,
                                     const bam1_t *b)
{
    if (w == nullptr || hdr == nullptr || b == nullptr) {
        return PBGZ_ERR_ARG;
    }
    if (w->bamInput && w->directMode) {
        const uint64_t seqLen = (b->core.l_qseq > 0) ? (uint64_t)b->core.l_qseq : 0u;
        if (w->directRecords > 0 &&
            (w->directRecords >= w->readsPerBlock ||
             (w->blockMaxBases > 0 && w->directBases + seqLen > w->blockMaxBases))) {
            const int rc = flushDirectBlock(w);
            if (rc != PBGZ_OK) {
                return rc;
            }
        }
        if (w->rawOnly) {
            appendBamRecord(w->rawFallback, b);
        } else if (!bam1ToColumns(b, w->directRefCount, w->directCols)) {
            if (!w->directCols.lSeq.empty()) {
                if (!bamcol::serializeRecordStream(w->directCols, w->rawFallback)) {
                    return PBGZ_ERR_FORMAT;
                }
                w->directCols = BamColumns();
            }
            w->rawOnly = true;
            appendBamRecord(w->rawFallback, b);
        } else {
            w->directRawLen += 4ull + 32ull + (uint64_t)b->l_data -
                               (uint64_t)b->core.l_extranul;
        }
        ++w->directRecords;
        w->directBases += seqLen;
        return PBGZ_OK;
    }
    w->line.l = 0;
    const int n = sam_format1(hdr, b, &w->line);
    if (n < 0) {
        return PBGZ_ERR_FORMAT;
    }
    return pbgz_writer_write(w->session, w->line.s, (size_t)n);
}

extern "C" int pbgz_hts_writer_set_index(pbgz_hts_writer *w, const char *index_path)
{
    return w != nullptr ? pbgz_writer_set_index(w->session, index_path) : PBGZ_ERR_ARG;
}

extern "C" int pbgz_hts_writer_set_threads(pbgz_hts_writer *w, int threads)
{
    return w != nullptr ? pbgz_session_set_threads(w->session, threads) : PBGZ_ERR_ARG;
}

extern "C" int pbgz_hts_writer_set_level(pbgz_hts_writer *w, int level)
{
    if (w == nullptr) {
        return PBGZ_ERR_ARG;
    }
    const int rc = pbgz_session_set_level(w->session, level);
    if (rc == PBGZ_OK) {
        w->level = (level >= 1 && level <= 9) ? level : 5;
        updateDirectBlockLimits(w);
    }
    return rc;
}

extern "C" int pbgz_hts_writer_set_reference(pbgz_hts_writer *w, const char *fasta,
                                             const char *ni)
{
    return w != nullptr ? pbgz_session_set_reference(w->session, fasta, ni) : PBGZ_ERR_ARG;
}

extern "C" int pbgz_hts_writer_flush(pbgz_hts_writer *w)
{
    if (w == nullptr) {
        return PBGZ_ERR_ARG;
    }
    int rc = flushDirectBlock(w);
    if (rc != PBGZ_OK) {
        return rc;
    }
    return pbgz_writer_flush(w->session);
}

extern "C" int pbgz_hts_writer_close(pbgz_hts_writer *w)
{
    if (w == nullptr) {
        return PBGZ_ERR_ARG;
    }
    int rc = flushDirectBlock(w);
    const int closeRc = pbgz_writer_close(w->session);
    if (rc == PBGZ_OK) {
        rc = closeRc;
    }
    free(w->line.s);
    delete w;
    return rc;
}

static uint32_t readLE32(const uint8_t *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static uint16_t readLE16(const uint8_t *p)
{
    return (uint16_t)((uint16_t)p[0] | ((uint16_t)p[1] << 8));
}

/* Parse a raw BAM header ("BAM\1" + text + reference list) into a sam_hdr_t.
   Any reference missing an @SQ line is added so tid ordering stays exact. */
static sam_hdr_t *parseBamHeaderToHdr(const uint8_t *data, size_t len)
{
    if (data == nullptr || len < 12 || std::memcmp(data, "BAM\1", 4) != 0) {
        return nullptr;
    }
    const uint32_t lText = readLE32(data + 4);
    if ((uint64_t)lText + 12 > (uint64_t)len) {
        return nullptr;
    }
    const char *text = (const char *)data + 8;
    const uint8_t *p = data + 8 + (size_t)lText;
    const uint8_t *end = data + len;
    if (p + 4 > end) {
        return nullptr;
    }
    const uint32_t nRef = readLE32(p);
    p += 4;
    if (nRef > 1000000u) {
        return nullptr;
    }
    std::string headerText(text, (size_t)lText);
    std::set<std::string> sqRefs;
    {
        size_t pos = 0;
        while (pos < headerText.size()) {
            size_t nl = headerText.find('\n', pos);
            if (nl == std::string::npos) {
                nl = headerText.size();
            }
            std::string line = headerText.substr(pos, nl - pos);
            while (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            if (line.rfind("@SQ", 0) == 0) {
                const size_t sn = line.find("SN:");
                if (sn != std::string::npos) {
                    const size_t s = sn + 3;
                    size_t e = line.find('\t', s);
                    if (e == std::string::npos) {
                        e = line.size();
                    }
                    sqRefs.insert(line.substr(s, e - s));
                }
            }
            pos = nl + 1;
        }
    }
    for (uint32_t i = 0; i < nRef; ++i) {
        if (p + 4 > end) {
            return nullptr;
        }
        const uint32_t lName = readLE32(p);
        p += 4;
        if (lName == 0 || lName > 4096u || p + (size_t)lName + 4 > end) {
            return nullptr;
        }
        std::string name((const char *)p, (size_t)lName);
        while (!name.empty() && name.back() == '\0') {
            name.pop_back();
        }
        p += lName;
        const int32_t refLen = (int32_t)readLE32(p);
        p += 4;
        if (!name.empty() && sqRefs.find(name) == sqRefs.end()) {
            if (!headerText.empty() && headerText.back() != '\n') {
                headerText.push_back('\n');
            }
            headerText += "@SQ\tSN:" + name + "\tLN:" + std::to_string(refLen) + "\n";
        }
    }
    if (headerText.empty()) {
        return sam_hdr_init();
    }
    return sam_hdr_parse(headerText.size(), headerText.c_str());
}

/* Decode one raw BAM record body (after the leading block_size) into a bam1_t.
   Uses bam_set1() for the core/sequence layout and appends the raw aux bytes. */
static int parseBamRecordToBam1(const uint8_t *rec, size_t len, bam1_t *b)
{
    if (rec == nullptr || b == nullptr || len < 32) {
        return PBGZ_ERR_FORMAT;
    }
    const int32_t tid = (int32_t)readLE32(rec + 0);
    const int32_t pos = (int32_t)readLE32(rec + 4);
    const uint8_t lReadName = rec[8];
    const uint8_t mapq = rec[9];
    const uint16_t bin = readLE16(rec + 10);
    const uint16_t nCigar = readLE16(rec + 12);
    const uint16_t flag = readLE16(rec + 14);
    const int32_t lSeq = (int32_t)readLE32(rec + 16);
    const int32_t mtid = (int32_t)readLE32(rec + 20);
    const int32_t mpos = (int32_t)readLE32(rec + 24);
    const int32_t isize = (int32_t)readLE32(rec + 28);
    if (lReadName == 0 || lSeq < 0) {
        return PBGZ_ERR_FORMAT;
    }
    const size_t qnameEnd = 32ull + (size_t)lReadName;
    const size_t cigarBytes = (size_t)nCigar * 4ull;
    const size_t seqBytes = ((size_t)lSeq + 1) / 2;
    const size_t qualBytes = (size_t)lSeq;
    const size_t fixedEnd = qnameEnd + cigarBytes + seqBytes + qualBytes;
    if (fixedEnd > len) {
        return PBGZ_ERR_FORMAT;
    }
    const char *qname = (const char *)rec + 32;
    const uint8_t *cigarRaw = rec + qnameEnd;
    std::vector<uint32_t> cigar(nCigar);
    for (uint16_t i = 0; i < nCigar; ++i) {
        cigar[i] = readLE32(cigarRaw + (size_t)i * 4);
    }
    const uint8_t *packedSeq = rec + qnameEnd + cigarBytes;
    static const char kBaseMap[16] = {'=', 'A', 'C', 'M', 'G', 'R', 'S', 'V',
                                      'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N'};
    std::string seq;
    seq.resize((size_t)lSeq);
    for (int32_t i = 0; i < lSeq; ++i) {
        const uint8_t byte = packedSeq[(size_t)i >> 1];
        const uint8_t nib = (i & 1) ? (byte & 0x0f) : (byte >> 4);
        seq[(size_t)i] = kBaseMap[nib & 0x0f];
    }
    const uint8_t *qual = (lSeq > 0) ? (rec + qnameEnd + cigarBytes + seqBytes) : nullptr;
    const uint8_t *aux = rec + fixedEnd;
    const size_t auxLen = len - fixedEnd;

    /* bam_set1 takes qname length without the NUL terminator. */
    const size_t qnameLen = (size_t)lReadName - 1;
    const int dataLen = bam_set1(
        b, qnameLen, qname, flag, tid, pos, mapq,
        (size_t)nCigar, nCigar > 0 ? cigar.data() : nullptr,
        mtid, mpos, isize, (size_t)lSeq,
        lSeq > 0 ? seq.data() : nullptr,
        lSeq > 0 ? (const char *)qual : nullptr, auxLen);
    if (dataLen < 0) {
        return PBGZ_ERR_FORMAT;
    }
    if (auxLen > 0) {
        std::memcpy(b->data + dataLen, aux, auxLen);
        b->l_data = dataLen + (int)auxLen;
    }
    /* Preserve the on-disk bin field exactly. */
    b->core.bin = bin;
    return PBGZ_OK;
}

extern "C" pbgz_hts_reader *pbgz_hts_reader_open(const pbgz_io *io, const pbgz_options *opt)
{
    if (io == nullptr) {
        return nullptr;
    }
    auto *r = new (std::nothrow) pbgz_hts_reader();
    if (r == nullptr) {
        return nullptr;
    }
    r->session = pbgz_reader_open(io, opt);
    if (r->session == nullptr) {
        delete r;
        return nullptr;
    }
    return r;
}

extern "C" sam_hdr_t *pbgz_hts_reader_header(pbgz_hts_reader *r)
{
    if (r == nullptr) {
        return nullptr;
    }
    void *raw = nullptr;
    size_t len = 0;
    if (pbgz_reader_bam_header(r->session, &raw, &len) != PBGZ_OK) {
        return nullptr;
    }
    sam_hdr_t *hdr = parseBamHeaderToHdr((const uint8_t *)raw, len);
    pbgz_free(raw);
    return hdr;
}

extern "C" int pbgz_hts_reader_read(pbgz_hts_reader *r, const sam_hdr_t *hdr,
                                    bam1_t *b)
{
    if (r == nullptr || hdr == nullptr || b == nullptr) {
        return PBGZ_ERR_ARG;
    }
    void *record = nullptr;
    size_t len = 0;
    const int rc = pbgz_reader_read_bam(r->session, &record, &len);
    if (rc <= 0) {
        return rc;
    }
    const int parsed = parseBamRecordToBam1((const uint8_t *)record, len, b);
    pbgz_free(record);
    return parsed == PBGZ_OK ? 1 : parsed;
}

extern "C" int pbgz_hts_reader_set_threads(pbgz_hts_reader *r, int threads)
{
    return r != nullptr ? pbgz_session_set_threads(r->session, threads) : PBGZ_ERR_ARG;
}

extern "C" int pbgz_hts_reader_set_reference(pbgz_hts_reader *r, const char *fasta,
                                             const char *ni)
{
    return r != nullptr ? pbgz_session_set_reference(r->session, fasta, ni) : PBGZ_ERR_ARG;
}

extern "C" int pbgz_hts_reader_set_required_fields(pbgz_hts_reader *r, uint32_t fields)
{
    return r != nullptr ? pbgz_session_set_required_fields(r->session, fields) : PBGZ_ERR_ARG;
}

extern "C" int pbgz_hts_reader_seek(pbgz_hts_reader *r, int tid, int64_t beg, int64_t end)
{
    return r != nullptr ? pbgz_reader_seek(r->session, tid, beg, end) : PBGZ_ERR_ARG;
}

extern "C" int pbgz_hts_reader_close(pbgz_hts_reader *r)
{
    if (r == nullptr) {
        return PBGZ_ERR_ARG;
    }
    const int rc = pbgz_reader_close(r->session);
    delete r;
    return rc;
}

extern "C" const char *pbgz_hts_last_error(pbgz_hts_writer *w)
{
    return w != nullptr ? pbgz_last_error(w->session) : "";
}

extern "C" const char *pbgz_hts_reader_last_error(pbgz_hts_reader *r)
{
    return r != nullptr ? pbgz_last_error(r->session) : "";
}
