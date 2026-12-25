/*
 * pbgz_hts.cpp - htslib record bridge over the pbgz C ABI.
 *
 * Both directions use the raw BAM record API: sam_hdr_t/bam1_t are converted
 * directly to/from the native BAM byte stream and the structured BAM columns,
 * without a SAM-text round-trip.
 */
#include "pbgz/pbgz_hts.h"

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
    kstring_t line{0, 0, nullptr};
    std::vector<uint8_t> bamBatch;
};

static size_t bridgeBatchBytes()
{
    static const size_t limit = [] {
        const char *env = std::getenv("PBGZ_BRIDGE_BATCH");
        if (env != nullptr && *env != '\0') {
            char *end = nullptr;
            const unsigned long long v = std::strtoull(env, &end, 10);
            if (end != env && *end == '\0') {
                return (size_t)v;
            }
        }
        return (size_t)(64u << 10);
    }();
    return limit;
}

static int flushBamBatch(pbgz_hts_writer *w)
{
    if (w == nullptr || w->bamBatch.empty()) {
        return PBGZ_OK;
    }
    const int rc = pbgz_writer_write_bam_batch(w->session, w->bamBatch.data(),
                                               w->bamBatch.size());
    if (rc == PBGZ_OK) {
        w->bamBatch.clear();
    }
    return rc;
}

static void appendLE32(std::vector<uint8_t> &out, uint32_t v)
{
    out.push_back((uint8_t)(v & 0xff));
    out.push_back((uint8_t)((v >> 8) & 0xff));
    out.push_back((uint8_t)((v >> 16) & 0xff));
    out.push_back((uint8_t)((v >> 24) & 0xff));
}

static void appendLE16(std::vector<uint8_t> &out, uint16_t v)
{
    out.push_back((uint8_t)(v & 0xff));
    out.push_back((uint8_t)((v >> 8) & 0xff));
}

static std::vector<uint8_t> makeBamHeader(const sam_hdr_t *hdr)
{
    std::vector<uint8_t> out;
    const char *text = sam_hdr_str((sam_hdr_t *)hdr);
    const uint32_t lText = text != nullptr ? (uint32_t)std::strlen(text) : 0;
    out.insert(out.end(), {'B', 'A', 'M', 1});
    appendLE32(out, lText);
    if (lText > 0) {
        out.insert(out.end(), text, text + lText);
    }
    const int32_t nRef = sam_hdr_nref(hdr);
    appendLE32(out, (uint32_t)nRef);
    for (int32_t i = 0; i < nRef; ++i) {
        const char *name = sam_hdr_tid2name(hdr, i);
        const uint32_t lName = (uint32_t)std::strlen(name) + 1;
        appendLE32(out, lName);
        out.insert(out.end(), name, name + lName); // includes trailing NUL
        appendLE32(out, (uint32_t)sam_hdr_tid2len(hdr, i));
    }
    return out;
}

static void appendBamRecord(std::vector<uint8_t> &out, const bam1_t *b)
{
    /* Mirror htslib bam_write1(): l_qname may include padding NULs
       (l_extranul); BAM's l_read_name excludes them and the padding bytes are
       not written.  The queue format is [LE32 body length][BAM record]. */
    const uint32_t qnameLen = (uint32_t)b->core.l_qname - b->core.l_extranul;
    const uint32_t bodyLen = (uint32_t)b->l_data - b->core.l_extranul;
    const uint32_t recordLen = 32 + bodyLen;
    out.reserve(out.size() + 4 + recordLen);
    appendLE32(out, recordLen);
    appendLE32(out, (uint32_t)b->core.tid);
    appendLE32(out, (uint32_t)b->core.pos);
    out.push_back((uint8_t)qnameLen);
    out.push_back((uint8_t)b->core.qual);
    appendLE16(out, (uint16_t)b->core.bin);
    appendLE16(out, (uint16_t)b->core.n_cigar);
    appendLE16(out, (uint16_t)b->core.flag);
    appendLE32(out, (uint32_t)b->core.l_qseq);
    appendLE32(out, (uint32_t)b->core.mtid);
    appendLE32(out, (uint32_t)b->core.mpos);
    appendLE32(out, (uint32_t)b->core.isize);
    if (qnameLen > 0) {
        out.insert(out.end(), b->data, b->data + qnameLen);
    }
    const size_t rest = (size_t)b->l_data - b->core.l_qname;
    if (rest > 0) {
        out.insert(out.end(), b->data + b->core.l_qname, b->data + b->core.l_qname + rest);
    }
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
    /* htslib always hands us bam1_t records.  Feed the raw BAM stream for both
       modes: archive then does BAM->SAM rendering on pbgz's render pool, fast
       parses BAM columns directly.  This avoids per-record sam_format1 in the
       htslib bridge. */
    pbgz_options bamOpt;
    if (opt != nullptr) {
        bamOpt = *opt;
    } else {
        pbgz_options_init(&bamOpt);
    }
    bamOpt.src_file_type = PBGZ_SRC_BAM;
    w->bamInput = true;
    w->session = pbgz_writer_open(io, &bamOpt);
    if (w->session == nullptr) {
        delete w;
        return nullptr;
    }
    return w;
}

extern "C" int pbgz_hts_writer_header(pbgz_hts_writer *w, const sam_hdr_t *hdr)
{
    if (w == nullptr || hdr == nullptr) {
        return PBGZ_ERR_ARG;
    }
    if (w->bamInput) {
        std::vector<uint8_t> bamHeader = makeBamHeader(hdr);
        return pbgz_writer_bam_header(w->session, bamHeader.data(), bamHeader.size());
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
    if (w->bamInput) {
        appendBamRecord(w->bamBatch, b);
        const size_t limit = bridgeBatchBytes();
        if (limit == 0 || w->bamBatch.size() >= limit) {
            return flushBamBatch(w);
        }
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
    return w != nullptr ? pbgz_session_set_level(w->session, level) : PBGZ_ERR_ARG;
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
    const int rc = flushBamBatch(w);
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
    int rc = flushBamBatch(w);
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
