/*
 * bam_columns.h - column-oriented BAM record storage
 *
 * Keeps BAM fields in structured columns instead of converting records to SAM text:
 * fixed-width scalars stay scalars, bases stay 4-bit packed, and variable-length
 * fields are concatenated with a per-record length table. Each column is encoded by
 * the same coder preprocessing picked for that SAM field.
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
#include <string.h>
#include <vector>

struct BamColumns {
    uint32_t nRecords = 0;
    /* False until a worker has parsed the raw records into the columns below.
       In fast mode each coder thread parses its own block. */
    bool columnsBuilt = false;
    /* Byte offset where the [u32 size][record] stream starts; non-zero only when a
       SAM header is prepended to the first data block (!splitHeader). */
    uint32_t recordStreamOffset = 0;
    /* BAM header n_ref (-1 = unknown, for standalone parser callers). Preserved by clear(). */
    int32_t refCount = -1;

    /* Fixed-width columns, one entry per record. */
    std::vector<uint16_t> flag;
    std::vector<int32_t>  refId;
    std::vector<int32_t>  pos;        /* 0-based, as stored in BAM */
    std::vector<uint8_t>  mapq;
    std::vector<int32_t>  nextRefId;
    std::vector<int32_t>  nextPos;
    std::vector<int32_t>  tlen;
    std::vector<uint16_t> bin;        /* on-disk bin field, kept for raw fallback serialization */

    /* Variable-length columns: payload + per-record length. */
    std::vector<uint8_t>  qname;      /* read names, no NUL terminator */
    std::vector<uint32_t> qnameLen;

    std::vector<uint32_t> cigar;      /* BAM cigar ops, (op<<4)|len */
    std::vector<uint32_t> cigarLen;   /* ops per record */

    std::vector<uint8_t>  seq;        /* 4-bit packed bases, (lSeq+1)/2 bytes */
    std::vector<uint32_t> seqLen;     /* packed bytes per record */
    std::vector<int32_t>  lSeq;       /* base count per record */

    std::vector<uint8_t>  qual;       /* quality text bytes, lSeq per record */
    std::vector<uint8_t>  qualMissing;/* 1 when the source QUAL was all 0xFF (missing) */

    std::vector<uint8_t>  tags;       /* raw aux bytes */
    std::vector<uint32_t> tagsLen;

    void clear()
    {
        nRecords = 0;
        columnsBuilt = false;
        flag.clear();
        refId.clear();
        pos.clear();
        mapq.clear();
        nextRefId.clear();
        nextPos.clear();
        tlen.clear();
        bin.clear();
        qname.clear();
        qnameLen.clear();
        cigar.clear();
        cigarLen.clear();
        seq.clear();
        seqLen.clear();
        lSeq.clear();
        qual.clear();
        qualMissing.clear();
        tags.clear();
        tagsLen.clear();
    }
};

/* Record/record-stream parsers used by the worker that builds one block's columns
   (BamCodecActuator in fast mode). */
namespace bamcol {

inline const char kBaseMap[16] = {'=', 'A', 'C', 'M', 'G', 'R', 'S', 'V',
                                  'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N'};

inline uint16_t rU16(const uint8_t*& p) {
    uint16_t v;
    memcpy(&v, p, 2);
    p += 2;
    return v;
}
inline int32_t rI32(const uint8_t*& p) {
    int32_t v;
    memcpy(&v, p, 4);
    p += 4;
    return v;
}

/* Parse one BAM alignment record (data..data+size) into cols. Bases are expanded to
   characters; quality is raw phred with 0xFF rendered as '*'. Validates every length
   and field value before mutating cols, so a malformed record is rejected without
   leaving partial columns behind. */
inline int32_t parseRecord(const uint8_t* data, int32_t size, BamColumns& cols)
{
    if (data == nullptr || size < 32) {
        return -1;
    }
    const uint8_t* p = data;
    const uint8_t* end = data + size;

    const int32_t refID = rI32(p);
    const int32_t pos = rI32(p);
    const uint8_t lReadName = *p++;
    const uint8_t mapq = *p++;
    const uint16_t bin = rU16(p);
    const uint16_t nCigarOp = rU16(p);
    const uint16_t flag = rU16(p);
    const int32_t lSeq = rI32(p);
    const int32_t nextRefID = rI32(p);
    const int32_t nextPos = rI32(p);
    const int32_t tlen = rI32(p);

    /* l_read_name includes the trailing NUL; a valid SAM QNAME is 1..254 chars. */
    if (lReadName < 2 || lSeq < 0) {
        return -1;
    }
    if (cols.refCount >= 0) {
        if (refID < -1 || refID >= cols.refCount) {
            return -1;
        }
        if (nextRefID < -1 || nextRefID >= cols.refCount) {
            return -1;
        }
    }
    if (pos < -1 || nextPos < -1) {
        return -1;
    }
    const size_t remaining0 = (size_t)(end - p);
    if ((size_t)lReadName > remaining0) {
        return -1;
    }
    const uint8_t* qnameData = p;
    p += lReadName;
    if (qnameData[lReadName - 1] != 0) {
        return -1;
    }
    /* Printable ASCII including space (some real read names carry a space-separated
       comment); control characters and high-bit bytes are rejected. Fold the range
       check into a byte reduction so the compiler can vectorize it. */
    uint8_t qnameOutOfRange = 0;
    for (size_t i = 0; i + 1 < (size_t)lReadName; ++i) {
        const uint8_t v = (uint8_t)(qnameData[i] - (uint8_t)' ');
        if (v > qnameOutOfRange) {
            qnameOutOfRange = v;
        }
    }
    if (qnameOutOfRange > (uint8_t)('~' - ' ')) {
        return -1;
    }

    const size_t remaining1 = (size_t)(end - p);
    if ((size_t)nCigarOp > remaining1 / 4) {
        return -1;
    }
    const uint8_t* cigarData = p;
    p += (size_t)nCigarOp * 4;
    /* Validate CIGAR and materialize the column in a single pass; roll back the
       appended ops if a later record field turns out to be malformed. */
    const size_t cigarBase = cols.cigar.size();
    if (nCigarOp > 0) {
        cols.cigar.resize(cigarBase + nCigarOp);
    }
    uint32_t* cigarDst = (nCigarOp > 0) ? cols.cigar.data() + cigarBase : nullptr;
    uint64_t queryConsumed = 0;
    for (uint16_t i = 0; i < nCigarOp; ++i) {
        uint32_t v;
        memcpy(&v, cigarData + (size_t)i * 4, 4);   /* BAM is little-endian */
        const uint32_t opCode = v & 0xfu;
        const uint32_t opLen = v >> 4;
        if (__builtin_expect(opCode > 8u || opLen == 0u, 0)) {
            cols.cigar.resize(cigarBase);
            return -1;
        }
        if (opCode == 0u || opCode == 1u || opCode == 4u ||
            opCode == 7u || opCode == 8u) {
            queryConsumed += opLen;
        }
        cigarDst[i] = v;
    }
    if (nCigarOp > 0 && lSeq > 0 && queryConsumed != (uint64_t)lSeq) {
        cols.cigar.resize(cigarBase);
        return -1;
    }

    const uint32_t seqLen = (uint32_t)lSeq;
    const size_t packedLen = ((size_t)seqLen + 1) / 2;
    const size_t qualLen = (size_t)seqLen;
    const size_t remaining2 = (size_t)(end - p);
    if (packedLen > remaining2 || qualLen > remaining2 - packedLen) {
        return -1;
    }
    const uint8_t* seqData = p;
    p += packedLen;
    const uint8_t* qualData = p;
    p += qualLen;
    const uint8_t* tagsData = p;
    const size_t tagsLen = (size_t)(end - p);

    /* QUAL: all 0xFF is the missing-quality marker; otherwise every raw phred byte
       must fit 0..93 so the rendered ASCII stays in '!'..'~'. Validate with a
       vectorizable max reduction, then materialize the column below. */
    const size_t qualBase = cols.qual.size();
    bool qualMissing = false;
    if (qualLen > 0) {
        if (qualData[0] == 0xFF) {
            /* Missing quality must be all 0xFF; any concrete/mixed byte is invalid. */
            bool allMissing = true;
            for (size_t i = 0; i < qualLen; ++i) {
                if (qualData[i] != 0xFF) {
                    allMissing = false;
                    break;
                }
            }
            if (!allMissing) {
                cols.cigar.resize(cigarBase);
                return -1;
            }
            qualMissing = true;
        } else {
            uint8_t maxQual = 0;
            for (size_t i = 0; i < qualLen; ++i) {
                if (qualData[i] > maxQual) {
                    maxQual = qualData[i];
                }
            }
            if (maxQual > 93u) {
                cols.cigar.resize(cigarBase);
                return -1;
            }
        }
    }

    cols.flag.push_back(flag);
    cols.refId.push_back(refID);
    cols.pos.push_back(pos);
    cols.mapq.push_back(mapq);
    cols.nextRefId.push_back(nextRefID);
    cols.nextPos.push_back(nextPos);
    cols.tlen.push_back(tlen);
    cols.bin.push_back(bin);

    const uint32_t nameLen = (uint32_t)lReadName - 1u;
    cols.qname.insert(cols.qname.end(), qnameData, qnameData + nameLen);

    cols.qnameLen.push_back(nameLen);
    cols.cigarLen.push_back((uint32_t)nCigarOp);

    const size_t seqBase = cols.seq.size();
    cols.seq.resize(seqBase + (size_t)seqLen);
    if (seqLen > 0) {
        uint8_t *dst = cols.seq.data() + seqBase;
        const uint32_t pairs = seqLen >> 1;
        for (uint32_t i = 0; i < pairs; ++i) {
            const uint8_t byte = seqData[(size_t)i];
            dst[(size_t)i * 2] = (uint8_t)kBaseMap[byte >> 4];
            dst[(size_t)i * 2 + 1] = (uint8_t)kBaseMap[byte & 0x0f];
        }
        if (seqLen & 1) {
            dst[(size_t)pairs * 2] = (uint8_t)kBaseMap[seqData[(size_t)pairs] >> 4];
        }
    }
    cols.seqLen.push_back(seqLen);
    cols.lSeq.push_back(lSeq);

    cols.qualMissing.push_back(qualMissing ? 1 : 0);
    if (qualLen > 0) {
        cols.qual.resize(qualBase + qualLen);
        uint8_t* dst = cols.qual.data() + qualBase;
        if (qualMissing) {
            memset(dst, '*', qualLen);
        } else {
            for (size_t i = 0; i < qualLen; ++i) {
                dst[i] = (uint8_t)(qualData[i] + 33);
            }
        }
    }

    cols.tags.insert(cols.tags.end(), tagsData, tagsData + tagsLen);
    cols.tagsLen.push_back((uint32_t)tagsLen);
    return 0;
}

/* Parse a block buffer of [u32 recordSize][record] entries. On success fills cols
   and marks it built; returns 0, or -1 on a corrupt stream. */
inline int32_t parseRecordStream(const uint8_t* buf, size_t len, BamColumns& cols)
{
    cols.clear();
    if (buf == nullptr && len != 0) {
        return -1;
    }
    size_t off = 0;
    while (off + 4 <= len) {
        int32_t blockSize;
        memcpy(&blockSize, buf + off, 4);
        if (blockSize <= 0 || off + 4 + (size_t)blockSize > len) {
            cols.clear();
            return -1;
        }
        if (parseRecord(buf + off + 4, blockSize, cols) != 0) {
            cols.clear();
            return -1;
        }
        off += 4 + (size_t)blockSize;
    }
    if (off != len) {
        cols.clear();
        return -1;
    }
    cols.nRecords = (uint32_t)cols.lSeq.size();
    cols.columnsBuilt = true;
    return 0;
}

/* Inverse of kBaseMap, used when a pre-parsed column block has to be turned back
   into a raw BAM record stream (raw-binary fallback, index build). */
inline uint8_t baseNibbleOf(uint8_t ch)
{
    switch (ch) {
    case '=': return 0;
    case 'A': return 1;
    case 'C': return 2;
    case 'M': return 3;
    case 'G': return 4;
    case 'R': return 5;
    case 'S': return 6;
    case 'V': return 7;
    case 'T': return 8;
    case 'W': return 9;
    case 'Y': return 10;
    case 'H': return 11;
    case 'K': return 12;
    case 'D': return 13;
    case 'B': return 14;
    default:  return 15;
    }
}

inline void putLE16At(uint8_t *&p, uint16_t v)
{
    *p++ = (uint8_t)(v & 0xff);
    *p++ = (uint8_t)((v >> 8) & 0xff);
}

inline void putLE32At(uint8_t *&p, uint32_t v)
{
    *p++ = (uint8_t)(v & 0xff);
    *p++ = (uint8_t)((v >> 8) & 0xff);
    *p++ = (uint8_t)((v >> 16) & 0xff);
    *p++ = (uint8_t)((v >> 24) & 0xff);
}

/* Serialize a populated BamColumns block back to the [u32 size][BAM record] stream.
   Only the rare fallback/index paths use this; normal bridge compression keeps the
   columns all the way to the worker. */
inline bool serializeRecordStream(const BamColumns& cols, std::vector<uint8_t>& out)
{
    const uint32_t n = cols.nRecords ? cols.nRecords : (uint32_t)cols.lSeq.size();
    if (cols.lSeq.size() < n || cols.flag.size() < n || cols.refId.size() < n ||
        cols.pos.size() < n || cols.mapq.size() < n || cols.nextRefId.size() < n ||
        cols.nextPos.size() < n || cols.tlen.size() < n || cols.qnameLen.size() < n ||
        cols.cigarLen.size() < n || cols.qualMissing.size() < n || cols.tagsLen.size() < n) {
        return false;
    }
    size_t qOff = 0, cOff = 0, baseOff = 0, tagOff = 0;
    for (uint32_t r = 0; r < n; ++r) {
        const uint32_t nameLen = cols.qnameLen[r];
        const uint32_t lReadName = nameLen + 1;
        const int32_t lSeqI = cols.lSeq[r];
        if (lReadName > 255u || lSeqI < 0) {
            return false;
        }
        const uint32_t lSeq = (uint32_t)lSeqI;
        const uint32_t nCigar = cols.cigarLen[r];
        const size_t seqBytes = ((size_t)lSeq + 1) / 2;
        const uint32_t tagsLen = cols.tagsLen[r];
        const size_t recordLen = 32u + (size_t)lReadName + (size_t)nCigar * 4u +
                                 seqBytes + (size_t)lSeq + (size_t)tagsLen;
        if (recordLen > UINT32_MAX) {
            return false;
        }
        if (qOff + nameLen > cols.qname.size() ||
            cOff + nCigar > cols.cigar.size() ||
            baseOff + (size_t)lSeq > cols.seq.size() ||
            baseOff + (size_t)lSeq > cols.qual.size() ||
            tagOff + tagsLen > cols.tags.size()) {
            return false;
        }
        const size_t start = out.size();
        out.resize(start + 4 + recordLen);
        uint8_t *p = out.data() + start;
        putLE32At(p, (uint32_t)recordLen);
        putLE32At(p, (uint32_t)(int32_t)cols.refId[r]);
        putLE32At(p, (uint32_t)(int32_t)cols.pos[r]);
        *p++ = (uint8_t)lReadName;
        *p++ = cols.mapq[r];
        const uint16_t bin = (r < cols.bin.size()) ? cols.bin[r] : 0;
        putLE16At(p, bin);
        putLE16At(p, (uint16_t)nCigar);
        putLE16At(p, cols.flag[r]);
        putLE32At(p, lSeq);
        putLE32At(p, (uint32_t)(int32_t)cols.nextRefId[r]);
        putLE32At(p, (uint32_t)(int32_t)cols.nextPos[r]);
        putLE32At(p, (uint32_t)cols.tlen[r]);
        if (nameLen > 0) {
            memcpy(p, cols.qname.data() + qOff, nameLen);
            p += nameLen;
        }
        *p++ = 0;   /* QNAME terminator */
        for (uint32_t i = 0; i < nCigar; ++i) {
            putLE32At(p, cols.cigar[cOff + i]);
        }
        for (size_t i = 0; i < seqBytes; ++i) {
            const uint8_t hi = baseNibbleOf(cols.seq[baseOff + i * 2]);
            const uint8_t lo = (i * 2 + 1 < lSeq)
                                   ? baseNibbleOf(cols.seq[baseOff + i * 2 + 1])
                                   : 0;
            *p++ = (uint8_t)((hi << 4) | (lo & 0x0f));
        }
        if (cols.qualMissing[r] != 0) {
            if (lSeq > 0) {
                memset(p, 0xFF, lSeq);
                p += lSeq;
            }
        } else {
            for (uint32_t i = 0; i < lSeq; ++i) {
                *p++ = (uint8_t)(cols.qual[baseOff + i] - 33);
            }
        }
        if (tagsLen > 0) {
            memcpy(p, cols.tags.data() + tagOff, tagsLen);
            p += tagsLen;
        }
        qOff += nameLen;
        cOff += nCigar;
        baseOff += lSeq;
        tagOff += tagsLen;
    }
    return true;
}

}  /* namespace bamcol */
