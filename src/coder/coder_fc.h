/*
 * coder_fc.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <algorithm>
#include <cstring>
#include <vector>

#include "coder_io.h"
#include "coder.h"
#include "fc/pp.h"
#include "fc/transform.h"
#include "fc/fc.h"

#define FC_MIN_LEN 32
// #define FC_MIN_LEN 2048 // Set a conservative value first, because if too small, the encoded length may be greater than the original length, which causes fc compression errors and makes the above process difficult to handle
#define FC_MAX_LEN 2146435072

class coder_fc : public coder
{
public:
    coder_fc(coder_io *io)
    {
        this->io = io;
        this->io->m = coder_io::MUNSET;
        this->io->appen_magic("coder_fc");
        flushed = false;
        lzp_valid = true;

        // if (this->io->get_level() == 1)
        if (true)
        {
            this->ppHashSize = 17;
            this->ppMinLen = 28;
        }
        else
            check_exit(false,  coder_ns::CODER_ERR_INNER, "Currently level %d is not enabled", this->io->get_level());

        check_exit(!(ppMinLen < 4 || ppMinLen > 255),  coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, ppMinLen);
        check_exit(!(ppHashSize < 10 || ppHashSize > 28),  coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, ppMinLen);
    }

    virtual ~coder_fc()
    {
        if (io->m == coder_io::MENC && !flushed)
            encode_flush();
    }

    /* Only supports whole-block compression, not line mode. */
    bool supportsLineMode() const override { return false; }

    void encode_line(const uint8_t *in, const uint32_t in_len, bool need2hold __attribute__ ((unused)) = false) override
    {
        check_exit(io->m != coder_io::MENC, coder_ns::CODER_ERR_INNER, "only support block compress, not support line method"); // Not yet extended to line method
        check_exit(in_len > FC_MIN_LEN && in_len < FC_MAX_LEN,  coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, in_len);
        io->m = coder_io::MENC;

        /* A pure four-symbol block (SEQ ACGT / 0..3 codes) can use the compact DNA
           profile when the caller marks the stream as a long-read raw-SEQ candidate
           (meta["fcdna"], removed here before metadata is serialized).  LZP is only
           retained when a quick sample says it actually pays for itself; every
           other block takes the historical path without any extra probe work. */
        bool dnaCandidate = false;
        if (io->meta.isMember("fcdna"))
        {
            dnaCandidate = (io->meta["fcdna"].asInt() != 0);
            io->meta.removeMember("fcdna");
        }
        uint8_t symbols[4];
        if (dnaCandidate &&
            dnaAlphabetPrefix(in, in_len, symbols) &&
            !lzpWorthwhile(in, in_len, ppHashSize, ppMinLen) &&
            encodeDnaBlock(in, in_len, symbols))
        {
            return;
        }

        // First do pp prehandler
        uint8_t *lout;
        lout = static_cast<uint8_t*>(safe_alloc(in_len));
        check_exit(lout, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory not enough");
        int lzSize;
        int result = fc_preprocess(in, in + in_len, lout + 1, lout + in_len - 1, ppHashSize, ppMinLen);
        if (result >= 0)
        {
            result = (lout[0] = 1, result + 1);
            lzSize = result;
        }
        else {
            memcpy(lout, in, in_len);
            lzSize = in_len;
            lzp_valid = false;
        }
        check_exit(lzSize > 0, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d, in_len %d", __LINE__, lzSize, in_len);

        // Then do bwt
        index = fc_transform(lout, lzSize, &num_indexes, indexes);
        if (in_len < 64 * 1024)
            num_indexes = 0;
        check_exit(index >= FC_OK, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d, in_len %d", __LINE__, index, in_len);

        // Then compress
        uint8_t *fc_buff;
        bool need_alloc = (static_cast<uint32_t>(lzSize) + 4096) > in_len;
        if (need_alloc)
        {
            fc_buff = static_cast<uint8_t*>(safe_alloc((lzSize << 1) + 4096));
            check_exit(fc_buff, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory not enough");
        }
        else{
            fc_buff = this->io->data;
        }

        // result = fcinit();
        // check_exit(FC_OK == result, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d, in_len %d", __LINE__, result, in_len);
        result = fc_encode(lout, fc_buff + 1, lzSize, (lzSize << 1) - 1);
        check_exit(result >= 0, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d, in_len %d", __LINE__, result, in_len);
        result = (fc_buff[0] = 1, result + 1);

        if (need_alloc)
        {
            memcpy(this->io->data, fc_buff, result);
            free(fc_buff);
        }
        this->io->data_len += result;
        free(lout);
        // fprintf(stderr, "done\n");
    }

    void encode_flush() override
    {
        if (io->m != coder_io::MENC || flushed)
            return;

        io->meta["magic"] = io->get_magic();
        io->meta["bi"] = (Json::Value::Int)(index);
        io->meta["bn"] = (Json::Value::Int)(num_indexes);
        io->meta["lv"] = (Json::Value::Int)((lzp_valid ? 1 : 0));

        memcpy(io->data + this->io->data_len, indexes, 4 * num_indexes);
        this->io->data_len += 4 * num_indexes;

        flushed = true;
    }

    /* Decompress; returns actual length. */
    int32_t decode_line(uint8_t *out, uint32_t out_len, uint8_t split_ch = UINT8_MAX, bool need2hold __attribute__ ((unused)) = false) override
    {
        check_exit(io->m != coder_io::MDEC, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "only support block decompress, not support line method"); // Not yet extended to line method
        check_exit(split_ch == UINT8_MAX, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, split_ch);

        // fprintf(stderr, "decompress...");
        // int result = fcinit();
        // check_exit(FC_OK == result, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, result);

        uint8_t *lout;
        lout = static_cast<uint8_t*>(safe_alloc(out_len));
        check_exit(lout, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory not enough");

        const uint8_t profile = io->data[0];
        int result;
        if (profile >= 2 && profile <= 7)
        {
            /* profiles 2/3/4 are the original four-byte MTF layout (legacy archives);
               profiles 5/6/7 are the packed one-byte MTF layout. */
            const bool packedMtf = (profile >= 5);
            const uint8_t baseProfile = packedMtf ? (uint8_t)(profile - 3) : profile;
            uint8_t symbols[4];
            const uint8_t *payload = io->data + 1;
            if (baseProfile == 2)
            {
                symbols[0] = 0; symbols[1] = 1; symbols[2] = 2; symbols[3] = 3;
            }
            else if (baseProfile == 3)
            {
                symbols[0] = 'A'; symbols[1] = 'C'; symbols[2] = 'G'; symbols[3] = 'T';
            }
            else
            {
                memcpy(symbols, payload, 4);
                payload += 4;
            }

            result = packedMtf ? fc_decode_dna(payload, lout)
                               : fc_decode_dna_legacy(payload, lout);
            int lzSize = result;
            check_exit(lzSize > 0 && static_cast<uint32_t>(lzSize) <= out_len, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, lzSize);

            index = io->meta["coder"]["bi"].asInt();
            num_indexes = io->meta["coder"]["bn"].asInt();
            lzp_valid = io->meta["coder"]["lv"].asInt();
            if (num_indexes > 0)
                memcpy(indexes, io->data + io->meta["dstlen"].asInt() - (num_indexes * 4), (num_indexes * 4));

            result = fc_untransform(lout, lzSize, index, num_indexes, indexes);
            check_exit(result >= FC_OK, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, result);
            check_exit(!lzp_valid, coder_ns::CODER_ERR_INNER, "DNA FC stream unexpectedly has LZP enabled");

            for (int i = 0; i < lzSize; ++i)
            {
                out[i] = symbols[lout[i]];
            }
            result = lzSize;
        }
        else
        {
            result = fc_decode(io->data + 1, lout);
            int lzSize = result;
            check_exit(lzSize > 0 && static_cast<uint32_t>(lzSize) <= out_len, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, lzSize);

            index = io->meta["coder"]["bi"].asInt();
            num_indexes = io->meta["coder"]["bn"].asInt();
            lzp_valid = io->meta["coder"]["lv"].asInt();
            memcpy(indexes, io->data + io->meta["dstlen"].asInt() - (num_indexes * 4), (num_indexes * 4));

            // fprintf(stderr, "done\n");
            // fprintf(stderr, "untransform...");
            result = fc_untransform(lout, lzSize, index, num_indexes, indexes);
            check_exit(result >= FC_OK, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, result);

            if (lzp_valid)
            {
                result = fc_unpreprocess(lout + 1, lout + lzSize, out, ppHashSize, ppMinLen);
                check_exit(result >= 0, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d", __LINE__, result);
            } else {
                memcpy(out, lout, lzSize);
                result = lzSize;
            }
        }

        if (lout)
            free(lout);
        io->m = coder_io::MDEC;
        // fprintf(stderr, "done\n");

        return result;
    }

private:
    static constexpr uint32_t kDnaMinLen = 4096;
    static constexpr uint32_t kProbeBytes = 64u << 10;

    /* Detect four distinct byte values in the prefix only.  This keeps the common
       non-DNA and LZP-worthwhile paths cheap; encodeDnaBlock() validates the rest
       while remapping. */
    static bool dnaAlphabetPrefix(const uint8_t *in, uint32_t len, uint8_t symbols[4])
    {
        if (in == nullptr || len < kDnaMinLen)
            return false;
        const uint32_t probeLen = std::min<uint32_t>(len, kProbeBytes);
        bool seen[256] = {};
        int n = 0;
        for (uint32_t i = 0; i < probeLen; ++i)
        {
            const uint8_t c = in[i];
            if (!seen[c])
            {
                if (n == 4)
                    return false;
                seen[c] = true;
                symbols[n++] = c;
            }
        }
        if (n != 4)
            return false;
        std::sort(symbols, symbols + 4);
        return true;
    }

    static bool lzpProbeChunk(const uint8_t *in, uint32_t len, int hashSize, int minLen)
    {
        if (len < (uint32_t)minLen + 64)
            return false;
        std::vector<uint8_t> out(len);
        const int result = fc_preprocess(in, in + len, out.data(), out.data() + len, hashSize, minLen);
        if (result < 0)
            return false;
        return (uint64_t)(result + 1) * 1000 <= (uint64_t)len * 999;
    }

    /* LZP only pays when it removes a meaningful fraction of the block.  Probe the
       first 64 KiB, and only a middle chunk when the first is inconclusive, before
       paying for the full pass. */
    static bool lzpWorthwhile(const uint8_t *in, uint32_t len, int hashSize, int minLen)
    {
        const uint32_t first = std::min<uint32_t>(len, kProbeBytes);
        if (lzpProbeChunk(in, first, hashSize, minLen))
            return true;
        if (len > first)
        {
            const uint32_t midOff = (len - first) / 2;
            if (lzpProbeChunk(in + midOff, first, hashSize, minLen))
                return true;
        }
        return false;
    }

    bool encodeDnaBlock(const uint8_t *in, uint32_t in_len, const uint8_t symbols[4])
    {
        uint8_t *lout = static_cast<uint8_t*>(safe_alloc(in_len));
        check_exit(lout, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory not enough");

        uint8_t rank[256];
        memset(rank, 255, sizeof(rank));
        for (int i = 0; i < 4; ++i)
            rank[symbols[i]] = (uint8_t)i;
        for (uint32_t i = 0; i < in_len; ++i)
        {
            const uint8_t r = rank[in[i]];
            if (r == 255)
            {
                free(lout);
                return false;
            }
            lout[i] = r;
        }

        int bwtIndex = FC_BAD_ARGS;
        const int transformRet = fc_transform_single(lout, (int)in_len, &bwtIndex);
        check_exit(transformRet >= FC_OK && bwtIndex >= 0, coder_ns::CODER_ERR_INNER,
                   "check failed (%d) : %d, in_len %u", __LINE__, transformRet, in_len);
        index = bwtIndex;
        num_indexes = 0;
        lzp_valid = false;

        uint8_t profile = 7;   /* custom 4-byte alphabet table, packed MTF header */
        int mapBytes = 4;
        if (symbols[0] == 0 && symbols[1] == 1 && symbols[2] == 2 && symbols[3] == 3)
        {
            profile = 5;       /* 0..3 alphabet, packed MTF header */
            mapBytes = 0;
        }
        else if (symbols[0] == 'A' && symbols[1] == 'C' && symbols[2] == 'G' && symbols[3] == 'T')
        {
            profile = 6;       /* ACGT alphabet, packed MTF header */
            mapBytes = 0;
        }
        const int headerBytes = 1 + mapBytes;
        const uint64_t cap64 = (uint64_t)in_len * 2 + 4096;
        check_exit(cap64 <= 0x7ffffff0ULL, coder_ns::CODER_ERR_INNER,
                   "check failed (%d) : block too large for DNA FC (%u)", __LINE__, in_len);
        const int resultCap = (int)cap64;
        const int64_t remaining = (int64_t)this->io->data_capacity - this->io->data_len;
        const bool direct = remaining >= (int64_t)in_len + headerBytes + 32;
        uint8_t *fc_buff = nullptr;
        uint8_t *target = nullptr;
        int outCap = 0;
        if (direct)
        {
            target = this->io->data + this->io->data_len;
            outCap = (int)remaining;
        }
        else
        {
            fc_buff = static_cast<uint8_t*>(safe_alloc((size_t)resultCap + 8));
            check_exit(fc_buff, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory not enough");
            target = fc_buff;
            outCap = resultCap;
        }

        target[0] = profile;
        if (mapBytes)
            memcpy(target + 1, symbols, 4);

        int result = fc_encode_dna(lout, target + headerBytes, (int)in_len, outCap - headerBytes);
        if (result < 0 && direct)
        {
            /* The estimate was too tight (or the destination had no room); retry in a
               private buffer and copy only the exact compressed length. */
            fc_buff = static_cast<uint8_t*>(safe_alloc((size_t)resultCap + 8));
            check_exit(fc_buff, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory not enough");
            fc_buff[0] = profile;
            if (mapBytes)
                memcpy(fc_buff + 1, symbols, 4);
            result = fc_encode_dna(lout, fc_buff + headerBytes, (int)in_len, resultCap - headerBytes);
        }
        check_exit(result >= 0, coder_ns::CODER_ERR_INNER, "check failed (%d) : %d, in_len %u", __LINE__, result, in_len);
        result += headerBytes;

        if (fc_buff != nullptr)
        {
            memcpy(this->io->data + this->io->data_len, fc_buff, result);
            free(fc_buff);
        }
        this->io->data_len += result;
        free(lout);
        return true;
    }

    int ppHashSize;
    int ppMinLen;
    bool flushed;

    // used lzp
    bool lzp_valid;

    // bwt
    int index = FC_BAD_ARGS;
    uint8_t num_indexes = 0;
    int indexes[256];
};
