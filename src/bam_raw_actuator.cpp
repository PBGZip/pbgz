/*
 * bam_raw_actuator.cpp - BAM raw-record binary fallback codec.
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

#include "bam_raw_actuator.h"
#include "coder_io.h"
#include "coder_fc.h"
#include "coder_bwt_cm.h"
#include "utils/checksum.h"
#include "coder_json.h"
#include "log/logger.h"

#include <cstring>
#include <memory>
#include <new>
#include <vector>

namespace {

/* Raw-BAM binary blocks are a record stream: [u32 recSize][record]...
   Split it into homogeneous sections before FC.  The mapping is lossless:
   quality bytes are rotated by +33 (matching SAM QUAL ASCII) and the inverse
   rotates them back, so arbitrary bytes including 0xFF are preserved.
   Metadata marks transformed blocks ("bam_xform"); old archives decode unchanged. */
static constexpr const char* kBamSplitXform = "splitq1";
static constexpr size_t kBamSplitMinBytes = 64u << 10;

static bool bamSplitForward(const uint8_t* in, size_t len, uint8_t* out)
{
    if (in == nullptr || len < 4) {
        return false;
    }
    std::vector<size_t> offsets;
    offsets.reserve(4096);
    size_t off = 0;
    while (off + 4 <= len) {
        int32_t recSize = 0;
        std::memcpy(&recSize, in + off, 4);
        if (recSize < 32 || (size_t)recSize > len - off - 4) {
            return false;
        }
        const uint8_t* rec = in + off + 4;
        const uint8_t lReadName = rec[8];
        uint16_t nCigar = 0;
        std::memcpy(&nCigar, rec + 12, 2);
        int32_t lSeq = 0;
        std::memcpy(&lSeq, rec + 16, 4);
        if (lReadName == 0 || lSeq < 0) {
            return false;
        }
        const size_t qLen = (size_t)lReadName;
        const size_t cLen = (size_t)nCigar * 4u;
        const size_t sLen = ((size_t)lSeq + 1u) / 2u;
        const size_t qlLen = (size_t)lSeq;
        if (32u + qLen + cLen + sLen + qlLen > (size_t)recSize) {
            return false;
        }
        offsets.push_back(off);
        off += 4u + (size_t)recSize;
    }
    if (off != len || offsets.empty() || offsets.size() > 0xffffffffu) {
        return false;
    }

    /* The transformed stream is exactly the input size + 4 (record count)
       because every field byte is kept, only reordered (QUAL is rotated). */
    if (out == nullptr) {
        return false;
    }
    uint8_t* dst = out;
    const uint32_t n = (uint32_t)offsets.size();
    std::memcpy(dst, &n, 4);
    dst += 4;
    for (size_t ro : offsets) {                 /* record sizes */
        std::memcpy(dst, in + ro, 4);
        dst += 4;
    }
    for (int b = 0; b < 32; ++b) {              /* fixed fields, byte-transposed */
        for (size_t ro : offsets) {
            *dst++ = in[ro + 4 + (size_t)b];
        }
    }
    for (size_t ro : offsets) {                 /* QNAME */
        const uint8_t* rec = in + ro + 4;
        const size_t qLen = rec[8];
        if (qLen != 0) {
            std::memcpy(dst, rec + 32, qLen);
            dst += qLen;
        }
    }
    for (size_t ro : offsets) {                 /* CIGAR */
        const uint8_t* rec = in + ro + 4;
        const uint8_t qLen = rec[8];
        uint16_t nCigar = 0;
        std::memcpy(&nCigar, rec + 12, 2);
        const size_t cLen = (size_t)nCigar * 4u;
        if (cLen != 0) {
            std::memcpy(dst, rec + 32 + qLen, cLen);
            dst += cLen;
        }
    }
    for (size_t ro : offsets) {                 /* SEQ (4-bit packed) */
        const uint8_t* rec = in + ro + 4;
        const uint8_t qLen = rec[8];
        uint16_t nCigar = 0;
        std::memcpy(&nCigar, rec + 12, 2);
        int32_t lSeq = 0;
        std::memcpy(&lSeq, rec + 16, 4);
        const uint8_t* seq = rec + 32 + qLen + (size_t)nCigar * 4u;
        const size_t sLen = ((size_t)lSeq + 1u) / 2u;
        if (sLen != 0) {
            std::memcpy(dst, seq, sLen);
            dst += sLen;
        }
    }
    for (size_t ro : offsets) {                 /* QUAL (+33, kept below dst) */
        const uint8_t* rec = in + ro + 4;
        const uint8_t qLen = rec[8];
        uint16_t nCigar = 0;
        std::memcpy(&nCigar, rec + 12, 2);
        int32_t lSeq = 0;
        std::memcpy(&lSeq, rec + 16, 4);
        const uint8_t* qual = rec + 32 + qLen + (size_t)nCigar * 4u +
                              (((size_t)lSeq + 1u) / 2u);
        const size_t nBytes = (size_t)lSeq;
        for (size_t i = 0; i < nBytes; ++i) {
            dst[i] = (uint8_t)(qual[i] + 33u);
        }
        dst += nBytes;
    }
    for (size_t ro : offsets) {                 /* AUX */
        const uint8_t* rec = in + ro + 4;
        int32_t recSize = 0;
        std::memcpy(&recSize, in + ro, 4);
        const uint8_t qLen = rec[8];
        uint16_t nCigar = 0;
        std::memcpy(&nCigar, rec + 12, 2);
        int32_t lSeq = 0;
        std::memcpy(&lSeq, rec + 16, 4);
        const size_t used = 32u + (size_t)qLen + (size_t)nCigar * 4u +
                            (((size_t)lSeq + 1u) / 2u) + (size_t)lSeq;
        const size_t auxLen = (size_t)recSize - used;
        if (auxLen != 0) {
            std::memcpy(dst, rec + used, auxLen);
            dst += auxLen;
        }
    }
    return (size_t)(dst - out) == len + 4;
}

static bool bamSplitInverse(const uint8_t* in, size_t len,
                            uint8_t* out, size_t outCap, size_t& outLen)
{
    outLen = 0;
    if (in == nullptr || len < 4 || out == nullptr) {
        return false;
    }
    uint32_t n = 0;
    std::memcpy(&n, in, 4);
    if (n == 0 || (uint64_t)n * 36u + 4u > (uint64_t)len) {
        return false;
    }
    size_t pos = 4;
    if ((uint64_t)n * 4u > len - pos) {
        return false;
    }
    const size_t recSizesPos = pos;
    pos += (size_t)n * 4u;
    if ((uint64_t)n * 32u > len - pos) {
        return false;
    }
    const size_t fixedPos = pos;
    pos += (size_t)n * 32u;

    auto fixedByte = [&](uint32_t i, int b) -> uint8_t {
        return in[fixedPos + (size_t)b * n + i];
    };
    uint64_t qTotal = 0, cTotal = 0, sTotal = 0, qlTotal = 0, auxTotal = 0, origTotal = 0;
    for (uint32_t i = 0; i < n; ++i) {
        uint32_t recSize = 0;
        std::memcpy(&recSize, in + recSizesPos + (size_t)i * 4u, 4);
        const uint32_t qLen = fixedByte(i, 8);
        if (recSize < 32 || qLen == 0) {
            return false;
        }
        const uint32_t nCigar = (uint32_t)fixedByte(i, 12) |
                                ((uint32_t)fixedByte(i, 13) << 8);
        const uint32_t lSeq = (uint32_t)fixedByte(i, 16) |
                              ((uint32_t)fixedByte(i, 17) << 8) |
                              ((uint32_t)fixedByte(i, 18) << 16) |
                              ((uint32_t)fixedByte(i, 19) << 24);
        if (lSeq > 0x7fffffff) {
            return false;
        }
        const uint64_t cLen = (uint64_t)nCigar * 4u;
        const uint64_t sLen = ((uint64_t)lSeq + 1u) / 2u;
        const uint64_t qlLen = lSeq;
        if (32u + (uint64_t)qLen + cLen + sLen + qlLen > recSize) {
            return false;
        }
        const uint64_t auxLen = recSize - 32u - qLen - cLen - sLen - qlLen;
        qTotal += qLen;
        cTotal += cLen;
        sTotal += sLen;
        qlTotal += qlLen;
        auxTotal += auxLen;
        origTotal += 4u + recSize;
    }
    const uint64_t expectedLen = 4u + (uint64_t)n * 36u + qTotal + cTotal + sTotal + qlTotal + auxTotal;
    if (expectedLen != len || origTotal > outCap) {
        return false;
    }
    size_t qPos = pos;
    size_t cPos = qPos + (size_t)qTotal;
    size_t sPos = cPos + (size_t)cTotal;
    size_t qlPos = sPos + (size_t)sTotal;
    size_t auxPos = qlPos + (size_t)qlTotal;

    size_t outPos = 0;
    for (size_t i = 0; i < n; ++i) {
        uint32_t recSize = 0;
        std::memcpy(&recSize, in + recSizesPos + (size_t)i * 4u, 4);
        if (outPos + 4u + recSize > outCap) {
            return false;
        }
        std::memcpy(out + outPos, &recSize, 4);
        uint8_t* rec = out + outPos + 4;
        for (int b = 0; b < 32; ++b) {
            rec[b] = fixedByte((uint32_t)i, b);
        }
        const uint32_t qLen = rec[8];
        const uint32_t nCigar = (uint32_t)rec[12] | ((uint32_t)rec[13] << 8);
        const uint32_t lSeq = (uint32_t)rec[16] | ((uint32_t)rec[17] << 8) |
                              ((uint32_t)rec[18] << 16) | ((uint32_t)rec[19] << 24);
        const size_t cLen = (size_t)nCigar * 4u;
        const size_t sLen = ((size_t)lSeq + 1u) / 2u;
        const size_t qlLen = (size_t)lSeq;
        const size_t auxLen = (size_t)recSize - 32u - qLen - cLen - sLen - qlLen;
        std::memcpy(rec + 32, in + qPos, qLen);
        qPos += qLen;
        std::memcpy(rec + 32 + qLen, in + cPos, cLen);
        cPos += cLen;
        std::memcpy(rec + 32 + qLen + cLen, in + sPos, sLen);
        sPos += sLen;
        uint8_t* qual = rec + 32 + qLen + cLen + sLen;
        for (size_t j = 0; j < qlLen; ++j) {
            qual[j] = (uint8_t)(in[qlPos + j] - 33u);
        }
        qlPos += qlLen;
        std::memcpy(qual + qlLen, in + auxPos, auxLen);
        auxPos += auxLen;
        outPos += 4u + recSize;
    }
    outLen = outPos;
    return outPos == (size_t)origTotal;
}

}  // namespace

bool BamRawBinaryCodecActuator::blockHasBamXform(RoughIOBlock* block, Json::Value* decoded)
{
    if (block == nullptr || block->getMetaLen() == 0) {
        return false;
    }
    Json::Value localMeta;
    coder_json metaCoder;
    metaCoder.decoder(block->getMetaBuffer(), (int64_t)block->getMetaLen(), localMeta);
    if (!localMeta.isObject() || !localMeta.isMember("streams") ||
        !localMeta["streams"].isObject()) {
        return false;
    }
    const Json::Value& streams = localMeta["streams"];
    if (!streams.isMember("bam_xform") || !streams["bam_xform"].isString() ||
        streams["bam_xform"].asString() != kBamSplitXform) {
        return false;
    }
    if (decoded != nullptr) {
        *decoded = std::move(localMeta);
    }
    return true;
}

int32_t BamRawBinaryCodecActuator::compress() {
    const uint8_t* srcPtr = inBlockPtr->getBuffer();
    const int64_t rawLen = inBlockPtr->getDataLen();
    if (rawLen < 0 || rawLen > (int64_t)UINT32_MAX) {
        LOG_ERROR("BAM raw binary compress: invalid input length %lld", (long long)rawLen);
        return -1;
    }
    const uint32_t srcLength = (uint32_t)rawLen;
    static thread_local std::unique_ptr<uint8_t[]> tlsXformBuf;
    static thread_local size_t tlsXformCap = 0;
    const uint8_t* payload = srcPtr;
    uint32_t payloadLength = srcLength;
    bool usedBamXform = false;
    if (srcLength >= kBamSplitMinBytes &&
        srcLength <= UINT32_MAX - 4u &&
        inBlockPtr->getBamColumns() != nullptr &&
        inBlockPtr->getBamColumns()->recordStreamOffset == 0) {
        const size_t xlen = (size_t)srcLength + 4u;
        if (tlsXformCap < xlen) {
            tlsXformBuf.reset(new (std::nothrow) uint8_t[xlen]);
            tlsXformCap = (tlsXformBuf != nullptr) ? xlen : 0;
        }
        if (tlsXformBuf != nullptr &&
            bamSplitForward(srcPtr, srcLength, tlsXformBuf.get())) {
            payload = tlsXformBuf.get();
            payloadLength = (uint32_t)xlen;
            usedBamXform = true;
        }
    }

    coder_io io (outBlockPtr->getCurrent(), outBlockPtr->getRemain());
    CoderFactory::applyLevel(&io, CoderType::BWT_CM, engineCompressLevel());
    if (payloadLength <= FC_MIN_LEN || payloadLength > FC_MAX_LEN) {
        coder_bwt_cm coder(&io);
        coder.encode_line(payload, payloadLength);
        coder.encode_flush();
    } else {
        coder_fc coder(&io);
        coder.encode_line(payload, payloadLength);
        coder.encode_flush();
    }

    outBlockPtr->setDataLen(io.data_len);
    if (updateInputBlockType_ && inBlockPtr->getBlockType() != BINARY) {
        LOG_DEBUG("Reset block type to %d", BINARY);
        inBlockPtr->setBlockType(BINARY);
    }

    Json::Value subMeta;
    Json::Value meta;
    subMeta["srclen"] = srcLength;
    subMeta["dstlen"] = io.data_len;
    subMeta["coder"] = io.meta;
    if (usedBamXform) {
        subMeta["bam_xform"] = kBamSplitXform;
        subMeta["xlen"] = payloadLength;
    }
    meta["streams"] = subMeta;

    const std::string blockHash = checksumHex(
        ChecksumType::FarmHash128, srcPtr, (size_t)srcLength);
    setChecksumMeta(meta, ChecksumType::FarmHash128, blockHash);

    // Compress meta information
    coder_json metaCoder;
    int64_t metaLength = metaCoder.encoder(meta, outBlockPtr->getMetaBuffer(), outBlockPtr->getRemain());
    if (metaLength < 0) {
        LOG_ERROR("Failed to compress meta information");
        return -1;
    }
    outBlockPtr->setMetaLen((uint32_t)metaLength);
    LOG_DEBUG("Compress BAM raw binary from %d to %d.", srcLength, io.data_len);
    return 0;
}

int32_t BamRawBinaryCodecActuator::decompress() {
    if (inBlockPtr == nullptr || outBlockPtr == nullptr) {
        LOG_ERROR("Invalid parameter, inBlockPtr or outBlockPtr is nullptr");
        return -1;
    }

    if (meta.isNull()) {
        coder_json metaCoder;
        metaCoder.decoder(inBlockPtr->getMetaBuffer(), (int64_t)inBlockPtr->getMetaLen(), meta);
    }
    if (!meta.isObject() || !meta.isMember("streams") || !meta["streams"].isObject()) {
        LOG_ERROR("BAM raw binary decompress: invalid meta");
        return -1;
    }
    const Json::Value& streams = meta["streams"];
    const uint32_t decSrcLen = streams["srclen"].asUInt();
    const uint32_t decDstLen = streams["dstlen"].asUInt();
    if (inBlockPtr->getDataLen() != decDstLen) {
        LOG_ERROR("Dst length not match.");
        return -1;
    }
    /* Size the output block for decSrcLen bytes before decoding, so expanded payloads cannot overflow it. */
    if (0 != outBlockPtr->ensureCapacity(((size_t)decSrcLen) * 2)) {
        LOG_ERROR("BAM raw binary decompress: cannot size output block for %u bytes", decSrcLen);
        return -1;
    }

    const bool hasXform = streams.isMember("bam_xform");
    uint32_t xlen = decSrcLen;
    if (hasXform) {
        if (!streams["bam_xform"].isString() ||
            streams["bam_xform"].asString() != kBamSplitXform ||
            !streams.isMember("xlen")) {
            LOG_ERROR("BAM raw binary decompress: unknown BAM transform");
            return -1;
        }
        xlen = streams["xlen"].asUInt();
        if (xlen < 4 || xlen > decSrcLen + 4) {
            LOG_ERROR("BAM raw binary decompress: invalid transformed length %u", xlen);
            return -1;
        }
    }

    std::vector<uint8_t> xbuf;
    uint8_t* decodeDest = outBlockPtr->getBuffer();
    if (hasXform) {
        xbuf.resize(xlen);
        decodeDest = xbuf.data();
    }

    uint32_t decoderLen = 0;
    coder_io io(inBlockPtr->getBuffer(), inBlockPtr->getDataLen());
    if (streams["coder"]["magic"] == "coder_bwt_cm") {
        coder_bwt_cm coder(&io);
        decoderLen = coder.decode_line(decodeDest, xlen, UINT8_MAX, false);
    } else if (streams["coder"]["magic"] == "coder_fc") {
        io.meta = streams;
        coder_fc coder(&io);
        decoderLen = coder.decode_line(decodeDest, xlen, UINT8_MAX, false);
    } else {
        LOG_ERROR("BAM raw binary decompress: unsupported coder %s",
                  streams["coder"]["magic"].asString().c_str());
        return -1;
    }

    if (hasXform) {
        if (decoderLen != xlen) {
            LOG_ERROR("BAM raw binary decompress: transformed length mismatch");
            return -1;
        }
        size_t rawLen = 0;
        if (!bamSplitInverse(xbuf.data(), xlen, outBlockPtr->getBuffer(),
                             (size_t)outBlockPtr->getBufferSize(), rawLen) ||
            rawLen != (size_t)decSrcLen) {
            LOG_ERROR("BAM raw binary decompress: inverse BAM transform failed");
            return -1;
        }
        decoderLen = (uint32_t)rawLen;
    }

    /* The decoded block has exactly decoderLen bytes; do not add to a stale
       dataLen left in a reused output block. */
    outBlockPtr->setDataLen(decoderLen);
    outBlockPtr->setBlockId(inBlockPtr->getBlockId());
    outBlockPtr->setBlockType(inBlockPtr->getBlockType());

    // Check checksum of source content (MD5 for old files, FarmHash128 for new ones)
    ChecksumType checksumType = ChecksumType::MD5;
    const std::string expected = getChecksumMeta(meta, checksumType);
    const std::string actual = checksumHex(
        checksumType, outBlockPtr->getBuffer(), (size_t)outBlockPtr->getDataLen());
    if (expected.empty() || actual != expected) {
        LOG_ERROR("checksum check failed, blockid = %d, method = %s",
                  outBlockPtr->getBlockId(), checksumTypeName(checksumType));
        return -1;
    }

    return 0;
}
