/*
 * index_actuator.cpp - Index actuator implementation file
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
 * FITNESS FOR A PARTICULAR PURPOSE OR NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

#include <algorithm>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>

#include "index_actuator.h"
#include "index_engine.h"
#include "pbgz_engine.h"
#include "pbgz_index.h"   /* SamIndex, used by the index paths below */
#include "sam_info.h"
#include "sam_seq_payload.h"
#include "bam_actuator.h"
#include "log/logger.h"
#include "coder/coder_io.h"
#include "coder/coder_json.h"
#include "coder/coder_bwt_cm.h"
#include "coder/coder_fc.h"
#include "coder_factory.h"

IndexActuator::IndexActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine)
    : Actuator(inPtr, outPtr, engine), flagDecoder(nullptr), chrDecoder(nullptr), posDecoder(nullptr) {
    headEndLine = 0;
}

IndexActuator::~IndexActuator() {
    flagDecoder.reset();
    chrDecoder.reset();
    posDecoder.reset();
    cigarDecoder.reset();
}

int32_t IndexActuator::initial() {
    if (inBlockPtr == nullptr) {
        return -1;
    }

    IndexEngine* idxEngine = dynamic_cast<IndexEngine*>(pbgzEngine);
    const bool binaryBam =
        inBlockPtr->getBlockType() == BINARY &&
        idxEngine != nullptr && idxEngine->isBamArchive();
    if (!supports(inBlockPtr->getBlockType()) && !binaryBam) {
        LOG_ERROR("Block type %d cannot be indexed.", inBlockPtr->getBlockType());
        return -1;
    }

    // Parse meta information
    coder_json metaCoder;
    Json::Value meta;
    metaCoder.decoder(inBlockPtr->getMetaBuffer(), inBlockPtr->getMetaLen(), meta);

    // Parse SAM header
    if (meta.isMember("header")) {
        if (parseHeader(meta) != 0) {
            LOG_ERROR("Parse SAM header failed");
            return -1;
        }
    }

    // Decode data fields and build index
    if (meta.isMember("bam")) {
        if (decodeBamAndBuildIndex(meta["bam"]) != 0) {
            LOG_ERROR("Decode and build BAM index failed");
            return -1;
        }
        return 0;
    }
    if (binaryBam) {
        if (!meta.isMember("streams") || !meta["streams"].isObject()) {
            LOG_ERROR("Index: BAM binary block %ld has no stream metadata",
                      (long)inBlockPtr->getBlockId());
            return -1;
        }
        if (decodeBamBinaryAndBuildIndex(meta["streams"]) != 0) {
            LOG_ERROR("Decode and build BAM binary index failed for block %ld",
                      (long)inBlockPtr->getBlockId());
            return -1;
        }
        return 0;
    }
    if (!meta.isMember("sam")) {
        LOG_INFO("No SAM/BAM data in this block");
        return 0;
    }

    Json::Value& samMeta = meta["sam"];
    Json::Value& streams = samMeta["streams"];
    uint32_t lineNum = samMeta["lines"].asUInt();

    int32_t readOffset = 0;
    if (meta.isMember("header")) {
        readOffset = meta["header"]["dstlen"].asUInt();
    }

    if (initDecoders(streams, readOffset) != 0) {
        LOG_ERROR("Initialize decoders failed");
        return -1;
    }

    if (skipUnneededFields(streams, readOffset) != 0) {
        LOG_ERROR("Skip unneeded fields failed");
        return -1;
    }

    if (decodeAndBuildIndex(lineNum) != 0) {
        LOG_ERROR("Decode and build index failed");
        return -1;
    }

    return 0;
}

int32_t IndexActuator::parseHeader(Json::Value& meta) {
    Json::Value& headerMeta = meta["header"];
    if (!headerMeta.isMember("srclen") || !headerMeta.isMember("dstlen") ||
        !headerMeta.isMember("lines") || !headerMeta.isMember("coder")) {
        LOG_ERROR("Invalid SAM header metadata for decompression");
        return -1;
    }

    headEndLine = headerMeta["lines"].asInt64();
    uint32_t dstLen = headerMeta["dstlen"].asUInt();

    // Create SAM file header decompressor from the recorded magic (BWT in archive, RANS in fast).
    coder_io headerIo(inBlockPtr->getBuffer(), dstLen, &ioErrSink, "SAM header");
    FieldDecoderArgs headerArgs;
    if (headerMeta["coder"].isMember("level")) {
        headerArgs.level = headerMeta["coder"]["level"].asInt();
    }
    std::shared_ptr<coder> headerDecoder =
        CoderFactory::makeFieldDecoder(headerMeta["coder"]["magic"].asString(), &headerIo,
                                       headerArgs);
    if (headerDecoder == nullptr) {
        LOG_ERROR("Unsupported SAM header coder: %s",
                  headerMeta["coder"]["magic"].asString().c_str());
        return -1;
    }

    // Decompress SAM file header data and parse chromosome info. A header line
    // (e.g. a long @PG command line) may exceed a fixed 1 KB scratch buffer; use
    // the full header size recorded in the metadata and reject decoder errors.
    uint32_t lineCount = 0;
    std::vector<uint8_t> tempBuffer((size_t)dstLen + 1);
    while (lineCount < headEndLine) {
        const int32_t decodedLen = headerDecoder->decode_line(
            tempBuffer.data(), (uint32_t)tempBuffer.size(), '\n', false);
        if (decodedLen == 0) {
            break;
        }
        if (decodedLen < 0) {
            LOG_ERROR("Decode SAM header line %u failed", lineCount);
            return -1;
        }
        std::string headStr((char*)tempBuffer.data(), (size_t)decodedLen);
        if (headStr.length() >= 3 && headStr.substr(0, 3) == "@SQ") {
            SamUtil::parseChromosomeInfo(headStr);
        }
        lineCount++;
    }

    return 0;
}

int32_t IndexActuator::initDecoders(const Json::Value& streams, int32_t& readOffset) {
    auto openField = [&](const Json::Value& fieldMeta, const char* name,
                         std::shared_ptr<coder_io>& io) -> std::shared_ptr<coder> {
        if (!fieldMeta.isMember("coder")) {
            LOG_ERROR("Index: field %s has no coder meta", name);
            return nullptr;
        }
        const uint32_t dstLen = fieldMeta["dstlen"].asUInt();
        io = makeCoderIo(inBlockPtr->getBuffer() + readOffset, dstLen, name);
        FieldDecoderArgs args;
        if (fieldMeta["coder"].isMember("level")) {
            args.level = fieldMeta["coder"]["level"].asInt();
        }
        AuxPayloadPtr posPrior;
        if (fieldMeta["coder"]["magic"].asString() == "coder_arith" && pbgzEngine != nullptr) {
            posPrior = pbgzEngine->getPosPrior();
            args.posPrior = posPrior.get();
        }
        std::shared_ptr<coder> dec =
            CoderFactory::makeFieldDecoder(fieldMeta["coder"]["magic"].asString(), io.get(), args);
        if (dec == nullptr) {
            LOG_ERROR("Index: unsupported coder %s for field %s",
                      fieldMeta["coder"]["magic"].asString().c_str(), name);
            return nullptr;
        }
        readOffset += dstLen;
        return dec;
    };

    // Initialize ID field decoders if needed (field 0)
    if (streams.size() > 0 && streams[0]["field"].asUInt() == 0) {
        const Json::Value& idMeta = streams[0];
        const Json::Value& idStreamMeta = idMeta["streams"];
        for (uint32_t i = 0; i < idStreamMeta.size(); ++i) {
            readOffset += idStreamMeta[i]["dstlen"].asUInt();
        }
    }

    // FLAG (field 1): fixed-width number or text lines.
    if (streams.size() > 1 && streams[1]["field"].asUInt() == 1) {
        flagStringMode = streams[1].isMember("mode") && streams[1]["mode"].asString() == "string";
        flagDecoder = openField(streams[1], "FLAG", flagIo);
        if (flagDecoder == nullptr) {
            return -1;
        }
    }

    // RNAME (field 2): chromosome index, one uint16 per record.
    if (streams.size() > 2 && streams[2]["field"].asUInt() == 2) {
        chrDecoder = openField(streams[2], "RNAME", chrIo);
        if (chrDecoder == nullptr) {
            return -1;
        }
    }

    // POS (field 3): delta-varint, text, or fixed uint32 depending on the writer's mode.
    if (streams.size() > 3 && streams[3]["field"].asUInt() == 3) {
        const std::string mode = streams[3].isMember("mode")
                                     ? streams[3]["mode"].asString() : std::string();
        posStringMode = (mode == "string");
        posDeltaMode = (mode == "pos_delta");
        posDecoder = openField(streams[3], "POS", posIo);
        if (posDecoder == nullptr) {
            return -1;
        }
    }

    return 0;
}

int32_t IndexActuator::skipUnneededFields(const Json::Value& streams, int32_t& readOffset) {
    for (uint32_t idx = 4; idx < streams.size(); ++idx) {
        const Json::Value& fieldMeta = streams[idx];
        uint32_t fieldIdx = fieldMeta["field"].asUInt();

        if (fieldIdx == 5) {
            const uint32_t dstLen = fieldMeta["dstlen"].asUInt();
            cigarLineCap = std::max<uint32_t>(
                1024, fieldMeta.isMember("srclen") ? fieldMeta["srclen"].asUInt() + 1 : 1024);
            cigarIo = makeCoderIo(inBlockPtr->getBuffer() + readOffset, dstLen, "CIGAR");
            FieldDecoderArgs args;
            if (fieldMeta["coder"].isMember("level")) {
                args.level = fieldMeta["coder"]["level"].asInt();
            }
            cigarDecoder = CoderFactory::makeFieldDecoder(
                fieldMeta["coder"]["magic"].asString(), cigarIo.get(), args);
            if (cigarDecoder == nullptr) {
                LOG_ERROR("Index: unsupported CIGAR coder %s",
                          fieldMeta["coder"]["magic"].asString().c_str());
                return -1;
            }
            readOffset += dstLen;
        } else if (fieldIdx == 9) {
            // Base field - skip it and any sub-streams
            if (fieldMeta.isMember("streams")) {
                const Json::Value& baseStreams = fieldMeta["streams"];
                for (uint32_t i = 0; i < baseStreams.size(); ++i) {
                    readOffset += baseStreams[i]["dstlen"].asUInt();
                }
            } else {
                readOffset += fieldMeta["totaldstlen"].asUInt();
            }
        } else if (fieldIdx == 10) {
            // Quality field - skip it and its sub-streams
            if (fieldMeta.isMember("streams")) {
                const Json::Value& qualStreams = fieldMeta["streams"];
                for (uint32_t i = 0; i < qualStreams.size(); ++i) {
                    readOffset += qualStreams[i]["dstlen"].asUInt();
                }
            } else {
                readOffset += fieldMeta["totaldstlen"].asUInt();
            }
        } else if (fieldIdx != 1 && fieldIdx != 2 && fieldIdx != 3) {
            readOffset += fieldMeta["dstlen"].asUInt();
        }
    }

    return 0;
}

int32_t IndexActuator::decodeAndBuildIndex(uint32_t lineNum) {
    SortKey lastKey = {0, 0};
    // Reserve space for validation
    sortKeys.reserve(lineNum > 2 ? 2 : lineNum);

    // Track for each chromosome: index chunks split every 1000 records.
    std::map<uint16_t, std::vector<SamIndexChunk>> chrBlockStats;
    std::vector<uint8_t> cigarBuf(cigarDecoder != nullptr ? cigarLineCap : 0);

    for (uint32_t lineNo = 0; lineNo < lineNum; ++lineNo) {
        uint16_t chrIndex = 0xFFFF;
        uint16_t flag = 0;
        uint32_t mapPos = 0;

        // Decode FLAG (field 1): text lines or fixed uint16.
        if (flagDecoder != nullptr) {
            if (flagStringMode) {
                uint8_t tempBuffer[64];
                int32_t decodedLen = flagDecoder->decode_line(tempBuffer, sizeof(tempBuffer), '\t', false);
                if (decodedLen > 0) {
                    size_t textLen = (size_t)decodedLen;
                    if (tempBuffer[textLen - 1] == '\t' || tempBuffer[textLen - 1] == '\n') {
                        --textLen;
                    }
                    if (textLen > 0) {
                        flag = (uint16_t)strtoul(std::string((char*)tempBuffer, textLen).c_str(),
                                                 nullptr, 10);
                    }
                }
            } else {
                uint8_t tempBuffer[2];
                int32_t decodedLen = flagDecoder->decode_line(tempBuffer, sizeof(tempBuffer), UINT8_MAX, false);
                if (decodedLen == sizeof(uint16_t)) {
                    memcpy(&flag, tempBuffer, sizeof(uint16_t));
                }
            }
        }

        // Decode RNAME (field 2) - chromosome index
        if (chrDecoder != nullptr) {
            uint8_t tempBuffer[2];
            int32_t decodedLen = chrDecoder->decode_line(tempBuffer, sizeof(tempBuffer), UINT8_MAX, false);
            if (decodedLen == sizeof(uint16_t)) {
                memcpy(&chrIndex, tempBuffer, sizeof(uint16_t));
            }
        }

        // Decode POS (field 3): delta-varint (current layout), text, or fixed uint32.
        if (posDecoder != nullptr) {
            if (posDeltaMode) {
                if (chrIndex != posLastChr) {
                    posDeltaPrev = 0;
                    posLastChr = chrIndex;
                }
                uint64_t delta = 0;
                int shift = 0;
                bool ok = true;
                for (;;) {
                    uint8_t b = 0;
                    if (posDecoder->decode_line(&b, 1, UINT8_MAX, false) != 1) {
                        ok = false;
                        break;
                    }
                    delta |= (uint64_t)(b & 0x7f) << shift;
                    if ((b & 0x80) == 0) {
                        break;
                    }
                    shift += 7;
                    if (shift >= 64) {
                        ok = false;
                        break;
                    }
                }
                if (!ok) {
                    LOG_ERROR("Index: POS delta stream truncated at line %u", lineNo);
                    return -1;
                }
                posDeltaPrev += (int64_t)delta;
                mapPos = (uint32_t)posDeltaPrev;
            } else if (posStringMode) {
                uint8_t tempBuffer[32];
                int32_t decodedLen = posDecoder->decode_line(tempBuffer, sizeof(tempBuffer), '\t', false);
                if (decodedLen > 0) {
                    size_t textLen = (size_t)decodedLen;
                    if (tempBuffer[textLen - 1] == '\t' || tempBuffer[textLen - 1] == '\n') {
                        --textLen;
                    }
                    if (textLen > 0) {
                        mapPos = (uint32_t)strtoul(std::string((char*)tempBuffer, textLen).c_str(),
                                                   nullptr, 10);
                    }
                }
            } else {
                uint8_t tempBuffer[4];
                int32_t decodedLen = posDecoder->decode_line(tempBuffer, sizeof(tempBuffer), UINT8_MAX, false);
                if (decodedLen == sizeof(uint32_t)) {
                    memcpy(&mapPos, tempBuffer, sizeof(uint32_t));
                }
            }
        }

        // Decode CIGAR to compute the record's reference end for region overlap.
        int64_t refEnd = -1;
        uint32_t refSpan = 0;
        if (cigarDecoder != nullptr) {
            const int32_t decoded = cigarDecoder->decode_line(cigarBuf.data(), cigarLineCap, '\t', false);
            if (decoded < 0) {
                LOG_ERROR("Index: CIGAR decode failed at line %u", lineNo);
                return -1;
            }
            if (decoded > 1) {
                refSpan = cigarRefConsumed(cigarBuf.data(), (uint32_t)decoded);
            }
            refEnd = (int64_t)mapPos + (refSpan > 0 ? (int64_t)refSpan - 1 : 0);
        }

        // Validate ordering for mapped reads
        if ((flag & 0x04) == 0 && chrIndex != 0xFFFF && chrIndex != 0xFFFE) {
            SortKey currentKey = {chrIndex, mapPos};

            // Check if the current line is in ascending order
            if (currentKey < lastKey) {
                LOG_ERROR("SAM block %d is not sorted by chrIndex and mapPos: line %u (chr=%u,pos=%u) < line %u-1 (chr=%u,pos=%u)",
                    inBlockPtr->getBlockId(), lineNo, chrIndex, mapPos, lineNo,
                    lastKey.chrIndex, lastKey.mapPos);
                return -1;
            }

            if (lineNo < 2) {
                sortKeys.push_back(currentKey);
            }
            lastKey = currentKey;

            addSamIndexRecord(chrBlockStats[chrIndex], mapPos, refEnd);
        }
    }

    // Add block-level index to SamIndex singleton
    for (const auto& chrPair : chrBlockStats) {
        uint16_t chrIndex = chrPair.first;
        const auto& chunks = chrPair.second;

        int64_t refPos = SamInfo::getInstance().getPositionByIndex(chrIndex);
        if (refPos == -1) {
            continue;
        }

        for (const auto& chunk : chunks) {
            SamIndex::getInstance().addSamIndex(chrIndex, chunk.firstPos, chunk.count,
                                                inBlockPtr->getBlockId(), 0,
                                                chunk.maxRefEnd);
        }
    }

    return 0;
}

namespace {

bool readIndexVarint(const uint8_t*& p, const uint8_t* end, uint64_t& out)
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

int64_t readIndexSvarint(const uint8_t*& p, const uint8_t* end, bool& ok)
{
    uint64_t zz = 0;
    ok = readIndexVarint(p, end, zz);
    return (int64_t)((zz >> 1) ^ -(uint64_t)(zz & 1));
}

}  // namespace

int32_t IndexActuator::decodeBamColumn(const Json::Value& sm, const std::string& name,
                                       const uint8_t* payload, uint32_t dst, uint32_t src,
                                       std::vector<uint8_t>& raw)
{
    const std::string magic = sm["coder"]["magic"].asString();
    std::shared_ptr<coder_io> io = std::make_shared<coder_io>((uint8_t*)payload, (int32_t)dst);
    io->meta = sm["coder"];
    io->meta["coder"] = sm["coder"];
    io->meta["dstlen"] = (Json::Value::UInt)dst;
    FieldDecoderArgs args;
    AuxPayloadPtr posPrior;
    if (sm["coder"].isMember("level")) {
        args.level = sm["coder"]["level"].asInt();
    }
    if (name == "POS") {
        posPrior = (pbgzEngine != nullptr) ? pbgzEngine->getPosPrior() : AuxPayloadPtr();
        args.posPrior = posPrior.get();
    }
    std::shared_ptr<coder> dec = CoderFactory::makeFieldDecoder(magic, io.get(), args);
    if (dec == nullptr) {
        LOG_ERROR("Index: no decoder for BAM column %s (magic %s)",
                  name.c_str(), magic.c_str());
        return -1;
    }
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
        LOG_ERROR("Index: BAM column %s decode failed (got %d of %llu)",
                  name.c_str(), got, (unsigned long long)src);
        return -1;
    }
    return 0;
}

int32_t IndexActuator::buildIndexFromArrays(const std::vector<uint16_t>& flags,
                                            const std::vector<uint16_t>& chrs,
                                            const std::vector<uint32_t>& positions,
                                            const std::vector<uint32_t>& refSpans,
                                            bool haveCigar)
{
    const uint32_t lineNum = (uint32_t)flags.size();
    SortKey lastKey = {0, 0};
    std::map<uint16_t, std::vector<SamIndexChunk>> chrBlockStats;

    for (uint32_t lineNo = 0; lineNo < lineNum; ++lineNo) {
        const uint16_t flag = flags[lineNo];
        const uint16_t chrIndex = chrs[lineNo];
        const uint32_t mapPos = positions[lineNo];
        if ((flag & 0x04) == 0 && chrIndex != 0xFFFF && chrIndex != 0xFFFE) {
            SortKey currentKey = {chrIndex, mapPos};
            if (currentKey < lastKey) {
                LOG_ERROR("BAM block %ld is not sorted by chrIndex and mapPos: line %u "
                          "(chr=%u,pos=%u) < line %u-1 (chr=%u,pos=%u)",
                          (long)inBlockPtr->getBlockId(), lineNo, chrIndex, mapPos,
                          lineNo, lastKey.chrIndex, lastKey.mapPos);
                return -1;
            }
            if (lineNo < 2) {
                sortKeys.push_back(currentKey);
            }
            lastKey = currentKey;

            const uint32_t span = (lineNo < refSpans.size()) ? refSpans[lineNo] : 0;
            const int64_t refEnd = haveCigar
                ? (int64_t)mapPos + (span > 0 ? (int64_t)span - 1 : 0)
                : -1;
            addSamIndexRecord(chrBlockStats[chrIndex], mapPos, refEnd);
        }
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
                                                inBlockPtr->getBlockId(), 0,
                                                chunk.maxRefEnd);
        }
    }
    return 0;
}

int32_t IndexActuator::decodeBamAndBuildIndex(const Json::Value& bamMeta)
{
    const uint32_t nRec = bamMeta["records"].asUInt();
    if (nRec == 0) {
        return 0;
    }
    const Json::Value& streams = bamMeta["streams"];
    if (!streams.isArray()) {
        LOG_ERROR("Index: BAM block %ld has no stream list", (long)inBlockPtr->getBlockId());
        return -1;
    }

    const uint8_t* dataBase = inBlockPtr->getBuffer();
    size_t baseLen = (size_t)inBlockPtr->getDataLen();
    size_t off = 0;
    std::vector<uint16_t> flags(nRec, 0);
    std::vector<int32_t> refIds(nRec, -1);
    std::vector<uint16_t> chrs(nRec, 0xFFFF);
    std::vector<uint32_t> positions(nRec, 0);
    std::vector<uint32_t> refSpans(nRec, 0);
    std::vector<uint8_t> cigarNraw, cigarRaw;
    bool haveFlag = false, haveChr = false, havePos = false;
    bool haveCigarN = false, haveCigarRaw = false, haveCigar = false;

    for (Json::ArrayIndex si = 0; si < streams.size(); ++si) {
        const Json::Value& sm = streams[si];
        const std::string name = sm["name"].asString();
        const uint32_t dst = sm["dstlen"].asUInt();
        const uint32_t src = sm["srclen"].asUInt();
        if (name == "PNEXT" && sm["mode"].asString() == "pnext_qname_rebuild") {
            continue;
        }
        if (dst == 0) {
            continue;
        }
        if (off + dst > baseLen) {
            LOG_ERROR("Index: BAM block %ld stream %s overruns block data",
                      (long)inBlockPtr->getBlockId(), name.c_str());
            return -1;
        }
        const uint8_t* payload = dataBase + off;
        off += dst;
        if (name == "CIGAR" && sm.isMember("mode") && sm["mode"].asString() == "cigar-text") {
            const std::string magic = sm["coder"]["magic"].asString();
            std::shared_ptr<coder_io> io = std::make_shared<coder_io>((uint8_t*)payload, (int32_t)dst);
            io->meta = sm["coder"];
            io->meta["coder"] = sm["coder"];
            io->meta["dstlen"] = (Json::Value::UInt)dst;
            FieldDecoderArgs args;
            if (sm["coder"].isMember("level")) {
                args.level = sm["coder"]["level"].asInt();
            }
            std::shared_ptr<coder> dec = CoderFactory::makeFieldDecoder(magic, io.get(), args);
            if (dec == nullptr) {
                LOG_ERROR("Index: BAM CIGAR has no decoder for %s", magic.c_str());
                return -1;
            }
            const uint32_t cap = std::max<uint32_t>(1024, src + 1);
            std::vector<uint8_t> line(cap);
            for (uint32_t r = 0; r < nRec; ++r) {
                const int32_t n = dec->decode_line(line.data(), cap, '\t', false);
                if (n <= 0) {
                    LOG_ERROR("Index: BAM CIGAR text decode failed at record %u", r);
                    return -1;
                }
                const uint8_t* cp = line.data();
                const uint8_t* ce = line.data() + n;
                if (cp < ce && *cp == '*') {
                    continue;
                }
                uint64_t num = 0;
                bool inNum = false;
                while (cp < ce && *cp != '\t' && *cp != '\n') {
                    const uint8_t ch = *cp++;
                    if (ch >= '0' && ch <= '9') {
                        num = num * 10 + (uint64_t)(ch - '0');
                        inNum = true;
                        continue;
                    }
                    if (!inNum) {
                        LOG_ERROR("Index: BAM CIGAR text bad op at record %u", r);
                        return -1;
                    }
                    if (ch == 'M' || ch == 'D' || ch == 'N' || ch == '=' || ch == 'X') {
                        refSpans[r] += (uint32_t)num;
                    } else if (ch != 'I' && ch != 'S' && ch != 'H' && ch != 'P') {
                        LOG_ERROR("Index: BAM CIGAR text unknown op '%c' at record %u", ch, r);
                        return -1;
                    }
                    num = 0;
                    inNum = false;
                }
                if (inNum) {
                    LOG_ERROR("Index: BAM CIGAR text truncated at record %u", r);
                    return -1;
                }
            }
            haveCigar = true;
            continue;
        }
        if (name != "FLAG" && name != "RNAME" && name != "POS" &&
            name != "CIGAR_N" && name != "CIGAR") {
            continue;
        }
        std::vector<uint8_t> raw;
        if (decodeBamColumn(sm, name, payload, dst, src, raw) != 0) {
            return -1;
        }
        if (name == "CIGAR_N") {
            cigarNraw.swap(raw);
            haveCigarN = true;
            continue;
        }
        if (name == "CIGAR") {
            cigarRaw.swap(raw);
            haveCigarRaw = true;
            continue;
        }
        if (name == "FLAG") {
            const std::string mode = sm.isMember("mode") ? sm["mode"].asString() : "";
            if (mode == "dictpack") {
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
                    if (bits < width) {
                        LOG_ERROR("Index: BAM FLAG dictpack stream truncated");
                        return -1;
                    }
                    const uint32_t id = acc & mask;
                    acc >>= width;
                    bits -= width;
                    flags[r] = (id < tab.size()) ? (uint16_t)tab[id].asUInt() : 0;
                }
            } else {
                if (raw.size() < (size_t)nRec * 2) {
                    LOG_ERROR("Index: BAM FLAG u16 stream truncated");
                    return -1;
                }
                for (uint32_t r = 0; r < nRec; ++r) {
                    flags[r] = (uint16_t)(raw[r * 2] | (raw[r * 2 + 1] << 8));
                }
            }
            haveFlag = true;
        } else if (name == "RNAME") {
            const uint8_t* p = raw.data();
            const uint8_t* end = raw.data() + raw.size();
            int64_t prev = 0;
            for (uint32_t r = 0; r < nRec; ++r) {
                bool ok = false;
                prev += readIndexSvarint(p, end, ok);
                if (!ok) {
                    LOG_ERROR("Index: BAM RNAME varint stream truncated");
                    return -1;
                }
                refIds[r] = (int32_t)prev;
                chrs[r] = (prev < 0) ? 0xFFFF : (uint16_t)prev;
            }
            haveChr = true;
        } else if (name == "POS") {
            const uint8_t* p = raw.data();
            const uint8_t* end = raw.data() + raw.size();
            int64_t prev = 0;
            int32_t prevRef = -1;
            for (uint32_t r = 0; r < nRec; ++r) {
                if (refIds[r] != prevRef) {
                    prev = 0;
                    prevRef = refIds[r];
                }
                uint64_t d = 0;
                if (!readIndexVarint(p, end, d)) {
                    LOG_ERROR("Index: BAM POS varint stream truncated");
                    return -1;
                }
                prev += (int64_t)d;
                positions[r] = (uint32_t)prev;
            }
            havePos = true;
        }
    }

    if (!haveFlag || !haveChr || !havePos) {
        LOG_ERROR("Index: BAM block %ld missing FLAG/RNAME/POS streams",
                  (long)inBlockPtr->getBlockId());
        return -1;
    }
    if (!haveCigar && haveCigarN && haveCigarRaw) {
        const uint8_t* np = cigarNraw.data();
        const uint8_t* ne = cigarNraw.data() + cigarNraw.size();
        const uint8_t* op = cigarRaw.data();
        const uint8_t* oe = cigarRaw.data() + cigarRaw.size();
        bool ok = true;
        for (uint32_t r = 0; r < nRec && ok; ++r) {
            uint64_t nops = 0;
            if (!readIndexVarint(np, ne, nops)) {
                ok = false;
                break;
            }
            uint32_t span = 0;
            for (uint64_t k = 0; k < nops; ++k) {
                uint64_t v = 0;
                if (!readIndexVarint(op, oe, v)) {
                    ok = false;
                    break;
                }
                const uint32_t code = (uint32_t)(v & 0xfu);
                const uint32_t len = (uint32_t)(v >> 4);
                if (code == 0 || code == 2 || code == 3 || code == 7 || code == 8) {
                    span += len;
                }
            }
            if (!ok) {
                break;
            }
            refSpans[r] = span;
        }
        if (!ok) {
            LOG_ERROR("Index: BAM CIGAR varint stream truncated in block %ld",
                      (long)inBlockPtr->getBlockId());
            return -1;
        }
        haveCigar = true;
    }
    return buildIndexFromArrays(flags, chrs, positions, refSpans, haveCigar);
}

int32_t IndexActuator::decodeBamBinaryAndBuildIndex(const Json::Value& streamsMeta)
{
    const uint32_t src = streamsMeta["srclen"].asUInt();
    const uint32_t dst = streamsMeta["dstlen"].asUInt();
    if ((uint32_t)inBlockPtr->getDataLen() != dst) {
        LOG_ERROR("Index: BAM binary block %ld length %ld != dstlen %u",
                  (long)inBlockPtr->getBlockId(), (long)inBlockPtr->getDataLen(), dst);
        return -1;
    }
    if (src == 0) {
        return 0;
    }
    const std::string magic = streamsMeta["coder"]["magic"].asString();
    std::vector<uint8_t> raw(src);
    coder_io io(inBlockPtr->getBuffer(), (int32_t)dst);
    int32_t got = -1;
    if (magic == "coder_bwt_cm") {
        coder_bwt_cm dec(&io);
        got = dec.decode_line(raw.data(), src, UINT8_MAX, false);
    } else if (magic == "coder_fc") {
        io.meta = streamsMeta;
        coder_fc dec(&io);
        got = dec.decode_line(raw.data(), src, UINT8_MAX, false);
    } else {
        LOG_ERROR("Index: unsupported BAM binary coder %s", magic.c_str());
        return -1;
    }
    if (got < 0 || (uint32_t)got != src) {
        LOG_ERROR("Index: BAM binary block %ld decode failed (got %d of %u)",
                  (long)inBlockPtr->getBlockId(), got, src);
        return -1;
    }
    return buildBamIndexFromRawRecords(raw.data(), raw.size(),
                                       (uint32_t)inBlockPtr->getBlockId(), pbgzEngine);
}

int32_t IndexActuator::process() {
    if (outBlockPtr == nullptr) {
        return -1;
    }

    sortKeys.clear();
    return 0;
}
