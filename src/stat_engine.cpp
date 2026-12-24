/*
 * stat_engine.cpp - per-data-series and per-block statistics through PbgzEngine.
 */
#include "stat_engine.h"

#include <algorithm>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <vector>

#include "block_wrapper.h"
#include "coder/coder_json.h"
#include "io_block.h"
#include "io_wrapper.h"
#include "pbgz_file_wrapper.h"
#include "utils/memory_util.h"

namespace {

std::string coderName(const Json::Value& value)
{
    if (!value.isObject() || !value.isMember("magic")) {
        return std::string();
    }
    return value["magic"].asString();
}

void collectCoders(const Json::Value& value, std::set<std::string>& out)
{
    if (value.isArray()) {
        for (const auto& item : value) {
            collectCoders(item, out);
        }
        return;
    }
    if (!value.isObject()) {
        return;
    }
    if (value.isMember("coder")) {
        const std::string name = coderName(value["coder"]);
        if (!name.empty()) {
            out.insert(name);
        }
    }
    for (auto it = value.begin(); it != value.end(); ++it) {
        if (it.name() == "coder") {
            continue;
        }
        if (it->isObject() || it->isArray()) {
            collectCoders(*it, out);
        }
    }
}

uint64_t jsonUInt(const Json::Value& value, const char* key)
{
    return value.isMember(key) ? value[key].asUInt64() : 0;
}

uint64_t streamSrcBytes(const Json::Value& streams)
{
    uint64_t total = 0;
    if (streams.isArray()) {
        for (const auto& stream : streams) {
            total += jsonUInt(stream, "srclen");
        }
    }
    return total;
}

uint64_t blockSrcBytes(const Json::Value& meta)
{
    static const char* keys[] = {
        "header", "sam", "bam", "id", "base", "quality", "comment",
    };
    uint64_t total = 0;
    for (const char* key : keys) {
        if (!meta.isMember(key) || !meta[key].isObject()) {
            continue;
        }
        const Json::Value& part = meta[key];
        if (part.isMember("totalsrclen")) {
            total += jsonUInt(part, "totalsrclen");
        } else if (part.isMember("srclen")) {
            total += jsonUInt(part, "srclen");
        } else if (part.isMember("streams")) {
            total += streamSrcBytes(part["streams"]);
        }
    }
    return total;
}

uint64_t blockRecordCount(const Json::Value& meta)
{
    if (meta.isMember("sam") && meta["sam"].isObject()) {
        return jsonUInt(meta["sam"], "lines");
    }
    if (meta.isMember("bam") && meta["bam"].isObject()) {
        return jsonUInt(meta["bam"], "records");
    }
    if (meta.isMember("header") && meta["header"].isObject()) {
        return jsonUInt(meta["header"], "lines");
    }
    if (meta.isMember("idlines")) {
        return meta["idlines"].asUInt64();
    }
    if (meta.isMember("lines")) {
        return meta["lines"].asUInt64();
    }
    return 0;
}

uint64_t dataRecordCount(const Json::Value& meta)
{
    if (meta.isMember("sam") && meta["sam"].isObject()) {
        return jsonUInt(meta["sam"], "lines");
    }
    if (meta.isMember("bam") && meta["bam"].isObject()) {
        return jsonUInt(meta["bam"], "records");
    }
    if (meta.isMember("idlines")) {
        return meta["idlines"].asUInt64();
    }
    if (meta.isMember("lines")) {
        return meta["lines"].asUInt64();
    }
    return 0;
}

std::string blockTypeName(const Json::Value& meta)
{
    std::string type = meta.isMember("blocktype") ? meta["blocktype"].asString() : "";
    if (meta.isMember("header") && !meta.isMember("sam") && !meta.isMember("bam")) {
        return "header";
    }
    if (type.empty()) {
        return "unknown";
    }
    return type;
}

std::string blockTypeLabel(BlockType type)
{
    switch (type) {
    case SAM:
    case SAM_GZIP:
        return "sam";
    case BAM:
        return "bam";
    case FASTQ_GEN2:
    case FASTQ_GEN2_GZIP:
        return "fastq_gen2";
    case FASTQ_GEN3:
    case FASTQ_GEN3_GZIP:
        return "fastq_gen3";
    case BINARY:
    case BINARY_GZIP:
        return "binary";
    case REFERENCE:
        return "refe_gene";
    case REFERENCE_INDEX:
        return "refe_gene_index";
    case QUAL_PRIOR:
        return "qual_prior";
    default:
        return "unknown";
    }
}

const char* samFieldName(int field)
{
    static const char* names[] = {
        "QNAME", "FLAG", "RNAME", "POS", "MAPQ", "CIGAR",
        "RNEXT", "PNEXT", "TLEN", "SEQ", "QUAL", "OPT",
    };
    if (field >= 0 && field <= 11) {
        return names[field];
    }
    return "field";
}

std::string upperKey(const std::string& key)
{
    std::string out = key;
    for (char& ch : out) {
        if (ch >= 'a' && ch <= 'z') {
            ch = (char)(ch - 'a' + 'A');
        }
    }
    return out;
}

void printStreamRows(FILE* out, const Json::Value& value, const std::string& prefix,
                     bool& any, bool parentHasCoder)
{
    if (!value.isObject()) {
        return;
    }

    if (!parentHasCoder && value.isMember("coder") && value["coder"].isObject()) {
        const std::string name = coderName(value["coder"]);
        if (!name.empty()) {
            std::fprintf(out, "      %-28s %10" PRIu64 " %10" PRIu64 "  %-22s %s\n",
                         prefix.c_str(), jsonUInt(value, "srclen"),
                         jsonUInt(value, "dstlen"), name.c_str(),
                         value.isMember("mode") ? value["mode"].asString().c_str() : "");
            any = true;
        }
    }

    if (!value.isMember("streams") || !value["streams"].isArray()) {
        return;
    }
    for (const auto& stream : value["streams"]) {
        if (!stream.isObject()) {
            continue;
        }
        std::string name = prefix;
        if (stream.isMember("name")) {
            name += ".";
            name += stream["name"].asString();
        } else if (stream.isMember("field")) {
            name += ".";
            name += samFieldName(stream["field"].asInt());
        } else if (stream.isMember("mode")) {
            name += ".";
            name += stream["mode"].asString();
        }
        const std::string coder = stream.isMember("coder") ? coderName(stream["coder"]) : "";
        if (!(jsonUInt(stream, "srclen") == 0 && jsonUInt(stream, "dstlen") == 0 &&
              coder.empty())) {
            std::fprintf(out, "      %-28s %10" PRIu64 " %10" PRIu64 "  %-22s %s\n",
                         name.c_str(), jsonUInt(stream, "srclen"),
                         jsonUInt(stream, "dstlen"), coder.c_str(),
                         stream.isMember("mode") ? stream["mode"].asString().c_str() : "");
            any = true;
        }
        printStreamRows(out, stream, name, any, true);
    }
}

void printBlockDetails(FILE* out, const Json::Value& meta)
{
    static const char* keys[] = {
        "header", "sam", "bam", "id", "base", "quality", "comment",
    };
    bool any = false;
    for (const char* key : keys) {
        if (meta.isMember(key) && meta[key].isObject()) {
            printStreamRows(out, meta[key], key, any, false);
        }
    }
    if (!any) {
        std::fprintf(out, "      (no per-stream metadata)\n");
    }
}

double percent(uint64_t part, uint64_t whole)
{
    return whole == 0 ? 0.0 : (double)part * 100.0 / (double)whole;
}

Json::Value decodeMeta(RoughIOBlock* blockPtr)
{
    Json::Value meta;
    if (blockPtr != nullptr && blockPtr->getMetaLen() > 0 &&
        blockPtr->getMetaBuffer() != nullptr) {
        coder_json coderMetaDecoder;
        coderMetaDecoder.decoder(blockPtr->getMetaBuffer(), blockPtr->getMetaLen(), meta);
    }
    return meta;
}

}  // namespace

BlockReader* StatEngine::createBlockReader()
{
    PbgzBlockReader* reader = MemoryUtil::safeNewClass<PbgzBlockReader>(ioReader);
    if (reader == nullptr) {
        return nullptr;
    }
    if (reader->init() != 0) {
        MemoryUtil::safeDeleteClass(reader);
        return nullptr;
    }
    activeReader_ = reader;
    return reader;
}

BlockWriter* StatEngine::createBlockWriter()
{
    return nullptr;
}

Actuator* StatEngine::createActuator(RoughIOBlock* /*inBlockPtr*/, RoughIOBlock* /*outBlockPtr*/)
{
    return nullptr;
}

void StatEngine::releaseBlockReader(BlockReader*& blockReader)
{
    if (blockReader == activeReader_) {
        activeReader_ = nullptr;
    }
    MemoryUtil::safeDeleteClass(blockReader);
}

void StatEngine::releaseBlockWriter(BlockWriter*& blockWriter)
{
    blockWriter = nullptr;
}

int32_t StatEngine::startWriteTask()
{
    return 0;
}

int32_t StatEngine::startWorkTask()
{
    return 0;
}

void StatEngine::printHeader(PbgzBlockReader* reader)
{
    if (headerPrinted_ || reader == nullptr) {
        return;
    }
    headerPrinted_ = true;

    const Json::Value& base = reader->getBaseFileMeta().getMetaData();
    const std::string writer = base.isMember("writer") ? base["writer"].asString() : "";
    const uint64_t blockSize = base.isMember("block_size") ? base["block_size"].asUInt64() : 0;
    std::string srcType = "unknown";
    if (base.isMember("srcFileType")) {
        srcType = BlockUtil::getBlockTypeName((BlockType)base["srcFileType"].asUInt());
    }
    uint64_t fileSize = 0;
    if (SeekableReader* seekable = dynamic_cast<SeekableReader*>(ioReader)) {
        fileSize = seekable->getFileSize();
    }

    std::fprintf(out_, "file      : %s\n", parameter.inputFile.c_str());
    std::fprintf(out_, "version   : %s\n", reader->getFileHeader().getVersionStr().c_str());
    std::fprintf(out_, "writer    : %s\n", writer.c_str());
    std::fprintf(out_, "block_size: %" PRIu64 "\n", blockSize);
    std::fprintf(out_, "src_type  : %s\n", srcType.c_str());
    std::fprintf(out_, "file_size : %" PRIu64 "\n", fileSize);
    std::fprintf(out_, "\n");
    std::fprintf(out_, " pkg  block  type            records        src        dst       meta      block  dst/src%%  coders\n");
}

void StatEngine::printBlock(PbgzBlockReader* reader, RoughIOBlock* blockPtr)
{
    if (reader == nullptr || blockPtr == nullptr) {
        return;
    }
    printHeader(reader);

    const uint64_t start = reader->getCurrentBlockStart();
    uint64_t end = start;
    if (SeekableReader* seekable = dynamic_cast<SeekableReader*>(ioReader)) {
        end = seekable->getCurrentPos();
    }
    const uint64_t totalBytes = (end >= start) ? (end - start) : 0;
    const uint64_t dataLen = blockPtr->getDataLen();
    const uint64_t metaBytes = (totalBytes >= dataLen + 28)
                                   ? totalBytes - dataLen - 28
                                   : 0;

    const Json::Value meta = decodeMeta(blockPtr);

    std::string type = blockTypeName(meta);
    if (type == "unknown") {
        type = blockTypeLabel(blockPtr->getBlockType());
    }
    const uint64_t records = blockRecordCount(meta);
    const uint64_t srcBytes = blockSrcBytes(meta);

    std::set<std::string> coders;
    collectCoders(meta, coders);
    std::string coderList;
    for (const auto& coder : coders) {
        if (!coderList.empty()) {
            coderList += ",";
        }
        coderList += coder;
    }
    if (coderList.empty()) {
        coderList = "-";
    }

    std::fprintf(out_, "%4d %6" PRId64 "  %-15s %7" PRIu64 " %10" PRIu64
                         " %10" PRIu64 " %10" PRIu64 " %10" PRIu64 " %8.2f  %s\n",
                 reader->getCurrentFileIndex(), (int64_t)blockPtr->getBlockId(),
                 type.c_str(), records, srcBytes, dataLen, metaBytes, totalBytes,
                 percent(dataLen, srcBytes), coderList.c_str());
    if (parameter.verbose) {
        printBlockDetails(out_, meta);
    }

    totalSrc_ += srcBytes;
    totalDst_ += dataLen;
    totalMeta_ += metaBytes;
    totalBlock_ += totalBytes;
    records_ += dataRecordCount(meta);
    if (reader->getCurrentFileIndex() + 1 > packages_) {
        packages_ = reader->getCurrentFileIndex() + 1;
    }
    ++blocks_;
}

void StatEngine::addSeries(const std::string& key, uint64_t usize, uint64_t csize,
                           const std::string& method, const std::string& samField)
{
    SeriesStat& series = series_[key];
    series.usize += usize;
    series.csize += csize;
    if (!samField.empty()) {
        series.samField = samField;
    }
    const std::string name = method.empty() ? "-" : method;
    auto& value = series.methods[name];
    value.first += usize;
    value.second += csize;

    totalSrc_ += usize;
    totalDst_ += csize;
}

void StatEngine::collectStream(const Json::Value& value, const std::string& key,
                               const std::string& samField,
                               const std::string& inheritedMethod)
{
    if (!value.isObject()) {
        return;
    }

    uint64_t usize = jsonUInt(value, "totalsrclen");
    if (usize == 0) {
        usize = jsonUInt(value, "srclen");
    }
    uint64_t csize = jsonUInt(value, "totaldstlen");
    if (csize == 0) {
        csize = jsonUInt(value, "dstlen");
    }
    std::string method = coderName(value["coder"]);
    if (method.empty()) {
        std::set<std::string> nestedMethods;
        collectCoders(value, nestedMethods);
        for (const auto& nested : nestedMethods) {
            if (!method.empty()) {
                method += ",";
            }
            method += nested;
        }
        if (method.empty()) {
            method = inheritedMethod;
        }
    }

    if (usize > 0 || csize > 0) {
        addSeries(key, usize, csize, method, samField);
        return;
    }

    if (!value.isMember("streams") || !value["streams"].isArray()) {
        return;
    }
    for (const auto& stream : value["streams"]) {
        if (!stream.isObject()) {
            continue;
        }
        std::string childKey = key;
        std::string childField = samField;
        if (stream.isMember("name")) {
            childKey = stream["name"].asString();
            childField = childKey;
        } else if (stream.isMember("field")) {
            childField = samFieldName(stream["field"].asInt());
            childKey = childField;
        }
        collectStream(stream, childKey, childField, method);
    }
}

void StatEngine::collectSeries(const Json::Value& meta)
{
    static const char* handled[] = {
        "header", "sam", "bam", "id", "base", "quality", "comment",
    };

    if (meta.isMember("header")) {
        collectStream(meta["header"], "CORE", "");
    }
    if (meta.isMember("sam") && meta["sam"].isObject()) {
        const Json::Value& sam = meta["sam"];
        if (sam.isMember("streams") && sam["streams"].isArray()) {
            for (const auto& stream : sam["streams"]) {
                if (!stream.isObject()) {
                    continue;
                }
                std::string key = "SAM";
                std::string field;
                if (stream.isMember("field")) {
                    field = samFieldName(stream["field"].asInt());
                    key = field;
                } else if (stream.isMember("name")) {
                    key = stream["name"].asString();
                    field = key;
                }
                collectStream(stream, key, field, "");
            }
        } else {
            collectStream(sam, "SAM", "");
        }
    }
    if (meta.isMember("bam")) {
        collectStream(meta["bam"], "BAM", "");
    }
    for (const char* key : {"id", "base", "quality", "comment"}) {
        if (meta.isMember(key)) {
            collectStream(meta[key], upperKey(key), upperKey(key));
        }
    }
    for (auto it = meta.begin(); it != meta.end(); ++it) {
        const std::string name = it.name();
        bool skip = false;
        for (const char* key : handled) {
            if (name == key) {
                skip = true;
                break;
            }
        }
        if (skip || !it->isObject()) {
            continue;
        }
        collectStream(*it, upperKey(name), upperKey(name));
    }

    records_ += dataRecordCount(meta);
}

void StatEngine::printAggregate()
{
    std::fprintf(out_, "#   Content_ID  Uncomp.size    Comp.size   Ratio Method               Data_series   SAM_FIELD\n");

    std::vector<const std::pair<const std::string, SeriesStat>*> rows;
    rows.reserve(series_.size());
    for (const auto& item : series_) {
        rows.push_back(&item);
    }
    std::sort(rows.begin(), rows.end(),
              [](const auto* a, const auto* b) {
                  if (a->first == "CORE") return true;
                  if (b->first == "CORE") return false;
                  return a->first < b->first;
              });

    for (const auto* row : rows) {
        const std::string& key = row->first;
        const SeriesStat& series = row->second;
        if (parameter.verbose) {
            for (const auto& method : series.methods) {
                const double ratio = percent(method.second.second, method.second.first);
                std::fprintf(out_, "BLOCK %8s %12" PRIu64 " %12" PRIu64 " ",
                             key.c_str(), method.second.first, method.second.second);
                if (ratio > 999.0) {
                    std::fprintf(out_, "  >999%% %-20s", method.first.c_str());
                } else {
                    std::fprintf(out_, "%7.2f%% %-20s", ratio, method.first.c_str());
                }
                std::fprintf(out_, " %-12s %s\n", key.c_str(),
                             series.samField.c_str());
            }
        } else {
            std::string methods;
            for (const auto& method : series.methods) {
                if (!methods.empty()) {
                    methods += ",";
                }
                methods += method.first;
            }
            if (methods.empty()) {
                methods = "-";
            }
            const double ratio = percent(series.csize, series.usize);
            std::fprintf(out_, "BLOCK %8s %12" PRIu64 " %12" PRIu64 " ",
                         key.c_str(), series.usize, series.csize);
            if (ratio > 999.0) {
                std::fprintf(out_, "  >999%% %-20s", methods.c_str());
            } else {
                std::fprintf(out_, "%7.2f%% %-20s", ratio, methods.c_str());
            }
            std::fprintf(out_, " %-12s %s\n", key.c_str(),
                         series.samField.c_str());
        }
    }
}

void StatEngine::printSummary()
{
    uint64_t fileSize = 0;
    if (SeekableReader* seekable = dynamic_cast<SeekableReader*>(ioReader)) {
        fileSize = seekable->getFileSize();
    }
    const uint64_t overhead = fileSize >= totalDst_ ? fileSize - totalDst_ : 0;

    std::fprintf(out_, "\n");
    std::fprintf(out_, "Number of packages  %18d\n", packages_);
    std::fprintf(out_, "Number of blocks    %18" PRIu64 "\n", blocks_);
    std::fprintf(out_, "Number of records   %18" PRIu64 "\n", records_);
    std::fprintf(out_, "Total file size     %18" PRIu64 "\n", fileSize);
    std::fprintf(out_, "Format overhead size %17" PRIu64 "\n", overhead);
}

PbgzEngine::BlockIntake StatEngine::intakeBlock(BlockReader* blockReader, RoughIOBlock* blockPtr)
{
    auto* reader = dynamic_cast<PbgzBlockReader*>(blockReader);
    if (reader == nullptr) {
        return BlockIntake::ABORT;
    }
    if (parameter.statBlocks) {
        printBlock(reader, blockPtr);
    } else {
        const Json::Value meta = decodeMeta(blockPtr);
        collectSeries(meta);
        if (reader->getCurrentFileIndex() + 1 > packages_) {
            packages_ = reader->getCurrentFileIndex() + 1;
        }
        ++blocks_;
    }
    return BlockIntake::SKIP;
}

bool StatEngine::offerAuxBlock(RoughIOBlock* blockPtr, int64_t /*packageIndex*/)
{
    auto* reader = dynamic_cast<PbgzBlockReader*>(activeReader_);
    if (reader == nullptr) {
        return false;
    }
    if (parameter.statBlocks) {
        printBlock(reader, blockPtr);
    } else {
        const Json::Value meta = decodeMeta(blockPtr);
        collectSeries(meta);
        if (reader->getCurrentFileIndex() + 1 > packages_) {
            packages_ = reader->getCurrentFileIndex() + 1;
        }
        ++blocks_;
    }
    return true;
}

int32_t StatEngine::startEnginePostProc()
{
    if (!parameter.statBlocks) {
        printAggregate();
    }
    printSummary();
    return 0;
}
