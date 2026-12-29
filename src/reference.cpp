/*
 * reference.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include <algorithm>   /* std::sort */
#include <atomic>
#include <cerrno>
#include <cstring>
#include <cstdio>      /* rename/remove */
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <new>
#include <sstream>
#include <sys/stat.h>  /* stat/chmod */
#include <fcntl.h>     /* open */
#include <unistd.h>    /* getpid */
#include "profile_stats.h"
#include <utility>

#include "spinlock/spinlock-pthread.h"
#include "city.h"
#include "utils/md5_util.h"
#include "reference.h"
#include "pbgz_errno.h"
#include "log/logger.h"
#include "io_wrapper.h"
#include "pbgz_file.h"
#include "utils/memory_util.h"
#include "coder_json.h"
#include "utils/path_util.h"
#include "pbgz_manager.h"
#include "actg.h"
#include "hardware.h"

namespace {

/* Stream a FASTA from an IOReader without holding the whole reference in memory.
   Sequence lines are delivered as contiguous base runs after CR/LF removal; raw
   chunks include headers/newlines so callers can compute the FASTA checksum. */
template <typename HeaderFn, typename SequenceFn, typename RawFn>
bool parseFastaChunks(IOReader* reader, HeaderFn onHeader, SequenceFn onSequence,
                      RawFn onRaw) {
    if (reader == nullptr) {
        return false;
    }
    std::vector<uint8_t> readBuf(4u << 20);
    bool atLineStart = true;
    bool inHeader = false;
    bool headerNameDone = false;
    std::string headerName;
    for (;;) {
        const size_t nread = reader->readIO(readBuf.data(), readBuf.size());
        if (nread == (size_t)-1) {
            return false;
        }
        if (nread == 0) {
            break;
        }
        if (!onRaw(readBuf.data(), nread)) {
            return false;
        }
        const uint8_t* p = readBuf.data();
        size_t i = 0;
        while (i < nread) {
            if (inHeader) {
                while (i < nread) {
                    const uint8_t c = p[i++];
                    if (c == '\n') {
                        if (!onHeader(headerName)) return false;
                        inHeader = false;
                        atLineStart = true;
                        break;
                    }
                    if (!headerNameDone) {
                        if (c == ' ' || c == '\t' || c == '\r') {
                            headerNameDone = true;
                        } else {
                            headerName.push_back((char)c);
                        }
                    }
                }
                continue;
            }
            if (atLineStart) {
                if (p[i] == '\n') { ++i; atLineStart = true; continue; }
                if (p[i] == '\r') { ++i; continue; }
                if (p[i] == '>') {
                    ++i;
                    inHeader = true;
                    headerNameDone = false;
                    headerName.clear();
                    continue;
                }
                atLineStart = false;
            }
            const void* nl = memchr(p + i, '\n', nread - i);
            const size_t lineSpan = nl ? (size_t)((const uint8_t*)nl - (p + i)) : (nread - i);
            const size_t lineEnd = i + lineSpan;
            if (memchr(p + i, '\r', lineSpan) == nullptr) {
                if (lineEnd > i && !onSequence(p + i, lineSpan)) return false;
            } else {
                size_t start = i;
                for (size_t k = i; k < lineEnd; ++k) {
                    if (p[k] == '\r') {
                        if (k > start && !onSequence(p + start, k - start)) return false;
                        start = k + 1;
                    }
                }
                if (lineEnd > start && !onSequence(p + start, lineEnd - start)) return false;
            }
            if (nl != nullptr) {
                i = lineEnd + 1;
                atLineStart = true;
            } else {
                i = nread;
            }
        }
    }
    if (inHeader && !onHeader(headerName)) {
        return false;
    }
    return true;
}

struct FaiRecord {
    std::string name;
    uint64_t length = 0;
    uint64_t offset = 0;
    uint64_t lineBases = 0;
    uint64_t lineBytes = 0;
};

static bool parseFaiU64(const std::string& token, uint64_t& value)
{
    if (token.empty() || token[0] == '-') {
        return false;
    }
    errno = 0;
    char* end = nullptr;
    const unsigned long long v = std::strtoull(token.c_str(), &end, 10);
    if (errno == ERANGE || end == token.c_str() || end == nullptr || *end != '\0') {
        return false;
    }
    value = (uint64_t)v;
    return true;
}

/* Parse a samtools/htslib .fai: name, sequence length (bases), byte offset to the
   first base, bases per line, bytes per line (line ending included).  The offset is
   an absolute uncompressed FASTA offset even for BGZF references, so random access
   goes through bgzf_useek() with the .gzi index loaded. */
static bool parseFaiFile(const std::string& path, std::vector<FaiRecord>& records,
                         std::string& why)
{
    records.clear();
    std::ifstream in(path);
    if (!in.is_open()) {
        why = "cannot be opened";
        return false;
    }
    std::string line;
    size_t lineNo = 0;
    while (std::getline(in, line)) {
        ++lineNo;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        std::istringstream iss(line);
        std::string name;
        std::string tokLen, tokOff, tokLineBases, tokLineBytes;
        if (!(iss >> name >> tokLen >> tokOff >> tokLineBases >> tokLineBytes)) {
            why = "line " + std::to_string(lineNo) + " has fewer than 5 columns";
            return false;
        }
        FaiRecord rec;
        rec.name = name;
        if (!parseFaiU64(tokLen, rec.length) ||
            !parseFaiU64(tokOff, rec.offset) ||
            !parseFaiU64(tokLineBases, rec.lineBases) ||
            !parseFaiU64(tokLineBytes, rec.lineBytes)) {
            why = "line " + std::to_string(lineNo) + " has an invalid number";
            return false;
        }
        if (rec.length > 0) {
            if (rec.lineBases == 0 || rec.lineBytes == 0 || rec.lineBytes < rec.lineBases) {
                why = "line " + std::to_string(lineNo) + " has an invalid line layout";
                return false;
            }
        }
        records.push_back(std::move(rec));
    }
    if (records.empty()) {
        why = "contains no sequence entries";
        return false;
    }
    return true;
}

static std::string gziPathFromFai(const std::string& faiFile)
{
    if (PathUtil::suffixCheck(faiFile, ".fai")) {
        return faiFile.substr(0, faiFile.size() - 4);
    }
    return faiFile;
}

} // namespace

Reference::Reference(const std::string& fastaName, uint32_t threadNum, ChecksumType checksumType)
    : fastaChecksumType(checksumType) {
    // Initialize pointers to nullptr
    refGeneSquash = nullptr;
    refGeneSquashlen = 0;
    hashBucketCnt = nullptr;
    hashTableBuffer = nullptr;
    refGeneSquashMatched = nullptr;
    refGeneSquashMatchedlen = 0;

    // Set reference file path and thread count
    refGeneFile = fastaName;
    parallel = threadNum;
    guardBar = nullptr;
}

int32_t Reference::referencCheck() {
    if ((baseGroupStep & 0x3) != 0) {
        LOG_ERROR("Invalid base group step %d.", baseGroupStep);
        return pbgz::PBGZ_ERR_INTERNEL;
    }

    if (baseGroupLen != 31) {
        LOG_ERROR("Invalid base group length %d.", baseGroupLen);
        return pbgz::PBGZ_ERR_INTERNEL;
    }

    if (baseGroupLen > baseGroupStep) {
        LOG_ERROR("Reference base group length %d must be less than base group step.", baseGroupLen, baseGroupStep);
        return pbgz::PBGZ_ERR_INTERNEL;
    }

    return pbgz::PBGZ_ERR_OK;
}

Reference::SquashCacheState::~SquashCacheState() {
    if (bgzf != nullptr) {
        bgzf_close(bgzf);
        bgzf = nullptr;
    }
    if (fd >= 0) {
        close(fd);
        fd = -1;
    }
}

Reference::~Reference() {
    /* Join the background checksum pass before teardown, or its thread would outlive the object. */
    ensureFastaInfo();
    // Free allocated memory
    MemoryUtil::safeFree(refGeneSquash);
    MemoryUtil::safeFree(hashBucketCnt);
    MemoryUtil::safeFree(hashTableBuffer);
    MemoryUtil::safeFree(refGeneSquashMatched);
    MemoryUtil::safeDeleteClass(guardBar);
}

/* Index identity name: the reference basename with a trailing gzip suffix
   removed.  The index stores the decompressed squash, so an index built from
   ref.fa must serve -r ref.fa.gz too (and the other way round). */
static std::string niReferenceIdentity(const std::string& path) {
    std::string name = PathUtil::getFileName(path);
    if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) {
        name.resize(name.size() - 3);
    } else if (name.size() > 4 && name.compare(name.size() - 4, 4, ".bgz") == 0) {
        name.resize(name.size() - 4);
    } else if (name.size() > 5 && name.compare(name.size() - 5, 5, ".gzip") == 0) {
        name.resize(name.size() - 5);
    }
    return name;
}

/* Read the whole index, verify its checksum, and detach from disk. */
bool Reference::loadFromNiFile(const std::string& niFile) {
    const int64_t magicLen = (int64_t)PBGZ_FILE_MAGIC.length();
    const int64_t headerLen = magicLen + 3 + 2 + (int64_t)sizeof(int64_t);
    uint8_t* image = nullptr;

    /* An unusable index is not fatal: warn and fall back to the FASTA. */
    auto reject = [&](const std::string& why) {
        MemoryUtil::safeFree(image);
        fprintf(stderr, "warning: index %s is unusable (%s), building the index from %s instead.\n",
                niFile.c_str(), why.c_str(), refGeneFile.c_str());
        LOG_WARNING("ni file %s rejected: %s", niFile.c_str(), why.c_str());
        return false;
    };

    DefaultFileReader niReader(niFile);
    if (0 != niReader.openIO()) {
        return reject("cannot be opened");
    }

    const int64_t fileSize = niReader.getFileSize();
    if (fileSize <= headerLen) {
        niReader.closeIO();
        return reject("too short to be an index");
    }

    image = MemoryUtil::safeAlloc<uint8_t>(fileSize);
    if (image == nullptr) {
        niReader.closeIO();
        return reject("cannot be loaded into memory");
    }

    const int64_t readLen = niReader.readIO(image, fileSize);
    niReader.closeIO();
    if (readLen != fileSize) {
        return reject("is being written or was truncated while reading");
    }

    if (0 != memcmp(image, PBGZ_FILE_MAGIC.c_str(), magicLen)) {
        return reject("is not a pbgz index");
    }

    int64_t squashOff = 0;
    int64_t dataLen = 0;
    int64_t metaOff = 0;
    int64_t metaLen = 0;
    if (0 == memcmp(image + magicLen + 3, "ni2", 3)) {
        const int64_t h = magicLen + 3 + 3 + 16;
        int64_t idxLen = 0;
        memcpy(&idxLen, image + magicLen + 3 + 3, sizeof(idxLen));
        memcpy(&dataLen, image + magicLen + 3 + 3 + 8, sizeof(dataLen));
        if (fileSize <= h || idxLen < 0 || dataLen <= 0 ||
            h + idxLen + dataLen >= fileSize) {
            return reject("declares an NI v2 layout that does not fit the file");
        }
        squashOff = h + idxLen;
        metaOff = squashOff + dataLen;
        metaLen = fileSize - metaOff;
    } else if (0 == memcmp(image + magicLen + 3, "ni", 2)) {
        const int64_t h = magicLen + 3 + 2 + (int64_t)sizeof(int64_t);
        memcpy(&dataLen, image + magicLen + 3 + 2, sizeof(dataLen));
        if (dataLen <= 0 || dataLen >= fileSize - h) {
            return reject("declares a payload length that does not fit the file");
        }
        squashOff = h;
        metaOff = h + dataLen;
        metaLen = fileSize - metaOff;
    } else {
        return reject("is not a pbgz index");
    }

    Json::Value niMeta;
    try {
        coder_json cmCoder;
        cmCoder.decoder(image + metaOff, metaLen, niMeta);
    } catch (const std::exception& e) {
        return reject(std::string("carries unreadable metadata: ") + e.what());
    }

    /* The index must have been built from the reference selected by -r.  The
       squash is built from the decompressed bases, so the .gz/plain spellings of
       the same reference are interchangeable. */
    const std::string wantName = PathUtil::getFileName(refGeneFile);
    const std::string haveName = niMeta["refe_name"].asString();
    if (niReferenceIdentity(haveName) != niReferenceIdentity(wantName)) {
        return reject("was built from '" + haveName + "', not from '" + wantName + "'");
    }

    /* Old indexes have no marker: use MD5 for them. */
    ChecksumType niChecksumType = checksumTypeFromName(
        niMeta.isMember(kChecksumMethodKey) ? niMeta[kChecksumMethodKey].asString()
                                            : std::string());
    const char* niHashKey = (niChecksumType == ChecksumType::FarmHash128)
                                ? "ni_data_hash" : "ni_data_md5";
    const std::string expectHash =
        niMeta.isMember(niHashKey) ? niMeta[niHashKey].asString() : std::string();
    if (expectHash.empty()) {
        return reject("carries no payload checksum");
    }
    const std::string actualHash =
        checksumHex(niChecksumType, image + squashOff, (size_t)dataLen);
    if (expectHash != actualHash) {
        return reject("failed its own checksum, it was modified or written concurrently");
    }

    memmove(image, image + squashOff, dataLen);
    refGeneSquash = image;
    refGeneSquashlen = dataLen;
    const ChecksumType refeChecksumType = checksumTypeFromName(
        niMeta.isMember("refe_hashmethod") ? niMeta["refe_hashmethod"].asString()
                                           : std::string());
    fastaChecksumType = refeChecksumType;
    const char* fastaHashKey = (refeChecksumType == ChecksumType::FarmHash128)
                                   ? "refe_orgfile_hash" : "refe_orgfile_md5";
    fastaChecksum = niMeta.isMember(fastaHashKey) ? niMeta[fastaHashKey].asString()
                                                  : std::string();
    fastaLength = niMeta["refe_len"].asInt64();
    /* Restore the contig list written by makeref, so the reference/@SQ check in
       referenceLinesUpWithHeader() behaves exactly as for a FASTA-backed load.
       Indexes written by older pbgz have no such field: read the list from the
       reference FASTA and write it back into the index (see below). */
    refSequences.clear();
    if (niMeta.isMember("refe_seqs") && niMeta["refe_seqs"].isArray()) {
        const Json::Value& seqs = niMeta["refe_seqs"];
        refSequences.reserve(seqs.size());
        for (Json::ArrayIndex i = 0; i < seqs.size(); ++i) {
            const Json::Value& e = seqs[i];
            if (!e.isArray() || e.size() != 3) {
                continue;
            }
            refSequences.emplace_back(e[0].asString(), e[1].asUInt64(), e[2].asUInt64());
        }
    } else {
        /* Index written by an older pbgz: it carries no contig list, so read the
           names/offsets/lengths from the reference FASTA (-r) instead.  Only the
           headers and line lengths are parsed; the squash still comes from the
           index.  Then write the list back into the index so later runs do not
           touch the FASTA at all.  If the FASTA cannot be read, fall back to the
           historical behaviour (unverifiable -> accepted) with a warning. */
        if (loadSequenceSpansFromFasta()) {
            if (rewriteNiFileWithContigNames(niFile, niChecksumType, expectHash)) {
                fprintf(stderr, "Updated index %s with the contig list read from %s.\n",
                        niFile.c_str(), refGeneFile.c_str());
            } else {
                fprintf(stderr, "note: index %s carries no contig names and could not be "
                                "rewritten; the list was read from %s for this run only.\n",
                        niFile.c_str(), refGeneFile.c_str());
            }
        } else {
            fprintf(stderr, "warning: index %s carries no contig names and %s could not be read; "
                            "the reference/@SQ check is skipped for this run.\n",
                    niFile.c_str(), refGeneFile.c_str());
        }
    }
    loadedFromNi = true;

    fprintf(stderr, "Using index %s for reference %s (verified in memory).\n",
            niFile.c_str(), refGeneFile.c_str());
    return true;
}

/* NI-backed demand load: read only the header, the tail metadata (and the v2 index),
   reserve the full squash lazily, and fill 4 MB blocks with seek+read on first use.
   Blocks are never evicted, so random access reads each block at most once while
   untouched virtual pages stay uncommitted.  No mmap is required and the whole-payload
   checksum is skipped (the archive carries its own). */
bool Reference::loadFromNiFileDemand(const std::string& niFile) {
    int fd = open(niFile.c_str(), O_RDONLY);
    if (fd < 0) {
        fprintf(stderr, "warning: cannot open index %s; falling back to %s.\n",
                niFile.c_str(), refGeneFile.c_str());
        return false;
    }
    struct stat st;
    if (fstat(fd, &st) != 0 || st.st_size <= 0) {
        close(fd);
        return false;
    }
    const int64_t fileSize = (int64_t)st.st_size;
    const int64_t magicLen = (int64_t)PBGZ_FILE_MAGIC.length();
    uint8_t head[64] = {0};
    const int64_t want = std::min<int64_t>(fileSize, (int64_t)sizeof(head));
    if (pread(fd, head, (size_t)want, 0) != want ||
        memcmp(head, PBGZ_FILE_MAGIC.c_str(), magicLen) != 0) {
        close(fd);
        return false;
    }
    const bool ni2 = (want >= magicLen + 6 && memcmp(head + magicLen + 3, "ni2", 3) == 0);
    const bool ni1 = (want >= magicLen + 5 && memcmp(head + magicLen + 3, "ni", 2) == 0);
    if (!ni2 && !ni1) {
        close(fd);
        return false;
    }

    int64_t squashOff = 0, squashLen = 0, metaOff = 0, metaLen = 0;
    if (ni2) {
        int64_t idxLen = 0;
        memcpy(&idxLen, head + magicLen + 3 + 3, sizeof(idxLen));
        memcpy(&squashLen, head + magicLen + 3 + 3 + 8, sizeof(squashLen));
        const int64_t headerLen = magicLen + 3 + 3 + 16;
        if (idxLen < 0 || squashLen <= 0 || headerLen + idxLen + squashLen > fileSize) {
            close(fd);
            return false;
        }
        squashOff = headerLen + idxLen;
        metaOff = squashOff + squashLen;
        metaLen = fileSize - metaOff;
    } else {
        int64_t dataLen = 0;
        memcpy(&dataLen, head + magicLen + 3 + 2, sizeof(dataLen));
        const int64_t headerLen = magicLen + 3 + 2 + 8;
        if (dataLen <= 0 || headerLen + dataLen > fileSize) {
            close(fd);
            return false;
        }
        squashOff = headerLen;
        squashLen = dataLen;
        metaOff = headerLen + dataLen;
        metaLen = fileSize - metaOff;
    }
    if (metaLen <= 0) {
        close(fd);
        return false;
    }
    std::vector<uint8_t> meta((size_t)metaLen);
    if (pread(fd, meta.data(), (size_t)metaLen, metaOff) != metaLen) {
        close(fd);
        return false;
    }
    Json::Value niMeta;
    try {
        coder_json cmCoder;
        cmCoder.decoder(meta.data(), metaLen, niMeta);
    } catch (const std::exception&) {
        close(fd);
        return false;
    }

    const std::string wantName = PathUtil::getFileName(refGeneFile);
    const std::string haveName = niMeta["refe_name"].asString();
    if (niReferenceIdentity(haveName) != niReferenceIdentity(wantName)) {
        close(fd);
        return false;
    }

    refGeneSquash = nullptr;
    refGeneSquashlen = squashLen;
    {
        auto st = std::make_shared<SquashCacheState>();
        st->fd = fd;
        st->squashOffset = squashOff;
        st->squashLen = squashLen;
        if (!allocateLazySquash(*st)) {
            fprintf(stderr, "warning: cannot allocate %lld MB squash buffer for index %s; "
                            "falling back to %s.\n",
                    (long long)(squashLen >> 20), niFile.c_str(), refGeneFile.c_str());
            return false;
        }
        squashCacheState = st;
    }

    const ChecksumType refeChecksumType = checksumTypeFromName(
        niMeta.isMember("refe_hashmethod") ? niMeta["refe_hashmethod"].asString()
                                           : std::string());
    fastaChecksumType = refeChecksumType;
    const char* fastaHashKey = (refeChecksumType == ChecksumType::FarmHash128)
                                   ? "refe_orgfile_hash" : "refe_orgfile_md5";
    fastaChecksum = niMeta.isMember(fastaHashKey) ? niMeta[fastaHashKey].asString()
                                                  : std::string();
    fastaLength = niMeta["refe_len"].asInt64();
    refSequences.clear();
    if (niMeta.isMember("refe_seqs") && niMeta["refe_seqs"].isArray()) {
        const Json::Value& seqs = niMeta["refe_seqs"];
        refSequences.reserve(seqs.size());
        for (Json::ArrayIndex i = 0; i < seqs.size(); ++i) {
            const Json::Value& e = seqs[i];
            if (!e.isArray() || e.size() != 3) {
                continue;
            }
            refSequences.emplace_back(e[0].asString(), e[1].asUInt64(), e[2].asUInt64());
        }
    }
    loadedFromNi = true;
    fprintf(stderr, "Using index %s for reference %s (lazy full-size squash, %lld MB, %lld MB load blocks).\n",
            niFile.c_str(), refGeneFile.c_str(), (long long)(squashLen >> 20),
            (long long)((squashCacheState ? squashCacheState->blockBytes : 0) >> 20));
    return true;
}

bool Reference::resolveFaiGziPath() {
    if (!gziIndexFile.empty()) {
        return PathUtil::isFile(gziIndexFile) && PathUtil::fileReadble(gziIndexFile);
    }
    std::vector<std::string> candidates;
    if (!faiIndexFile.empty()) {
        const std::string base = gziPathFromFai(faiIndexFile);
        candidates.push_back(base + ".gzi");
        candidates.push_back(base + ".gti");
        const std::string faiDir = PathUtil::getFilePath(faiIndexFile);
        const std::string refName = PathUtil::getFileName(refGeneFile);
        candidates.push_back(faiDir + refName + ".gzi");
        candidates.push_back(faiDir + refName + ".gti");
    }
    if (!refGeneFile.empty()) {
        candidates.push_back(refGeneFile + ".gzi");
        candidates.push_back(refGeneFile + ".gti");
    }
    for (const std::string& cand : candidates) {
        if (PathUtil::isFile(cand) && PathUtil::fileReadble(cand)) {
            gziIndexFile = cand;
            return true;
        }
    }
    return false;
}

bool Reference::loadFromFaiFileDemand(const std::string& faiFile, const std::string& gziFile) {
    return loadFromFaiFile(faiFile, gziFile, true);
}

bool Reference::loadFromFaiFile(const std::string& faiFile, const std::string& gziFile, bool demand) {
    std::vector<FaiRecord> records;
    std::string why;
    if (!parseFaiFile(faiFile, records, why)) {
        LOG_ERROR("FAI index %s is unusable: %s", faiFile.c_str(), why.c_str());
        return false;
    }
    /* FAI files list contigs in FASTA order; sorting by offset keeps that order even
       for hand-edited indexes and makes the concatenated base layout deterministic. */
    std::stable_sort(records.begin(), records.end(),
                     [](const FaiRecord& a, const FaiRecord& b) { return a.offset < b.offset; });

    refSequences.clear();
    faiSequences.clear();
    uint64_t baseCount = 0;
    for (const FaiRecord& rec : records) {
        if (baseCount > std::numeric_limits<uint64_t>::max() - rec.length) {
            LOG_ERROR("FAI index %s overflows the total reference length", faiFile.c_str());
            return false;
        }
        refSequences.emplace_back(rec.name, baseCount, rec.length);
        FaiSequenceInfo info;
        info.length = rec.length;
        info.offset = rec.offset;
        info.lineBases = rec.lineBases;
        info.lineBytes = rec.lineBytes;
        faiSequences.push_back(info);
        baseCount += rec.length;
    }
    if (baseCount == 0) {
        LOG_ERROR("FAI index %s describes an empty reference", faiFile.c_str());
        return false;
    }

    const bool isGz = PathUtil::isGzFile(refGeneFile);
    const bool isBgzf = isGz && PathUtil::isBgzfFile(refGeneFile);
    if (isGz && !isBgzf) {
        LOG_ERROR("FAI random access requires a plain FASTA or BGZF-compressed FASTA, "
                  "but %s is a regular gzip file", refGeneFile.c_str());
        return false;
    }

    auto st = std::make_shared<SquashCacheState>();
    st->source = SquashCacheState::Source::FAI_FILE;
    st->squashLen = (int64_t)((baseCount + 3) / 4);
    faiIndexFile = faiFile;
    gziIndexFile = gziFile;

    if (isBgzf) {
        if (!resolveFaiGziPath()) {
            LOG_ERROR("GZI index not found for BGZF reference %s (FAI %s)",
                      refGeneFile.c_str(), faiFile.c_str());
            return false;
        }
        st->bgzf = bgzf_open(refGeneFile.c_str(), "rb");
        if (st->bgzf == nullptr) {
            LOG_ERROR("Failed to open BGZF reference FASTA: %s", refGeneFile.c_str());
            return false;
        }
        if (bgzf_compression(st->bgzf) != 2) {
            LOG_ERROR("Reference is not BGZF-compressed: %s", refGeneFile.c_str());
            return false;
        }
        if (bgzf_index_load(st->bgzf, gziIndexFile.c_str(), nullptr) != 0) {
            LOG_ERROR("Failed to load GZI index %s for %s",
                      gziIndexFile.c_str(), refGeneFile.c_str());
            return false;
        }
    } else {
        gziIndexFile.clear();
        st->fd = open(refGeneFile.c_str(), O_RDONLY);
        if (st->fd < 0) {
            LOG_ERROR("Failed to open reference FASTA: %s", refGeneFile.c_str());
            return false;
        }
    }

    if (demand) {
        if (!allocateLazySquash(*st)) {
            LOG_ERROR("Not enough memory for the lazy reference squash (%lld bytes)",
                      (long long)st->squashLen);
            return false;
        }
        squashCacheState = st;
        refGeneSquash = nullptr;
        refGeneSquashlen = st->squashLen;
        loadedFromFai = true;
        loadedFromNi = false;
        fastaLength = PathUtil::getFileSize(refGeneFile);
        fastaChecksum.clear();
        const std::string gziNote = isBgzf ? (", GZI " + gziIndexFile) : std::string();
        fprintf(stderr, "Using index %s for reference %s (FAI%s lazy full-size squash, %lld MB, %lld MB load blocks).\n",
                faiFile.c_str(), refGeneFile.c_str(), gziNote.c_str(),
                (long long)(st->squashLen >> 20), (long long)(st->blockBytes >> 20));
        return true;
    }

    /* Non-demand path (reference packed into the archive or FASTQ mapping index):
       fill the full squash via FAI blocks, then compute the FASTA checksum in the
       background exactly like initSquashFromFasta(). */
    MemoryUtil::safeFree(refGeneSquash);
    refGeneSquash = MemoryUtil::safeAlloc<uint8_t>((size_t)st->squashLen);
    if (refGeneSquash == nullptr) {
        LOG_ERROR("Not enough memory for the reference squash (%lld bytes)",
                  (long long)st->squashLen);
        return false;
    }
    for (int64_t off = 0; off < st->squashLen; off += st->blockBytes) {
        const size_t blen = (size_t)std::min<int64_t>(st->blockBytes, st->squashLen - off);
        if (!loadFaiSquashBlock(*st, off, blen, refGeneSquash + off)) {
            MemoryUtil::safeFree(refGeneSquash);
            refGeneSquashlen = 0;
            LOG_ERROR("Failed to load reference squash from FAI %s at offset %lld",
                      faiFile.c_str(), (long long)off);
            return false;
        }
    }
    refGeneSquashlen = st->squashLen;
    loadedFromFai = true;
    loadedFromNi = false;
    fastaLength = PathUtil::getFileSize(refGeneFile);
    checksumJob = std::make_shared<ChecksumJob>();
    {
        const std::string input = refGeneFile;
        const ChecksumType type = fastaChecksumType;
        std::shared_ptr<ChecksumJob> job = checksumJob;
        job->thread = std::thread([job, input, type]() {
            calculateReferenceChecksum(input, type, job->value, job->len);
        });
    }
    const std::string gziNote = isBgzf ? (", GZI " + gziIndexFile) : std::string();
    fprintf(stderr, "Using index %s for reference %s (FAI%s, %lld MB squash).\n",
            faiFile.c_str(), refGeneFile.c_str(), gziNote.c_str(),
            (long long)(st->squashLen >> 20));
    return true;
}

bool Reference::readFaiSequenceRange(SquashCacheState& st, size_t seqIndex, uint64_t offset,
                                     size_t len, uint8_t* out, std::unique_ptr<uint8_t[]>& rawScratch,
                                     size_t& rawCapacity) {
    if (len == 0) {
        return true;
    }
    if (seqIndex >= faiSequences.size() || seqIndex >= refSequences.size() || out == nullptr) {
        return false;
    }
    const FaiSequenceInfo& fi = faiSequences[seqIndex];
    if (fi.lineBases == 0 || fi.lineBytes < fi.lineBases ||
        offset > fi.length || (uint64_t)len > fi.length - offset) {
        return false;
    }
    const uint64_t firstLine = offset / fi.lineBases;
    const uint64_t lastPos = offset + (uint64_t)len - 1;
    const uint64_t lastLine = lastPos / fi.lineBases;
    const __uint128_t start128 = (__uint128_t)fi.offset +
                                 (__uint128_t)firstLine * fi.lineBytes +
                                 (offset % fi.lineBases);
    const __uint128_t end128 = (__uint128_t)fi.offset +
                               (__uint128_t)lastLine * fi.lineBytes +
                               (lastPos % fi.lineBases) + 1;
    if (end128 <= start128 || end128 > (uint64_t)std::numeric_limits<int64_t>::max() ||
        end128 - start128 > (uint64_t)std::numeric_limits<size_t>::max()) {
        return false;
    }
    const uint64_t startByte = (uint64_t)start128;
    const size_t rawLen = (size_t)(end128 - start128);
    if (rawLen > rawCapacity) {
        rawScratch.reset(new (std::nothrow) uint8_t[rawLen]);
        if (!rawScratch) {
            rawCapacity = 0;
            return false;
        }
        rawCapacity = rawLen;
    }
    uint8_t* raw = rawScratch.get();
    if (st.bgzf != nullptr) {
        /* A BGZF handle carries seek state, so only the seek+read is serialized.
           The line stripping and squash encode below still run concurrently. */
        std::lock_guard<std::mutex> bgzfLock(st.bgzfMutex);
        if (bgzf_useek(st.bgzf, (off_t)startByte, SEEK_SET) != 0) {
            return false;
        }
        size_t done = 0;
        while (done < rawLen) {
            const ssize_t n = bgzf_read(st.bgzf, raw + done, rawLen - done);
            if (n <= 0) {
                return false;
            }
            done += (size_t)n;
        }
    } else {
        if (st.fd < 0) {
            return false;
        }
        size_t done = 0;
        while (done < rawLen) {
            const ssize_t n = pread(st.fd, raw + done, rawLen - done,
                                    (off_t)(startByte + done));
            if (n < 0) {
                if (errno == EINTR) {
                    continue;
                }
                return false;
            }
            if (n == 0) {
                return false;
            }
            done += (size_t)n;
        }
    }
    /* The FAI offset spans complete FASTA lines.  Strip the per-line endings with
       a line-wise copy instead of a branch per base; FASTAs use a fixed line
       layout (lineBytes includes the CR/LF bytes). */
    const size_t lineEnding = (size_t)(fi.lineBytes - fi.lineBases);
    size_t outN = 0;
    size_t rawPos = 0;
    uint64_t inLine = offset % fi.lineBases;
    while (outN < len) {
        const size_t lineLeft = (size_t)std::min<uint64_t>(fi.lineBases - inLine, len - outN);
        if (rawPos >= rawLen || lineLeft == 0) {
            return false;
        }
        const size_t take = std::min<size_t>(lineLeft, rawLen - rawPos);
        std::memcpy(out + outN, raw + rawPos, take);
        outN += take;
        rawPos += take;
        if (outN == len) {
            break;
        }
        if (rawPos + lineEnding > rawLen) {
            return false;
        }
        rawPos += lineEnding;
        inLine = 0;
    }
    return outN == len;
}

bool Reference::loadFaiSquashBlock(SquashCacheState& st, int64_t byteOff, size_t len,
                                   uint8_t* out) {
    if (len == 0 || byteOff < 0 || out == nullptr ||
        faiSequences.size() != refSequences.size() || refSequences.empty()) {
        return false;
    }
    const uint64_t baseStart = (uint64_t)byteOff * 4;
    const uint64_t totalBases = refSequences.back().offset + refSequences.back().length;
    if (baseStart >= totalBases) {
        return false;
    }
    uint64_t basesN = std::min<uint64_t>((uint64_t)len * 4, totalBases - baseStart);
    if (basesN > (uint64_t)std::numeric_limits<size_t>::max()) {
        return false;
    }
    std::unique_ptr<uint8_t[]> bases(new (std::nothrow) uint8_t[(size_t)basesN]);
    if (!bases) {
        return false;
    }
    std::unique_ptr<uint8_t[]> rawScratch;
    size_t rawCapacity = 0;
    size_t lo = 0, hi = refSequences.size();
    while (lo < hi) {
        const size_t mid = lo + (hi - lo) / 2;
        if (refSequences[mid].offset <= baseStart) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if (lo == 0) {
        return false;
    }
    size_t seqIndex = lo - 1;
    size_t done = 0;
    uint64_t pos = baseStart;
    while (done < (size_t)basesN) {
        if (seqIndex >= refSequences.size()) {
            return false;
        }
        const SequenceSpan& span = refSequences[seqIndex];
        const uint64_t spanEnd = span.offset + span.length;
        if (pos < span.offset) {
            return false;
        }
        if (pos >= spanEnd) {
            ++seqIndex;
            continue;
        }
        const uint64_t local = pos - span.offset;
        const size_t take = (size_t)std::min<uint64_t>(
            (uint64_t)((size_t)basesN - done), span.length - local);
        if (take == 0) {
            ++seqIndex;
            continue;
        }
        if (!readFaiSequenceRange(st, seqIndex, local, take, bases.get() + done,
                                  rawScratch, rawCapacity)) {
            return false;
        }
        done += take;
        pos += take;
        ++seqIndex;
    }
    const int64_t written = actgSquash(bases.get(), (int64_t)basesN, out);
    return written == (int64_t)len;
}

bool Reference::initSquashFromFasta() {
    /* Hash the FASTA while the squash is built when the uncompressed length is
       known in advance: Fingerprint128 mixes the length into its state, and a
       plain file or a single-member gzip trailer provides it.  Unusual gzip
       streams (multi-member, wrapped past 4 GiB) fall back to the old
       background pass, which decompresses the file a second time. */
    const bool isGz = PathUtil::isGzFile(refGeneFile);
    int64_t totalLen = 0;
    bool inlineChecksum = (fastaChecksumType == ChecksumType::MD5);
    if (!inlineChecksum) {
        if (isGz) {
            totalLen = PathUtil::getGzUncompressedSize(refGeneFile);
            inlineChecksum = totalLen > 0;
        } else {
            totalLen = PathUtil::getFileSize(refGeneFile);
            inlineChecksum = totalLen >= 0;
        }
    }

    std::unique_ptr<ChecksumStream> checksumStream;
    if (inlineChecksum) {
        checksumStream = std::make_unique<ChecksumStream>(fastaChecksumType,
                                                          (uint64_t)totalLen);
    } else {
        checksumJob = std::make_shared<ChecksumJob>();
        const std::string checksumInput = refGeneFile;
        const ChecksumType checksumType = fastaChecksumType;
        std::shared_ptr<ChecksumJob> job = checksumJob;
        job->thread = std::thread([job, checksumInput, checksumType]() {
            calculateReferenceChecksum(checksumInput, checksumType, job->value, job->len);
        });
    }

    std::unique_ptr<IOReader> reader = createIOReader(refGeneFile);
    if (reader == nullptr || reader->openIO() != 0) {
        ensureFastaInfo();
        LOG_ERROR("Failed to open reference FASTA: %s", refGeneFile.c_str());
        return false;
    }

    /* Build squash in memory: 4 bases per byte (2 bits each). */
    std::vector<uint8_t> squash;
    {
        const int64_t expectLen = (totalLen > 0) ? totalLen : PathUtil::getFileSize(refGeneFile);
        squash.reserve(expectLen > 0 ? (size_t)(expectLen / 4 + 1024) : 1024);
    }

    uint8_t cacheActg[4];
    uint32_t cacheLen = 0;
    std::string line;

    /* Base offset at which the next record starts. */
    uint64_t baseCount = 0;
    refSequences.clear();

    while (reader->readLine(line, checksumStream.get()) > 0) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            /* Record name: first whitespace-delimited token of the header. */
            const size_t nameEnd = line.find_first_of(" \t", 1);
            refSequences.emplace_back(line.substr(1, nameEnd - 1), baseCount);
            continue;
        }

        uint32_t lineLen = (uint32_t)line.length();
        uint32_t pos = 0;
        baseCount += lineLen;

        if (cacheLen > 0) {
            uint32_t need = 4 - cacheLen;
            uint32_t take = (lineLen < need) ? lineLen : need;
            memcpy(cacheActg + cacheLen, line.c_str(), take);
            cacheLen += take;
            pos += take;
            if (cacheLen == 4) {
                uint8_t ch;
                actgSquash(cacheActg, 4, &ch);
                squash.push_back(ch);
                cacheLen = 0;
            }
        }

        uint32_t remaining = lineLen - pos;
        uint32_t aligned = remaining >> 2 << 2;
        if (aligned > 0) {
            /* Convert the aligned part straight into the squash tail. */
            const size_t at = squash.size();
            squash.resize(at + (aligned >> 2));
            actgSquash((const uint8_t*)(line.c_str() + pos), aligned, squash.data() + at);
            pos += aligned;
        }

        uint32_t tail = remaining - aligned;
        if (tail > 0) {
            memcpy(cacheActg, line.c_str() + pos, tail);
            cacheLen = tail;
        }
    }

    if (cacheLen > 0) {
        uint8_t ch = 0;
        for (uint32_t n = 0; n < cacheLen; n++) {
            ch |= ((cacheActg[n] & 0x06) >> 1) << (6 - (n << 1));
        }
        squash.push_back(ch);
    }

    if (checksumStream != nullptr) {
        const uint64_t fed = checksumStream->size();
        fastaChecksum = checksumStream->finish();
        fastaLength = (int64_t)fed;
        if (fastaChecksumType == ChecksumType::FarmHash128 &&
            totalLen > 0 && fed != (uint64_t)totalLen) {
            /* The length guessed from stat/ISIZE was wrong (or the file changed);
               redo with the length that was actually read. */
            LOG_ERROR("Reference %s length changed while hashing; re-reading.",
                      refGeneFile.c_str());
            calculateReferenceChecksum(refGeneFile, fastaChecksumType,
                                       fastaChecksum, fastaLength, (int64_t)fed);
        }
    }

    /* Fill each record's length now that the next record's offset (or the end) is known. */
    for (size_t i = 0; i < refSequences.size(); ++i) {
        const uint64_t end = (i + 1 < refSequences.size()) ? refSequences[i + 1].offset : baseCount;
        refSequences[i].length = end - refSequences[i].offset;
    }

    refGeneSquashlen = (int64_t)squash.size();
    refGeneSquash = MemoryUtil::safeAlloc<uint8_t>(refGeneSquashlen);
    reader->closeIO();
    if (refGeneSquash == nullptr) {
        return false;
    }
    memcpy(refGeneSquash, squash.data(), refGeneSquashlen);
    return true;
}

/* Rewrite an index that predates the contig list.  The squash and its checksum
   are unchanged; only the metadata is regenerated (now including refe_seqs), so
   the FASTA is never scanned again for this index.  Written to a temp file and
   renamed, so an interrupted upgrade leaves the original intact. */
bool Reference::rewriteNiFileWithContigNames(const std::string& niFile,
                                             ChecksumType niChecksumType,
                                             const std::string& niDataHash) {
    const std::string tmpFile = niFile + ".tmp." + std::to_string((long long)getpid());

    struct stat st;
    const bool haveMode = (::stat(niFile.c_str(), &st) == 0);

    DefaultFileWriter writer(tmpFile);
    if (writer.openIO() != 0) {
        return false;
    }

    int64_t offset = 0;
    if (!writeNiFileHeader(writer, offset)) {
        writer.closeIO();
        ::remove(tmpFile.c_str());
        return false;
    }
    writer.writeIO(refGeneSquash, refGeneSquashlen);
    if (!writeNiFileMetadata(writer, niChecksumType, niDataHash,
                             fastaChecksumType, fastaChecksum, fastaLength)) {
        writer.closeIO();
        ::remove(tmpFile.c_str());
        return false;
    }
    writer.closeIO();
    if (writer.getWriteError() != 0) {
        ::remove(tmpFile.c_str());
        return false;
    }
    if (haveMode) {
        ::chmod(tmpFile.c_str(), st.st_mode & 07777);
    }
    if (::rename(tmpFile.c_str(), niFile.c_str()) != 0) {
        ::remove(tmpFile.c_str());
        return false;
    }
    return true;
}

/* Fill names/offsets/lengths from the FASTA without building the squash or the
   checksum.  Used when an NI index written by an older pbgz carries no contig
   list: the check in referenceLinesUpWithHeader() must still see the real list. */
bool Reference::loadSequenceSpansFromFasta() {
    std::unique_ptr<IOReader> reader = createIOReader(refGeneFile);
    if (reader == nullptr || reader->openIO() != 0) {
        return false;
    }

    std::vector<SequenceSpan> spans;
    std::string line;
    uint64_t baseCount = 0;
    while (reader->readLine(line) > 0) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            const size_t nameEnd = line.find_first_of(" \t", 1);
            spans.emplace_back(line.substr(1, nameEnd - 1), baseCount);
            continue;
        }
        baseCount += line.length();
    }
    reader->closeIO();

    for (size_t i = 0; i < spans.size(); ++i) {
        const uint64_t end = (i + 1 < spans.size()) ? spans[i + 1].offset : baseCount;
        spans[i].length = end - spans[i].offset;
    }
    refSequences.swap(spans);
    return !refSequences.empty();
}

/* Join the background checksum pass (once) and publish its result into the members. */
void Reference::ensureFastaInfo() {
    if (!checksumJob || checksumJob->joined) {
        return;
    }
    if (checksumJob->thread.joinable()) {
        checksumJob->thread.join();
    }
    fastaChecksum = checksumJob->value;
    fastaLength = checksumJob->len;
    checksumJob->joined = true;
    checksumJob.reset();
}

uint8_t* Reference::initSquashByStream(int64_t squashLength) {
    refGeneSquashlen = squashLength;
    refGeneSquash = MemoryUtil::safeAlloc<uint8_t>(refGeneSquashlen);
    return refGeneSquash;
}

void Reference::calculateReferenceChecksum(const std::string& refGeneFile, ChecksumType type,
                                           std::string& refGeneHash, int64_t& refGeneLen,
                                           int64_t forcedTotalLen) {
    /* A 4 MB buffer keeps the per-read syscall overhead negligible against the checksum cost. */
    uint32_t bufferLen = 4u << 20, len;
    refGeneLen = 0;
    uint8_t *buffer = MemoryUtil::safeAlloc<uint8_t>(bufferLen);
    const bool isGzFile = PathUtil::isGzFile(refGeneFile);

    /* Fingerprint128 mixes in the input length, so it must be known before the
       first byte is hashed.  A plain file reports its size directly; for gzip,
       ISIZE covers single-member files below 4 GiB. */
    int64_t totalLen = forcedTotalLen;
    if (totalLen < 0) {
        totalLen = isGzFile ? PathUtil::getGzUncompressedSize(refGeneFile)
                            : PathUtil::getFileSize(refGeneFile);
    }
    if (!isGzFile && totalLen < 0) {
        LOG_ERROR("Failed to stat file: %s", refGeneFile.c_str());
        MemoryUtil::safeFree(buffer);
        return;
    }
    const bool lengthFromTrailer = (forcedTotalLen < 0) && isGzFile && totalLen > 0;
    if (forcedTotalLen < 0 && isGzFile && totalLen <= 0) {
        /* ISIZE is missing or untrustworthy (multi-member, wrapped past 4 GiB):
           count the decompressed bytes once. */
        GzFileReader counter(refGeneFile, 1);
        totalLen = 0;
        if (counter.openIO() == 0) {
            for (;;) {
                len = (uint32_t)counter.readIO(buffer, bufferLen);
                totalLen += len;
                if (len != bufferLen) {
                    break;
                }
            }
            counter.closeIO();
        }
    }

    bool useFastGzReader = useIsalGzReader() && isGzFile;

    auto runPass = [&](int64_t declaredLen, int64_t& bytesRead) -> std::string {
        ChecksumStream stream(type, (uint64_t)declaredLen);
        bytesRead = 0;
        if (isGzFile) {
            if (useFastGzReader) {
                FastGzFileReader reader(refGeneFile);
                if (reader.openIO() != 0) {
                    LOG_ERROR("Failed to open gzip file with FastGzFileReader: %s",
                              refGeneFile.c_str());
                    return std::string();
                }
                for (;;) {
                    len = (uint32_t)reader.readIO(buffer, bufferLen);
                    if (len == 0) {
                        break;
                    }
                    bytesRead += len;
                    stream.update(buffer, len);
                    if (len != bufferLen) {
                        break;
                    }
                }
                reader.closeIO();
            } else {
                GzFileReader reader(refGeneFile, 1);
                if (reader.openIO() != 0) {
                    LOG_ERROR("Failed to open gzip file: %s", refGeneFile.c_str());
                    return std::string();
                }
                for (;;) {
                    len = (uint32_t)reader.readIO(buffer, bufferLen);
                    bytesRead += len;
                    stream.update(buffer, len);
                    if (len != bufferLen) {
                        break;
                    }
                }
                reader.closeIO();
            }
        } else {
            DefaultFileReader reader(refGeneFile);
            if (reader.openIO() != 0) {
                LOG_ERROR("Failed to open file: %s", refGeneFile.c_str());
                return std::string();
            }
            for (;;) {
                len = (uint32_t)reader.readIO(buffer, bufferLen);
                bytesRead += len;
                stream.update(buffer, len);
                if (len != bufferLen) {
                    break;
                }
            }
            reader.closeIO();
        }
        return stream.finish();
    };

    int64_t bytesRead = 0;
    refGeneHash = runPass(totalLen, bytesRead);
    if (isGzFile && bytesRead != totalLen) {
        if (lengthFromTrailer) {
            /* ISIZE described only the last member or wrapped past 4 GiB:
               hash again with the length that was actually read. */
            refGeneHash = runPass(bytesRead, bytesRead);
        } else {
            LOG_ERROR("Reference %s changed while it was being hashed", refGeneFile.c_str());
            refGeneHash.clear();
        }
    }
    refGeneLen = refGeneHash.empty() ? 0 : bytesRead;
    MemoryUtil::safeFree(buffer);
}

bool Reference::writeNiFileHeader(DefaultFileWriter& niWriter, int64_t& offset) {
    /* NI v2: a fai-like index of the *squash* at the head.  The squash has no line
       wrapping, so the last two fai columns are 0 and the offset is in squash bytes
       (base_offset / 4); the contig may start mid-byte, which the reader derives from
       the cumulative lengths. */
    std::string index;
    for (const SequenceSpan& s : refSequences) {
        index += s.name;
        index += '\t';
        index += std::to_string(s.length);
        index += '\t';
        index += std::to_string(s.offset >> 2);
        index += "\t0\t0\n";
    }
    const int64_t indexLen = (int64_t)index.size();
    const int64_t squashLen = refGeneSquashlen;
    niWriter.writeIO(PBGZ_FILE_MAGIC.c_str(), PBGZ_FILE_MAGIC.length());
    niWriter.writeIO(PbgzManager::getInstance().getVersionAsArray().data(), 3);
    niWriter.writeIO((uint8_t*)"ni2", 3);
    niWriter.writeIO((uint8_t*)(&indexLen), sizeof(indexLen));
    niWriter.writeIO((uint8_t*)(&squashLen), sizeof(squashLen));
    if (indexLen > 0) {
        niWriter.writeIO((uint8_t*)index.data(), index.size());
    }
    offset = PBGZ_FILE_MAGIC.length() + 3 + 3 + sizeof(int64_t) + sizeof(int64_t) + indexLen;
    return true;
}

// Create an IOReader based on file type and hardware support
std::unique_ptr<IOReader> Reference::createIOReader(const std::string& fileName) {
    bool isGz = PathUtil::isGzFile(fileName);
    if (isGz) {
        // Choose gzip reader based on ISA-L availability (x86 CPUID / AArch64 NEON)
        bool useFastGzReader = useIsalGzReader();
        if (useFastGzReader) {
            // Intel ISA-L accelerated reader
            // FastGzFileReader requires a non-const string reference
            std::string mutableFileName = fileName;
            return std::make_unique<FastGzFileReader>(mutableFileName);
        } else {
            // Standard gzip reader
            return std::make_unique<GzFileReader>(fileName, 1); // Use single thread reading
        }
    } else {
        // Plain text reader
        return std::make_unique<DefaultFileReader>(fileName);
    }
}

/* Serialize the already-built squash; parsing lives in initSquashFromFasta. */
bool Reference::writeNiFile(const std::string& niFile) {
    if (refGeneSquash == nullptr || refGeneSquashlen <= 0) {
        LOG_ERROR("Squash is not built yet, nothing to write into %s.", niFile.c_str());
        return false;
    }
    /* The NI metadata carries the FASTA checksum and length; wait for the background pass. */
    ensureFastaInfo();

    DefaultFileWriter niWriter(niFile);
    if (niWriter.openIO() != 0) {
        LOG_ERROR("Failed to open NI file for writing: %s", niFile.c_str());
        return false;
    }

    int64_t offset;
    if (!writeNiFileHeader(niWriter, offset)) {
        niWriter.closeIO();
        return false;
    }

    niWriter.writeIO(refGeneSquash, refGeneSquashlen);

    const std::string niDataHash = checksumHex(
        ChecksumType::FarmHash128, refGeneSquash, (size_t)refGeneSquashlen);

    if (!writeNiFileMetadata(niWriter, ChecksumType::FarmHash128, niDataHash,
                             fastaChecksumType, fastaChecksum, fastaLength)) {
        niWriter.closeIO();
        return false;
    }
    niWriter.closeIO();

    if (0 != niWriter.getWriteError()) {
        LOG_ERROR("Write ni file %s failed: %s", niFile.c_str(), strerror(niWriter.getWriteError()));
        return false;
    }
    return true;
}

bool Reference::writeNiFileMetadata(DefaultFileWriter& niWriter, ChecksumType niChecksumType,
                                    const std::string& niDataHash, ChecksumType refeChecksumType,
                                    const std::string& refeHash, int64_t refGeneLen) {
    std::string refename = PathUtil::getFileName(refGeneFile);
    Json::Value meta;
    meta["refe_name"] = refename;
    meta["refe_len"] = Json::Value::UInt64(refGeneLen);
    /* NI payload checksum and the reference-file checksum can use different
       algorithms when an old index is rebuilt. */
    meta[kChecksumMethodKey] = checksumTypeTag(niChecksumType);
    if (niChecksumType == ChecksumType::FarmHash128) {
        meta["ni_data_hash"] = niDataHash;
    } else {
        meta["ni_data_md5"] = niDataHash;
    }
    meta["refe_hashmethod"] = checksumTypeTag(refeChecksumType);
    if (refeChecksumType == ChecksumType::FarmHash128) {
        meta["refe_orgfile_hash"] = refeHash;
    } else {
        meta["refe_orgfile_md5"] = refeHash;
    }
    /* Contig names/offsets/lengths, so an NI-backed load can run the same
       reference-vs-@SQ consistency check as a FASTA-backed load.  Without them
       the check is skipped (an unverifiable reference is accepted) and a
       reference whose names do not match the alignment header is silently used
       for SEQ, which costs a lot of compression on such files. */
    Json::Value seqs(Json::arrayValue);
    for (const SequenceSpan& s : refSequences) {
        Json::Value e(Json::arrayValue);
        e.append(s.name);
        e.append(Json::Value::UInt64(s.offset));
        e.append(Json::Value::UInt64(s.length));
        seqs.append(e);
    }
    meta["refe_seqs"] = seqs;

    fastaLength = refGeneLen;
    fastaChecksum = refeHash;
    fastaChecksumType = refeChecksumType;

    coder_json cmeta;
    std::string metaStr;
    cmeta.encoder(meta, metaStr);
    niWriter.writeIO((uint8_t *)(metaStr.c_str()), metaStr.length());
    return true;
}

/* Write the index only to the caller's path; no implicit caching.
   Stream the reference twice (spans/lengths, then squash) so the whole genome
   never has to be resident in memory. */
bool Reference::makeNiFile(const std::string& niFile) {
    refSequences.clear();
    uint64_t baseCount = 0;
    uint64_t fastaBytes = 0;

    std::unique_ptr<IOReader> reader = createIOReader(refGeneFile);
    if (reader == nullptr || reader->openIO() != 0) {
        LOG_ERROR("Failed to open reference FASTA: %s", refGeneFile.c_str());
        return false;
    }
    const bool scanOk = parseFastaChunks(
        reader.get(),
        [&](const std::string& name) -> bool {
            refSequences.emplace_back(name, baseCount);
            return true;
        },
        [&](const uint8_t*, size_t len) -> bool {
            baseCount += len;
            return true;
        },
        [&](const uint8_t*, size_t len) -> bool {
            fastaBytes += len;
            return true;
        });
    reader->closeIO();
    if (!scanOk) {
        LOG_ERROR("Failed to parse reference FASTA: %s", refGeneFile.c_str());
        return false;
    }
    if (baseCount == 0) {
        LOG_ERROR("Reference FASTA contains no bases: %s", refGeneFile.c_str());
        return false;
    }
    for (size_t i = 0; i < refSequences.size(); ++i) {
        const uint64_t end = (i + 1 < refSequences.size()) ? refSequences[i + 1].offset : baseCount;
        refSequences[i].length = end - refSequences[i].offset;
    }
    const uint64_t squashLen = (baseCount + 3) / 4;

    MemoryUtil::safeFree(refGeneSquash);
    refGeneSquash = nullptr;
    refGeneSquashlen = (int64_t)squashLen;

    DefaultFileWriter niWriter(niFile);
    if (niWriter.openIO() != 0) {
        LOG_ERROR("Failed to open NI file for writing: %s", niFile.c_str());
        return false;
    }
    auto abortWrite = [&]() -> bool {
        niWriter.closeIO();
        std::remove(niFile.c_str());
        return false;
    };
    int64_t offset = 0;
    if (!writeNiFileHeader(niWriter, offset)) {
        return abortWrite();
    }

    std::unique_ptr<IOReader> reader2 = createIOReader(refGeneFile);
    if (reader2 == nullptr || reader2->openIO() != 0) {
        LOG_ERROR("Failed to reopen reference FASTA: %s", refGeneFile.c_str());
        return abortWrite();
    }

    ChecksumStream fastaCS(fastaChecksumType, fastaBytes);
    ChecksumStream squashCS(ChecksumType::FarmHash128, squashLen);
    std::vector<uint8_t> outBuf(1u << 20);
    size_t outUsed = 0;
    auto flushOut = [&]() -> bool {
        if (outUsed == 0) {
            return true;
        }
        squashCS.update(outBuf.data(), outUsed);
        const bool ok = niWriter.writeIO(outBuf.data(), outUsed) == outUsed;
        outUsed = 0;
        return ok;
    };
    auto emitSquash = [&](const uint8_t* data, size_t n) -> bool {
        while (n > 0) {
            const size_t take = std::min(n, outBuf.size() - outUsed);
            memcpy(outBuf.data() + outUsed, data, take);
            outUsed += take;
            data += take;
            n -= take;
            if (outUsed == outBuf.size() && !flushOut()) {
                return false;
            }
        }
        return true;
    };

    uint8_t cacheActg[4];
    uint32_t cacheLen = 0;
    uint64_t baseCount2 = 0;
    std::vector<uint8_t> squashScratch(65536);
    auto consumeBases = [&](const uint8_t* data, size_t len) -> bool {
        baseCount2 += len;
        if (len == 0) {
            return true;
        }
        if (cacheLen > 0) {
            const size_t need = 4 - cacheLen;
            const size_t take = std::min(len, need);
            memcpy(cacheActg + cacheLen, data, take);
            cacheLen += (uint32_t)take;
            data += take;
            len -= take;
            if (cacheLen == 4) {
                uint8_t ch;
                actgSquash(cacheActg, 4, &ch);
                if (!emitSquash(&ch, 1)) return false;
                cacheLen = 0;
            }
        }
        if (len >= 4) {
            size_t alignedBases = len & ~(size_t)3;
            while (alignedBases > 0) {
                const size_t bases = std::min(alignedBases, squashScratch.size() * 4);
                actgSquash(data, (int64_t)bases, squashScratch.data());
                if (!emitSquash(squashScratch.data(), bases >> 2)) return false;
                data += bases;
                alignedBases -= bases;
                len -= bases;
            }
        }
        if (len > 0) {
            memcpy(cacheActg, data, len);
            cacheLen = (uint32_t)len;
        }
        return true;
    };

    const bool streamOk = parseFastaChunks(
        reader2.get(),
        [](const std::string&) -> bool { return true; },
        [&](const uint8_t* data, size_t len) -> bool {
            return consumeBases(data, len);
        },
        [&](const uint8_t* data, size_t len) -> bool {
            fastaCS.update(data, len);
            return true;
        });
    if (streamOk && cacheLen > 0) {
        uint8_t ch = 0;
        for (uint32_t n = 0; n < cacheLen; ++n) {
            ch |= ((cacheActg[n] & 0x06) >> 1) << (6 - (n << 1));
        }
        if (!emitSquash(&ch, 1)) {
            reader2->closeIO();
            return abortWrite();
        }
    }
    const bool flushed = flushOut();
    reader2->closeIO();
    if (!streamOk || !flushed || baseCount2 != baseCount || squashCS.size() != squashLen ||
        fastaCS.size() != fastaBytes) {
        LOG_ERROR("Failed to stream reference %s into NI (bases=%llu/%llu, squash=%llu/%llu)",
                  refGeneFile.c_str(), (unsigned long long)baseCount2,
                  (unsigned long long)baseCount, (unsigned long long)squashCS.size(),
                  (unsigned long long)squashLen);
        return abortWrite();
    }
    const std::string squashHash = squashCS.finish();
    const std::string fastaHash = fastaCS.finish();
    if (!writeNiFileMetadata(niWriter, ChecksumType::FarmHash128, squashHash,
                             fastaChecksumType, fastaHash, (int64_t)fastaBytes)) {
        return abortWrite();
    }
    niWriter.closeIO();
    if (niWriter.getWriteError() != 0) {
        LOG_ERROR("Write ni file %s failed: %s", niFile.c_str(), strerror(niWriter.getWriteError()));
        std::remove(niFile.c_str());
        return false;
    }
    return true;
}

/* Identify by file header, not suffix. */
bool Reference::isNiFile(const std::string& file) {
    const size_t magicLen = PBGZ_FILE_MAGIC.length();
    const size_t headLen = magicLen + 3 + 3; /* magic + version + "ni"/"ni2" */
    uint8_t head[64];
    if (headLen > sizeof(head)) {
        return false;
    }

    FILE* fp = fopen(file.c_str(), "rb");
    if (fp == nullptr) {
        return false;
    }
    size_t got = fread(head, 1, headLen, fp);
    fclose(fp);
    if (got != headLen) {
        return false;
    }
    return 0 == memcmp(head, PBGZ_FILE_MAGIC.c_str(), magicLen) &&
           (0 == memcmp(head + magicLen + 3, "ni", 2) ||
            0 == memcmp(head + magicLen + 3, "ni2", 3));
}

bool Reference::isFaiFile(const std::string& file) {
    std::vector<FaiRecord> records;
    std::string why;
    return parseFaiFile(file, records, why);
}

bool Reference::makeIndex() {
    Timer cost_ms(true);
    BaseGroupHash *bgHash;
    HashTable hashTable;
    std::string tips;
    /* Per-bucket write cursor into hash_buff, for concurrent writes. */
    uint32_t *hashBucketCurpos;

    hashBucketCurpos = MemoryUtil::safeAlloc<uint32_t>(hashBuckets);
    /* Fall back to the FASTA if the index cannot be trusted. */
    if (!loadSquashAndMatched()) {
        MemoryUtil::safeFree(hashBucketCurpos);
        return false;
    }

    cost_ms.reset();
    makeIndexFetchBaseGroup(bgHash);
    makeIndexCalcHashTableSize(hashTable);
    makeIndexInitHashTable(hashTable, hashBucketCurpos);
    makeIndexBuildHashTable(bgHash, hashBucketCurpos);
    makeIndexSortHashTable();
    tips = "elapsed ms: ";
    tips += std::to_string((int64_t)(cost_ms.elapsed()));
    if (guardBar != nullptr) {
        guardBar->done(tips);
    }

    MemoryUtil::safeFree(bgHash);
    MemoryUtil::safeFree(hashBucketCurpos);
    return true;
}

/* Load the reference squash and allocate the matched tracking buffer. */
bool Reference::loadSquashAndMatched() {
    const int64_t supportMax = ((int64_t)2 << 30) * baseGroupStep;
    /* Fall back to the FASTA if the index cannot be trusted. */
    bool squashReady = false;
    if (!niIndexFile.empty()) {
        squashReady = demandMode ? loadFromNiFileDemand(niIndexFile)
                                 : loadFromNiFile(niIndexFile);
    }
    if (!squashReady && !faiIndexFile.empty()) {
        /* FAI/GZI selected explicitly or by discovery: a broken pair is an error
           rather than a silent full-FASTA load. */
        squashReady = loadFromFaiFile(faiIndexFile, gziIndexFile, demandMode);
        if (!squashReady) {
            return false;
        }
    }
    if (!squashReady) {
        squashReady = initSquashFromFasta();
    }
    if (!squashReady) {
        LOG_ERROR("initialize reference failed");
        return false;
    }
    if ((refGeneSquashlen << 2) >= supportMax) {
        LOG_ERROR("Reference max support %lu(M), current size %ld(M)\n",
                   supportMax / 1024 / 1024, (refGeneSquashlen << 2) / 1024 / 1024);
    } else {
        fprintf(stderr, "Reference max support %lu(M), current size %ld(M)\n",
                supportMax / 1024 / 1024, (refGeneSquashlen << 2) / 1024 / 1024);
    }

    if (!demandMode || demandTrackMatched) {
        refGeneSquashMatchedlen = refGeneSquashlen; /* One byte per squash byte: matched flag. */
        /* safeAlloc zeroes the buffer, i.e. nothing matched yet. */
        refGeneSquashMatched = MemoryUtil::safeAlloc<std::atomic<uint8_t>>(refGeneSquashMatchedlen);
    }
    return true;
}

/* Load only the squash, without building the hash table. */
bool Reference::makeSquashIndex() {
    Timer cost_ms(true);
    if (!loadSquashAndMatched()) {
        return false;
    }
    fprintf(stderr, "Reference squash ready, elapsed ms: %ld\n", (long)cost_ms.elapsed());
    return true;
}

void Reference::makeIndexFetchBaseGroup(BaseGroupHash* &bgHash) {
    int64_t pcnt = this->parallel;
    const uint32_t bg_len = baseGroupLen;
    const uint32_t *actg_stretch_tab = actgStretch;
    const int32_t hmask = hashMask;

    int64_t total = (refGeneSquashlen << 2) / baseGroupStep;
    int64_t each = total / pcnt;
    int64_t remain = (total - (each * pcnt));
    uint8_t* p = this->refGeneSquash;
    bgHash = MemoryUtil::safeAlloc<BaseGroupHash>(total);
    hashBucketCnt = MemoryUtil::safeAlloc<uint32_t>(hashBuckets);
    spinlock* slocks = MemoryUtil::safeAlloc<spinlock>(hashBuckets);
    uint32_t* hb_cnt = hashBucketCnt;
    BaseGroupHash* bhash = bgHash;
    BaseGroupHash* bhash_start = bgHash;

    std::vector<std::thread> tpools;
    int64_t current, offset_start;
    int64_t *pnn = nullptr;
    for (int64_t n = 0; n < pcnt; n++) {
        current = (n + 1 == pcnt) ? (each + remain) : each; /* Keys processed by this thread */
        if ((n + 1) == pcnt) {
            gbTotal = 0;
            gbCurrent = current;
            guardBar = MemoryUtil::safeNewClass<GuardBar>(gbCurrent, gbTotal, "Building index from reference");
            guardBar->start();
            pnn = &gbTotal;
        }

        offset_start = bhash - bhash_start;

        /* bg_len is a compile-time constant here, so no capture needed. */
        tpools.push_back(std::thread([p, current, offset_start, hmask, &bhash_start,
                                      &actg_stretch_tab, &hb_cnt, &slocks, pnn]() {
            int64_t n = 0, m = 0;
            uint8_t *s = p;
            uint32_t kpos = bg_len >> 1;
            int64_t align4 = bg_len >> 2 << 2;
            uint32_t hash32, curr_bucket;
            int64_t offset = offset_start, pos;
            int64_t *pnnn = (pnn) ? pnn : (&n);
            uint64_t xsquash;

            /* Size scratch buffers from the compile-time baseGroupLen to avoid VLAs. */
            static constexpr uint32_t len_bgs = (baseGroupLen >> 2) + ((baseGroupLen & 0x3) ? 1 : 0);
            const char actg4[4] = {'A', 'C', 'T', 'G'};
            char actg_bg[baseGroupLen + 1];
            char actg_bg_pair[baseGroupLen + 1]; /* Complementary base */
            char actg_bgs[len_bgs];    /* squash base group */
            char actg_bgs_pair[len_bgs];

            for (*pnnn = 0; *pnnn < current; *pnnn = (*pnnn) + 1) {
                /* step 1 : get base group */
                for (m = 0; m < align4; m += 4) {
                    *((uint32_t *)(actg_bg + m)) = actg_stretch_tab[*s++];
                }
                switch (bg_len - align4) {
                case 0:
                    break;
                case 1:
                    m = align4;
                    *(actg_bg + m) = actg4[(((*s) >> 6) & 0x3)];
                    s++;
                    break;
                case 2:
                    m = align4;
                    *(actg_bg + m++) = actg4[(((*s) >> 6) & 0x3)];
                    *(actg_bg + m) = actg4[(((*s) >> 4) & 0x3)];
                    s++;
                    break;
                case 3:
                    m = align4;
                    *(actg_bg + m++) = actg4[(((*s) >> 6) & 0x3)];
                    *(actg_bg + m++) = actg4[(((*s) >> 4) & 0x3)];
                    *(actg_bg + m) = actg4[(((*s) >> 2) & 0x3)];
                    s++;
                    break;
                default:
                    break;
                }

                /* step 2: get base group pair */
                actgPair((uint8_t *)actg_bg_pair, (uint8_t *)actg_bg, bg_len);

                /* step 3:  save current base group with direction*/
                if (actg_bg[kpos] < actg_bg_pair[kpos]) {
                    actgSquash((uint8_t *)actg_bg_pair, bg_len, (uint8_t *)actg_bgs_pair);
                    xsquash = *((uint64_t *)(actg_bgs_pair));
                    xsquash &= 0xFCFFFFFFFFFFFFFF;
                    hash32 = (uint32_t) CityHash64((const char *)(&xsquash), len_bgs);
                    pos = offset | 0x80000000;
                } else {
                    actgSquash((uint8_t *)actg_bg, bg_len, (uint8_t *)actg_bgs);
                    xsquash = *((uint64_t *)(actg_bgs));
                    xsquash &= 0xFCFFFFFFFFFFFFFF;
                    hash32 = (uint32_t)CityHash64((const char *)(&xsquash), len_bgs);
                    pos = offset;
                }
                curr_bucket = hash32 & hmask;
                (bhash_start + offset)->hashBucket = curr_bucket;
                (bhash_start + offset)->baseGroupPos = pos;
                offset++;
                {
                    spinlock &sl = slocks[curr_bucket];
                    spin_lock(&sl);
                    hb_cnt[curr_bucket]++;
                    spin_unlock(&sl);
                }
            }
        }));

        p += (current * (baseGroupStep >> 2)); /* Advances past the bases consumed by this thread. */
        bhash += current;
    }

    for (int64_t n = 0; n < pcnt; n++) {
        if (tpools[n].joinable()) {
            tpools[n].join();
        }
    }
    free(slocks);
}

void Reference::makeIndexCalcHashTableSize(HashTable& hashTable) {
    uint32_t pcnt = this->parallel;
    /* First segment: hash buffer content and length; second: bucket length. */
    hashTable.resize(pcnt);

    int64_t total = hashBuckets;
    int64_t each = hashBuckets / pcnt;
    int64_t remain = (total - (each * pcnt));
    uint32_t* p = hashBucketCnt;

    int64_t current;
    std::vector<std::thread> tpools;
    for (uint32_t n = 0; n < pcnt; n++) {
        current = (n + 1 == pcnt) ? (each + remain) : each;

        std::pair<std::pair<uint32_t *, uint32_t>, uint32_t> &hash_buffer = hashTable[n];
        tpools.push_back(std::thread([p, current, &hash_buffer]() {
            int64_t len_hash = 0, len_bucket = 0;
            int64_t n = 0;
            uint32_t current_cnt;

            for (n = 0; n < current; n++) {
                current_cnt = *(p + n);
                len_bucket++;
                /* Multi-value buckets reserve a slot for their buffer offset. */
                len_hash += (current_cnt <= 1) ? 1 : (current_cnt + 1);
            }
            hash_buffer.first.second = len_hash;
            hash_buffer.second = len_bucket;
        }));

        p += current;
    }

    for (uint32_t n = 0; n < pcnt; n++) {
        if (tpools[n].joinable()) {
            tpools[n].join();
        }
    }
}

void Reference::makeIndexInitHashTable(const HashTable& hashTable, uint32_t* &hashBucketCurPos) {
    uint32_t hashBufflen = 0;
    uint32_t hashBucketlen = 0;
    uint32_t n;
    for (n = 0; n < hashTable.size(); n++) {
        hashBufflen += hashTable[n].first.second;
        hashBucketlen += hashTable[n].second;
    }

    hashTableBuffer = MemoryUtil::safeAlloc<uint32_t>(hashBufflen);

    int64_t total = hashBuckets;
    uint32_t pcnt = this->parallel;
    int64_t each = hashBuckets / pcnt;
    int64_t remain = (total - (each * pcnt));
    uint32_t* phbucket = hashBucketCnt;
    uint32_t* phbuff = hashTableBuffer;
    uint32_t* phbuffStart = hashTableBuffer;
    uint32_t* phbuffConflict = hashTableBuffer + hashBucketlen;
    uint32_t* pbucketNext = hashBucketCurPos;

    int64_t current;
    std::vector<std::thread> tpools;
    for (n = 0; n < pcnt; n++) {
        current = (n + 1 == pcnt) ? (each + remain) : each;
        tpools.push_back(std::thread([phbucket, phbuff, phbuffConflict, phbuffStart, pbucketNext, &current]() {
            uint32_t n = 0;
            uint32_t current_cnt;
            uint32_t *p = phbuff;
            uint32_t *pc = phbuffConflict;
            uint32_t *pn = pbucketNext;

            for (n = 0; n < current; n++) {
                current_cnt = *(phbucket + n);
                switch (current_cnt)
                {
                case 0:
                    pn++;
                    p++;
                    break;
                case 1:
                    *pn++ = p - phbuffStart; /* No conflict: bucket points directly into the hash buffer. */
                    p++;
                    break;
                default:
                    *pn++ = pc - phbuffStart;
                    *p = pc - phbuffStart; /* Conflict: bucket stores the offset of its conflict buffer. */
                    pc += current_cnt;      /* Reserve one offset per hash value. */
                    p++;
                    break;
                }
            }
        }));

        pbucketNext += current;
        phbucket += current;
        phbuff += hashTable[n].second;
        phbuffConflict += hashTable[n].first.second - hashTable[n].second;
    }

    for (n = 0; n < pcnt; n++) {
        if (tpools[n].joinable()) {
            tpools[n].join();
        }
    }
}

void Reference::makeIndexBuildHashTable(const BaseGroupHash* bgHash, uint32_t* &hashBucketCurPos) {
    uint32_t *phbuffStart, id;
    std::vector<std::thread> tpools;
    uint32_t *hb_cnt = hashBucketCnt;
    int64_t n, pcnt = this->parallel;
    uint32_t *hb_curpos = hashBucketCurPos;

    int64_t total = (refGeneSquashlen << 2) / baseGroupStep;
    const BaseGroupHash *h = (BaseGroupHash*)bgHash;
    phbuffStart = hashTableBuffer;

    for (n = 0; n < pcnt; n++) {
        id = n;
        tpools.push_back(std::thread([h, total, &phbuffStart, &hb_curpos, &hb_cnt, id, pcnt]() {
            Timer cost_ms(true);
            uint32_t n = 0, bucket, pos;

            for (n = 0; n < total; n++)
            {
                bucket = (h + n)->hashBucket;
                if ((bucket % pcnt) == id) {
                    switch (hb_cnt[bucket])
                    {
                    case 0:
                        break;
                    case 1:
                        pos = hb_curpos[bucket];
                        *(phbuffStart + pos) = (h + n)->baseGroupPos;
                        break;
                    default:
                        pos = hb_curpos[bucket];
                        *(phbuffStart + pos) = (h + n)->baseGroupPos;
                        hb_curpos[bucket]++; /* Advance the bucket cursor. */
                        break;
                    }
                }
            }
        }));
    }

    for (n = 0; n < pcnt; n++) {
        if (tpools[n].joinable()) {
            tpools[n].join();
        }
    }
}

void Reference::makeIndexSortHashTable() {
    uint32_t *phb_cnt, *phb_cnt_start;
    uint32_t *phb_buff, *phb_buff_start, offset = 0;
    int64_t each, current, remain, total;
    int64_t n, pcnt = this->parallel;
    std::vector<std::thread> tpools;

    total = hashBuckets;
    each = total / pcnt;
    remain = (total - (each * pcnt));
    phb_buff_start = phb_buff = hashTableBuffer;
    phb_cnt_start = phb_cnt = hashBucketCnt;

    for (n = 0; n < pcnt; n++) {
        current = (n + 1 == pcnt) ? (each + remain) : each;
        tpools.push_back(std::thread([phb_buff, current, phb_buff_start, &phb_cnt_start, offset]() {
            uint32_t current_cnt;
            uint32_t n, *p;
            uint32_t *pstart = phb_buff_start;

            for (n = 0; n < current; n++) {
                current_cnt = *(phb_cnt_start + offset + n);
                if (current_cnt > 1) {
                    if (current_cnt < 255) {
                        p = pstart + phb_buff[n];
                        std::sort(p, p + current_cnt, [](const uint32_t &p1, const uint32_t &p2) -> bool {
                             return p1 < p2;
                        }); // Stable ordering, avoids out-of-bounds on equal elements
                    }
                    *(phb_cnt_start + offset + n) = std::min((uint32_t)16, current_cnt);
                }
            }
        }));
        offset += current;
        phb_buff += current;
    }

    for (n = 0; n < pcnt; n++) {
        if (tpools[n].joinable()) {
            tpools[n].join();
        }
    }
}

void Reference::dumpHashTable() {
    FILE *fp = fopen("hash_table", "wb");
    if (fp == nullptr) {
        LOG_ERROR("Failed to open hash_table file for writing");
        return;
    }

    for (int32_t n = 0; n < hashBuckets; n++) {
        if (hashBucketCnt[n] <= 0) {
            continue;
        }
        fprintf(fp, "bucket %u : ", n);
        uint32_t *p = (hashBucketCnt[n] > 1) ? (hashTableBuffer + hashTableBuffer[n]) : (hashTableBuffer + n);

        for (uint32_t m = 0; m < hashBucketCnt[n]; m++) {
            fprintf(fp, "%u,", *(p + m));
        }
        fprintf(fp, "\n");
    }
    fflush(fp);
    fclose(fp);
}

void Reference::dumpSquash() {
    FILE *fp = fopen("squash.txt", "wb");
    if (fp == nullptr) {
        LOG_ERROR("Failed to open squash file for writing");
        return;
    }

    for(int64_t idx = 0; idx < refGeneSquashlen; idx++) {
        fprintf(fp, "%X", refGeneSquash[idx]);
        if (idx % 64 == 0 && idx != 0) {
            fprintf(fp,"\n");
        }
    }

    fflush(fp);
    fclose(fp);
}


uint32_t Reference::getBaseGroupLength() const {
    return this->baseGroupLen;
}

uint32_t Reference::getBaseGroupStep() const {
    return this->baseGroupStep;
}

const uint32_t* Reference::queryPosition(const uint32_t &hash, uint32_t &length) {
    uint32_t hbucket = hash & hashMask;
    length = hashBucketCnt[hbucket];
    return (length == 1) ? (hashTableBuffer + hbucket) : (hashTableBuffer + hashTableBuffer[hbucket]);
}

void Reference::updateMatchedGene(uint64_t actgPos, uint32_t matchLength) {
    if (matchLength == 0 || refGeneSquashMatched == nullptr) {
        return;   /* demand mode (-n): nothing is packed, so no matched bitmap is kept */
    }
    const uint64_t sposStart = actgPos >> 2;
    const uint64_t sposEnd = (actgPos + matchLength - 1) >> 2;
    for (uint64_t n = sposStart; n <= sposEnd; ++n) {
        refGeneSquashMatched[n].store(1, std::memory_order_relaxed);
    }
}

/* Get reference squash buffer */
const uint8_t* Reference::getSquash() const {
    if (this->refGeneSquash != nullptr) {
        return this->refGeneSquash;
    }
    if (demandMode && squashCacheState != nullptr && squashCacheState->materialized) {
        return squashCacheState->data.get();
    }
    return nullptr;
}

const uint8_t* Reference::getPackingSquash() const {
    if (this->refGeneSquash != nullptr) {
        return this->refGeneSquash;
    }
    if (demandMode && squashCacheState != nullptr) {
        return squashCacheState->data.get();
    }
    return nullptr;
}

/* Get reference squash buffer length */
int64_t Reference::getSquashLength() const {
    return this->refGeneSquashlen;
}

/* Get fasta file name */
const std::string& Reference::getFastaFileName() const {
    return this->refGeneFile;
}

/* Get fasta file content length (waits for the background checksum pass) */
int64_t Reference::getFastaLength() {
    ensureFastaInfo();
    return this->fastaLength;
}

/* Get fasta file content MD5 (waits for the background checksum pass) */
const std::string& Reference::getFastaChecksum() {
    ensureFastaInfo();
    return this->fastaChecksum;
}

/* Clear unmatched reference to zero */
void Reference::sanitizeRefSquash(int64_t startSquashPos, int64_t len) {
    const uint8_t* base = getPackingSquash();
    if (base == nullptr || refGeneSquashMatched == nullptr) {
        return;
    }
    uint8_t* squash = const_cast<uint8_t*>(base);
    uint64_t e = startSquashPos + len;
    for (uint64_t n = startSquashPos; n < e; n++) {
        if (refGeneSquashMatched[n].load(std::memory_order_relaxed)) {
            /* Matched bases always belong to a block that was loaded while
               encoding; untouched lazy blocks have no matched bits and are
               simply zeroed without being read or decoded. */
        } else {
            squash[n] = 0;
        }
    }
}

/* Reserve the full squash address space and a per-block loaded flag array.
   Each block is populated on first use; no mmap or eviction is involved. */
bool Reference::allocateLazySquash(SquashCacheState& st)
{
    if (st.squashLen <= 0 || st.blockBytes <= 0) {
        return false;
    }
    const uint64_t len = (uint64_t)st.squashLen;
    if (len > (uint64_t)std::numeric_limits<size_t>::max()) {
        return false;
    }
    const uint64_t blockBytes = (uint64_t)st.blockBytes;
    const uint64_t blocks = (len - 1) / blockBytes + 1;
    if (blocks > (uint64_t)std::numeric_limits<size_t>::max()) {
        return false;
    }
    std::unique_ptr<uint8_t[]> data(new (std::nothrow) uint8_t[(size_t)len]);
    if (!data) {
        LOG_ERROR("Memory allocation failed for lazy reference squash (%llu bytes)",
                  (unsigned long long)len);
        return false;
    }
    std::unique_ptr<SquashCacheState::BlockState[]> blockStates(
        new (std::nothrow) SquashCacheState::BlockState[(size_t)blocks]);
    if (!blockStates) {
        LOG_ERROR("Memory allocation failed for lazy reference block states (%llu blocks)",
                  (unsigned long long)blocks);
        return false;
    }
    st.data = std::move(data);
    st.blocks = std::move(blockStates);
    st.blockCount = (size_t)blocks;
    st.activeLoads = 0;
    const size_t requested = (st.source == SquashCacheState::Source::FAI_FILE) ? 4 : 8;
    st.maxConcurrentLoads = std::max<size_t>(1, std::min<size_t>((size_t)parallel, requested));
    return true;
}

/* Materialize every remaining lazy block.  Reference packing needs the full
   contiguous squash even when the data path only touched part of the reference;
   different blocks are filled in parallel using the same per-block loaders. */
bool Reference::materializeDemandSquash()
{
    if (!demandMode || squashCacheState == nullptr) {
        return refGeneSquash != nullptr;
    }
    SquashCacheState& st = *squashCacheState;
    if (st.materialized) {
        return st.data != nullptr;
    }
    if (st.data == nullptr || st.blocks == nullptr || st.blockCount == 0) {
        return false;
    }
    const size_t workers = std::max<size_t>(
        1, std::min<size_t>((size_t)parallel, st.maxConcurrentLoads));
    std::atomic<size_t> next{0};
    std::atomic<bool> ok{true};
    auto worker = [&]() {
        while (ok.load(std::memory_order_relaxed)) {
            const size_t bi = next.fetch_add(1, std::memory_order_relaxed);
            if (bi >= st.blockCount) {
                break;
            }
            if (!ensureSquashBlockLoaded(st, bi)) {
                ok.store(false, std::memory_order_relaxed);
                break;
            }
        }
    };
    std::vector<std::thread> threads;
    threads.reserve(workers - 1);
    for (size_t i = 1; i < workers; ++i) {
        threads.emplace_back(worker);
    }
    worker();
    for (auto& t : threads) {
        if (t.joinable()) {
            t.join();
        }
    }
    if (!ok.load(std::memory_order_relaxed)) {
        return false;
    }
    st.materialized = true;
    return true;
}

/* Load one demand block if needed.  Ready blocks take no lock; different blocks
   load concurrently (bounded by maxConcurrentLoads), and waiters for the same
   block sleep on that block's condition variable instead of a global mutex. */
bool Reference::ensureSquashBlockLoaded(SquashCacheState& st, size_t bi)
{
    if (st.blocks == nullptr || bi >= st.blockCount) {
        return false;
    }
    SquashCacheState::BlockState& block = st.blocks[bi];
    const uint8_t fastState = block.state.load(std::memory_order_acquire);
    if (fastState == 2) {
        return true;
    }
    if (fastState == 3) {
        return false;
    }

    std::unique_lock<std::mutex> lock(block.mutex);
    for (;;) {
        const uint8_t state = block.state.load(std::memory_order_acquire);
        if (state == 2) {
            return true;
        }
        if (state == 3) {
            return false;
        }
        if (state == 0) {
            block.state.store(1, std::memory_order_release);
            lock.unlock();
            bool loaded = false;
            {
                {
                    std::unique_lock<std::mutex> limitLock(st.loadLimitMutex);
                    st.loadLimitCv.wait(limitLock, [&st]() {
                        return st.activeLoads < st.maxConcurrentLoads;
                    });
                    st.activeLoads++;
                }
                struct ActiveLoadGuard {
                    SquashCacheState& cache;
                    ~ActiveLoadGuard() {
                        {
                            std::lock_guard<std::mutex> guard(cache.loadLimitMutex);
                            cache.activeLoads--;
                        }
                        cache.loadLimitCv.notify_one();
                    }
                } guard{st};

                const int64_t blockStart = (int64_t)bi * st.blockBytes;
                const int64_t remain = st.squashLen - blockStart;
                if (remain > 0) {
                    const size_t blen = (size_t)std::min<int64_t>(st.blockBytes, remain);
                    uint8_t* dst = st.data.get() + blockStart;
                    if (st.source == SquashCacheState::Source::FAI_FILE) {
                        loaded = loadFaiSquashBlock(st, blockStart, blen, dst);
                    } else {
                        loaded = pread(st.fd, dst, blen, st.squashOffset + blockStart) ==
                                 (ssize_t)blen;
                    }
                }
            }
            lock.lock();
            block.state.store(loaded ? 2 : 3, std::memory_order_release);
            block.done.notify_all();
            return loaded;
        }
        block.done.wait(lock, [&block]() {
            return block.state.load(std::memory_order_acquire) != 1;
        });
    }
}

/* Get ACTG bases of specified length at specified position */
bool Reference::readSquashBytes(int64_t byteOff, size_t len, uint8_t* out)
{
    PBGZ_PROF_SCOPE(pbgzprof::REF_DEMAND);
    if (!squashCacheState || out == nullptr || byteOff < 0 ||
        len == 0 || byteOff + (int64_t)len > squashCacheState->squashLen) {
        return false;
    }
    SquashCacheState& st = *squashCacheState;
    if (st.data == nullptr || st.blocks == nullptr || st.blockBytes <= 0) {
        return false;
    }
    if (st.source == SquashCacheState::Source::NI_FILE && st.fd < 0) {
        return false;
    }
    if (st.source == SquashCacheState::Source::FAI_FILE) {
        if (st.bgzf == nullptr && st.fd < 0) {
            return false;
        }
    }
    size_t done = 0;
    while (done < len) {
        const int64_t abs = byteOff + (int64_t)done;
        const uint64_t bi = (uint64_t)(abs / st.blockBytes);
        const size_t inBlock = (size_t)(abs % st.blockBytes);
        const size_t take = std::min<size_t>(len - done, (size_t)st.blockBytes - inBlock);
        if (bi >= st.blockCount) {
            return false;
        }
        if (!ensureSquashBlockLoaded(st, (size_t)bi)) {
            return false;
        }
        std::memcpy(out + done, st.data.get() + abs, take);
        done += take;
    }
    return true;
}

void Reference::squashStretchActg(uint8_t* out, uint32_t outLen, const uint8_t* p, uint32_t bitOff)
{
    uint32_t offset = 0;
    uint8_t ch = *p;
    const char actg4[4] = {'A', 'C', 'T', 'G'};
    switch (bitOff) {
    case 0: break;
    case 1:
        out[offset++] = actg4[(ch >> 4) & 0x3];
        out[offset++] = actg4[(ch >> 2) & 0x3];
        out[offset++] = actg4[ch & 0x3];
        p++;
        break;
    case 2:
        out[offset++] = actg4[(ch >> 2) & 0x3];
        out[offset++] = actg4[ch & 0x3];
        p++;
        break;
    case 3:
        out[offset++] = actg4[ch & 0x3];
        p++;
        break;
    default: break;
    }
    if (offset >= outLen) {
        return;
    }
    uint32_t lenNeed = (outLen - offset) >> 2;
    for (uint32_t n = 0; n < lenNeed; ++n) {
        *((uint32_t*)(out + offset)) = actgStretch[*p];
        offset += 4;
        p++;
    }
    if (offset >= outLen) {
        return;
    }
    lenNeed = outLen - offset;
    ch = *p;
    switch (lenNeed & 0x3) {
    case 1: out[offset++] = actg4[(ch >> 6) & 0x3]; break;
    case 2:
        out[offset++] = actg4[(ch >> 6) & 0x3];
        out[offset++] = actg4[(ch >> 4) & 0x3];
        break;
    case 3:
        out[offset++] = actg4[(ch >> 6) & 0x3];
        out[offset++] = actg4[(ch >> 4) & 0x3];
        out[offset++] = actg4[(ch >> 2) & 0x3];
        break;
    default: break;
    }
}

void Reference::squashStretch2Bits(uint8_t* out, uint32_t outLen, const uint8_t* p, uint32_t bitOff)
{
    uint32_t offset = 0;
    uint8_t ch = *p;
    switch (bitOff) {
    case 0: break;
    case 1:
        out[offset++] = (ch >> 4) & 0x3;
        out[offset++] = (ch >> 2) & 0x3;
        out[offset++] = ch & 0x3;
        p++;
        break;
    case 2:
        out[offset++] = (ch >> 2) & 0x3;
        out[offset++] = ch & 0x3;
        p++;
        break;
    case 3:
        out[offset++] = ch & 0x3;
        p++;
        break;
    default: break;
    }
    if (offset >= outLen) {
        return;
    }
    uint32_t lenNeed = (outLen - offset) >> 2;
    for (uint32_t n = 0; n < lenNeed; ++n) {
        *((uint32_t*)(out + offset)) = actgStretch2bits[*p];
        offset += 4;
        p++;
    }
    if (offset >= outLen) {
        return;
    }
    lenNeed = outLen - offset;
    ch = *p;
    switch (lenNeed & 0x3) {
    case 1: out[offset++] = (ch >> 6) & 0x3; break;
    case 2:
        out[offset++] = (ch >> 6) & 0x3;
        out[offset++] = (ch >> 4) & 0x3;
        break;
    case 3:
        out[offset++] = (ch >> 6) & 0x3;
        out[offset++] = (ch >> 4) & 0x3;
        out[offset++] = (ch >> 2) & 0x3;
        break;
    default: break;
    }
}

void Reference::getStretchActg(uint8_t *out, uint32_t outLen, uint64_t actgPos) {
    if (outLen == 0) {
        return;
    }
    const uint8_t* squash = refGeneSquash;
    if (squash == nullptr && demandMode && squashCacheState != nullptr &&
        squashCacheState->materialized) {
        squash = squashCacheState->data.get();
    }
    if (squash == nullptr) {
        if (!demandMode) {
            std::memset(out, 0, outLen);
            return;
        }
        const int64_t byteOff = (int64_t)(actgPos >> 2);
        const int64_t lastByte = (int64_t)((actgPos + (uint64_t)outLen - 1) >> 2);
        static thread_local std::vector<uint8_t> tmp;
        tmp.resize((size_t)(lastByte - byteOff + 1));
        if (!readSquashBytes(byteOff, tmp.size(), tmp.data())) {
            std::memset(out, 0, outLen);
            return;
        }
        squashStretchActg(out, outLen, tmp.data(), (uint32_t)(actgPos & 0x3));
        return;
    }
    squashStretchActg(out, outLen, squash + (actgPos >> 2), (uint32_t)(actgPos & 0x3));
}

/* Convert to ACTG based on the last 2 bits of each byte */
void Reference::getActgFrom2Bits(const uint8_t *src2Bits, uint32_t src2BitsLen, uint8_t *dstActg) {
    uint8_t *s = (uint8_t *)src2Bits, *p;
    uint32_t align4 = src2BitsLen >> 2 << 2, offset = 0;
    const uint8_t actg4[4] = {'A', 'C', 'T', 'G'};

    uint32_t n = 0;
    for ( ;n < align4; n += 4) {
        p = s + n;
        *((uint32_t *)(dstActg + offset)) = actgStretch[((*p) << 6) | ((*(p + 1)) << 4) | ((*(p + 2)) << 2) | (*(p + 3))];
        offset += 4;
    }

    if (n == src2BitsLen) {
        return;
    }

    for (; n < src2BitsLen; n++) {
        *(dstActg + offset++) = actg4[*(src2Bits + n)];
    }
}

/* Get 2-bit squash bases for the given range. */
void Reference::getStretch2Bits1Char(uint8_t *out, uint32_t outLen, uint64_t actgPos) {
    if (outLen == 0) {
        return;
    }
    const uint8_t* squash = refGeneSquash;
    if (squash == nullptr && demandMode && squashCacheState != nullptr &&
        squashCacheState->materialized) {
        squash = squashCacheState->data.get();
    }
    if (squash == nullptr) {
        if (!demandMode) {
            std::memset(out, 0, outLen);
            return;
        }
        const int64_t byteOff = (int64_t)(actgPos >> 2);
        const int64_t lastByte = (int64_t)((actgPos + (uint64_t)outLen - 1) >> 2);
        static thread_local std::vector<uint8_t> tmp;
        tmp.resize((size_t)(lastByte - byteOff + 1));
        if (!readSquashBytes(byteOff, tmp.size(), tmp.data())) {
            std::memset(out, 0, outLen);
            return;
        }
        squashStretch2Bits(out, outLen, tmp.data(), (uint32_t)(actgPos & 0x3));
        return;
    }
    squashStretch2Bits(out, outLen, squash + (actgPos >> 2), (uint32_t)(actgPos & 0x3));
}
