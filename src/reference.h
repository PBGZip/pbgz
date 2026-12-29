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

#pragma once

#include <atomic>
#include <condition_variable>
#include <stdint.h>
#include <string>
#include <memory>
#include <thread>
#include <vector>
#include <json/json.h>
#include <map>
#include <mutex>
#include "utils/guard_bar.h"
#include "utils/checksum.h"
#include "io_wrapper.h"

typedef std::vector<std::pair<std::pair<uint32_t*, uint32_t>, uint32_t>> HashTable;
typedef std::pair<std::pair<int64_t, uint8_t*>, std::pair<int64_t, int64_t>> RefeInfo;

class Reference {
private:
    typedef struct {
        uint32_t baseGroupPos;
        uint32_t hashBucket;
    } BaseGroupHash;

public:
    Reference(const std::string& fasqaName, uint32_t threadNum,
              ChecksumType checksumType = ChecksumType::FarmHash128);

    virtual ~Reference();

    /// @brief Create the index table.
    bool makeIndex();

    /// @brief Load the reference squash without building the hash table.
    bool makeSquashIndex();

    /// @brief Query reference position info for a hash value.
    const uint32_t* queryPosition(const uint32_t &hash, uint32_t &length);

    /// @brief Get the base group length.
    uint32_t getBaseGroupLength() const;

    /// @brief Get the base group step.
    uint32_t getBaseGroupStep() const;

    /// @brief Get the compressed reference genome buffer.
    const uint8_t* getSquash() const;

    /// @brief Get the compressed reference data length.
    int64_t getSquashLength() const;

    /// @brief Get the FASTA file name.
    const std::string& getFastaFileName() const;

    /// @brief Get the FASTA file length. Waits for the background checksum pass if needed.
    int64_t getFastaLength();

    /// @brief Get the FASTA checksum. Waits for the background checksum pass if needed.
    const std::string& getFastaChecksum();

    /// @brief Algorithm used by getFastaChecksum().
    ChecksumType getFastaChecksumType() const { return fastaChecksumType; }

    /// @brief True when the reference was loaded from an NI index (no FASTA file pass ran).
    bool loadedFromNiFile() const { return loadedFromNi; }

    /// @brief True when the reference was loaded from an FAI/GZI index.
    bool loadedFromFaiFile() const { return loadedFromFai; }

    /* One FASTA record's name, base offset and length in the concatenated reference. */
    struct SequenceSpan {
        std::string name;
        uint64_t offset;
        uint64_t length;

        SequenceSpan(const std::string& n, uint64_t o, uint64_t l = 0)
            : name(n), offset(o), length(l) {}
    };

    /// @brief Per-record names and base offsets of the FASTA.
    const std::vector<SequenceSpan>& getSequences() const { return refSequences; }

    /// @brief Zero unmatched squash bytes in the given range.
    void sanitizeRefSquash(int64_t startPos, int64_t length);

    /// @brief Mark the given base range of the reference as matched.
    void updateMatchedGene(uint64_t actgPos, uint32_t matchLength);

    /// @brief Build an NI index file from the FASTA at the given path.
    bool makeNiFile(const std::string& niFile);

    /// @brief Set a prebuilt NI index to load instead of re-reading the FASTA.
    void setNiFile(const std::string& niFile) { niIndexFile = niFile; }

    /// @brief Set a prebuilt FAI index (CRAM-style) and optional GZI index.
    void setFaiFile(const std::string& faiFile) { faiIndexFile = faiFile; }
    void setGziFile(const std::string& gziFile) { gziIndexFile = gziFile; }

    /// @brief Return true when a path holds a FASTA .fai index.
    static bool isFaiFile(const std::string& file);

    /// @brief Demand mode: lazily fill a full-size squash buffer from NI/FAI and skip the
    ///        whole-payload checksum / matched array.  Used when -n (the reference is not
    ///        packed into the archive).  Each load block is read at most once; no mmap.
    void setDemandMode(bool on) { demandMode = on; }
    bool isDemandMode() const { return demandMode; }
    /* Keep the matched-position bitmap in demand mode (needed when the reference
       is packed into the archive and unmatched bases are sanitized at pack time). */
    void setDemandTrackMatched(bool on) { demandTrackMatched = on; }

    /* Load every remaining lazy block and publish the full squash to getSquash().
       Used by streaming/header reference packing without -n; safe to call multiple times. */
    bool materializeDemandSquash();

    /* Direct access to the packed squash buffer for tail packing: blocks that were
       never touched in demand mode are left unloaded and will be zeroed by
       sanitizeRefSquash() using the matched bitmap. */
    const uint8_t* getPackingSquash() const;

    /// @brief Load compressed reference data from an NI file.
    bool loadFromNiFile(const std::string& niFile);

    /// @brief Demand variant: read only the metadata (and NI v2 index), reserve the full
    ///        squash lazily, and fill each block on first use.
    bool loadFromNiFileDemand(const std::string& niFile);

    /// @brief Demand load backed by a FAI (and GZI for BGZF FASTA) index.
    bool loadFromFaiFileDemand(const std::string& faiFile, const std::string& gziFile);

    /// @brief Return true when a path holds a pbgz NI index.
    static bool isNiFile(const std::string& file);

    /// @brief Build the squash buffer in memory from the FASTA file.
    bool initSquashFromFasta();

    /// @brief Fill refSequences (names/offsets/lengths) from the FASTA alone.
    bool loadSequenceSpansFromFasta();

    /// @brief Allocate the compressed-data buffer of the given length.
    uint8_t* initSquashByStream(int64_t squashLength);

    /// @brief Get ACTG bases for the given position range.
    void getStretchActg(uint8_t* out, uint32_t outLength, uint64_t actgPos);

    /// @brief Get 2-bit encoded bases for the given position range.
    void getStretch2Bits1Char(uint8_t* out, uint32_t outLength, uint64_t actgPos);

    /* Copyout helpers shared by the flat and demand paths. */
    void squashStretch2Bits(uint8_t* out, uint32_t outLen, const uint8_t* p, uint32_t bitOff);
    void squashStretchActg(uint8_t* out, uint32_t outLen, const uint8_t* p, uint32_t bitOff);

    /// @brief Convert 2-bit encoded data to ACTG characters.
    void getActgFrom2Bits(const uint8_t* src2Bit, uint32_t src2BitsLen, uint8_t* dstActg);

    /// @brief Debug: dump the hash table to the "hash_table" file.
    void dumpHashTable();

    void dumpSquash();

    /// @brief Return true if the file is in gzip format.
    bool isGzipFile(const std::string& fileName);

    /// @brief Create an IOReader for the file based on type and hardware support.
    std::unique_ptr<IOReader> createIOReader(const std::string& fileName);

private:
    /// @brief Validate the reference parameters.
    int32_t referencCheck();

    /// @brief Load the reference squash and allocate the matched buffer.
    bool loadSquashAndMatched();

    /// @brief Extract base groups and compute their hashes.
    void makeIndexFetchBaseGroup(BaseGroupHash *&bgHash);

    /// @brief Compute hash table size and per-bucket element counts.
    void makeIndexCalcHashTableSize(HashTable &hashTable);

    /// @brief Initialize the hash table layout.
    void makeIndexInitHashTable(const HashTable& hashTable, uint32_t* &hashBucketCurPos);

    /// @brief Fill the hash table with base group positions.
    void makeIndexBuildHashTable(const BaseGroupHash* bgHash, uint32_t* &hashBucketCurPos);

    /// @brief Sort positions within each bucket.
    void makeIndexSortHashTable();

private:
    /// @brief Compute the FASTA checksum and length with the selected algorithm.
    static void calculateReferenceChecksum(const std::string& refGeneFile,
                                           ChecksumType type,
                                           std::string& refGeneHash,
                                           int64_t& refGeneLen,
                                           int64_t forcedTotalLen = -1);

    /// @brief Join the background checksum thread (if any) and publish its result.
    void ensureFastaInfo();

    /// @brief Write the NI file header.
    bool writeNiFileHeader(DefaultFileWriter& niWriter, int64_t& offset);

    /// @brief Process the FASTA and write compressed data to the NI file.
    bool writeNiFile(const std::string& niFile);
    /// @brief Generate and write metadata to the NI file.
    bool writeNiFileMetadata(DefaultFileWriter& niWriter, ChecksumType niChecksumType,
                             const std::string& niDataHash, ChecksumType refeChecksumType,
                             const std::string& refeHash, int64_t refGeneLen);

    /// @brief Rewrite an old NI file so it carries the contig list.
    bool rewriteNiFileWithContigNames(const std::string& niFile, ChecksumType niChecksumType,
                                      const std::string& niDataHash);

private:
    // Progress bar
    GuardBar* guardBar;
    int64_t gbCurrent;
    int64_t gbTotal;

    // FASTA checksum and the algorithm that produced it
    std::string fastaChecksum;
    ChecksumType fastaChecksumType;
    bool loadedFromNi = false;
    // FASTA file content length
    int64_t fastaLength;
    /* Background FASTA checksum pass, started with the squash build and joined lazily. It sits
       behind a shared handle so Reference stays copy-constructible (the tests return it by value
       and rely on copy elision; a live std::thread would make the copy constructor unavailable). */
    struct ChecksumJob {
        std::thread thread;
        std::string value;
        int64_t len = 0;
        bool joined = false;
    };
    std::shared_ptr<ChecksumJob> checksumJob;
    // Per-record names and base offsets; empty when built from an NI index.
    std::vector<SequenceSpan> refSequences;
    // Base-group key length; must be odd.
    static constexpr uint32_t baseGroupLen = 31;
    // Base step when building index table
    const uint32_t baseGroupStep = 32;
    // Concurrency level
    uint32_t parallel;

    // Hash table information
    // Element count for each hash bucket
    uint32_t* hashBucketCnt;

    // Buffer of reference genome base positions
    uint32_t* hashTableBuffer;

    // Reference genome file
    std::string refGeneFile;

    // Optional prebuilt index; empty means parse refGeneFile
    std::string niIndexFile;
    std::string faiIndexFile;
    std::string gziIndexFile;
    bool loadedFromFai = false;

    // FAI records in FASTA order, aligned with refSequences.
    struct FaiSequenceInfo {
        uint64_t length = 0;
        uint64_t offset = 0;       // uncompressed byte offset to the first base
        uint64_t lineBases = 0;    // bases per line
        uint64_t lineBytes = 0;    // bytes per line including line ending
    };
    std::vector<FaiSequenceInfo> faiSequences;

    // Buffer for reference gene ACTG encoding
    uint8_t* refGeneSquash;

    // Length of the reference encoding buffer
    int64_t refGeneSquashlen;

    // Demand (seek+read) state for an NI/FAI-backed reference.  Kept behind a
    // shared_ptr so Reference stays copy-constructible (the tests return it by value).
    // The full squash address space is reserved once, but each load block is
    // read/decoded only on first use and is never evicted.  This keeps random
    // access (e.g. queryname-ordered SAM/BAM) bounded by one read per block
    // without requiring mmap.
    bool demandMode = false;
    bool demandTrackMatched = false;
    struct SquashCacheState {
        enum class Source { NI_FILE, FAI_FILE };
        Source source = Source::NI_FILE;
        int fd = -1;
        BGZF* bgzf = nullptr;
        int64_t squashOffset = 0;
        int64_t squashLen = 0;
        int64_t blockBytes = 4LL << 20;   /* 4 MB squash = 16M bases per load block */
        /* Each block has its own state/mutex so different blocks can be loaded in
           parallel while the same block is only loaded once.  Ready blocks are
           read without taking any lock (acquire load of state == 2). */
        struct BlockState {
            std::atomic<uint8_t> state;
            std::mutex mutex;
            std::condition_variable done;
            BlockState() : state(0) {}
        };
        std::unique_ptr<uint8_t[]> data;
        std::unique_ptr<BlockState[]> blocks;
        size_t blockCount = 0;
        bool materialized = false;
        /* Bound concurrent block decodes so 16 compression workers do not
           allocate 16 large FAI scratch buffers at once. */
        std::mutex loadLimitMutex;
        std::condition_variable loadLimitCv;
        size_t activeLoads = 0;
        size_t maxConcurrentLoads = 1;
        std::mutex bgzfMutex;
        ~SquashCacheState();
    };
    std::shared_ptr<SquashCacheState> squashCacheState;
    bool allocateLazySquash(SquashCacheState& st);
    bool ensureSquashBlockLoaded(SquashCacheState& st, size_t bi);
    bool readSquashBytes(int64_t byteOff, size_t len, uint8_t* out);
    bool loadFromFaiFile(const std::string& faiFile, const std::string& gziFile, bool demand);
    bool loadFaiSquashBlock(SquashCacheState& st, int64_t byteOff, size_t len, uint8_t* out);
    bool readFaiSequenceRange(SquashCacheState& st, size_t seqIndex, uint64_t offset,
                              size_t len, uint8_t* out, std::unique_ptr<uint8_t[]>& rawScratch,
                              size_t& rawCapacity);
    bool resolveFaiGziPath();

    // One byte per squash byte, set to 1 once covered by a read; written by worker threads.
    std::atomic<uint8_t>* refGeneSquashMatched;

    // Corresponding length
    uint64_t refGeneSquashMatchedlen;

    // ACTG hash information
    const int32_t hashBuckets = (32 << 20); // 32M

    // Mask corresponding to hash buckets
    const int32_t hashMask = hashBuckets - 1;

    // 1 byte squashed actg stretch to 4 actg
    const uint32_t actgStretch[256] = {
        0x41414141, 0x43414141, 0x54414141, 0x47414141, 0x41434141, 0x43434141, 0x54434141, 0x47434141, 0x41544141, 0x43544141, 0x54544141, 0x47544141, 0x41474141, 0x43474141, 0x54474141, 0x47474141,
        0x41414341, 0x43414341, 0x54414341, 0x47414341, 0x41434341, 0x43434341, 0x54434341, 0x47434341, 0x41544341, 0x43544341, 0x54544341, 0x47544341, 0x41474341, 0x43474341, 0x54474341, 0x47474341,
        0x41415441, 0x43415441, 0x54415441, 0x47415441, 0x41435441, 0x43435441, 0x54435441, 0x47435441, 0x41545441, 0x43545441, 0x54545441, 0x47545441, 0x41475441, 0x43475441, 0x54475441, 0x47475441,
        0x41414741, 0x43414741, 0x54414741, 0x47414741, 0x41434741, 0x43434741, 0x54434741, 0x47434741, 0x41544741, 0x43544741, 0x54544741, 0x47544741, 0x41474741, 0x43474741, 0x54474741, 0x47474741,
        0x41414143, 0x43414143, 0x54414143, 0x47414143, 0x41434143, 0x43434143, 0x54434143, 0x47434143, 0x41544143, 0x43544143, 0x54544143, 0x47544143, 0x41474143, 0x43474143, 0x54474143, 0x47474143,
        0x41414343, 0x43414343, 0x54414343, 0x47414343, 0x41434343, 0x43434343, 0x54434343, 0x47434343, 0x41544343, 0x43544343, 0x54544343, 0x47544343, 0x41474343, 0x43474343, 0x54474343, 0x47474343,
        0x41415443, 0x43415443, 0x54415443, 0x47415443, 0x41435443, 0x43435443, 0x54435443, 0x47435443, 0x41545443, 0x43545443, 0x54545443, 0x47545443, 0x41475443, 0x43475443, 0x54475443, 0x47475443,
        0x41414743, 0x43414743, 0x54414743, 0x47414743, 0x41434743, 0x43434743, 0x54434743, 0x47434743, 0x41544743, 0x43544743, 0x54544743, 0x47544743, 0x41474743, 0x43474743, 0x54474743, 0x47474743,
        0x41414154, 0x43414154, 0x54414154, 0x47414154, 0x41434154, 0x43434154, 0x54434154, 0x47434154, 0x41544154, 0x43544154, 0x54544154, 0x47544154, 0x41474154, 0x43474154, 0x54474154, 0x47474154,
        0x41414354, 0x43414354, 0x54414354, 0x47414354, 0x41434354, 0x43434354, 0x54434354, 0x47434354, 0x41544354, 0x43544354, 0x54544354, 0x47544354, 0x41474354, 0x43474354, 0x54474354, 0x47474354,
        0x41415454, 0x43415454, 0x54415454, 0x47415454, 0x41435454, 0x43435454, 0x54435454, 0x47435454, 0x41545454, 0x43545454, 0x54545454, 0x47545454, 0x41475454, 0x43475454, 0x54475454, 0x47475454,
        0x41414754, 0x43414754, 0x54414754, 0x47414754, 0x41434754, 0x43434754, 0x54434754, 0x47434754, 0x41544754, 0x43544754, 0x54544754, 0x47544754, 0x41474754, 0x43474754, 0x54474754, 0x47474754,
        0x41414147, 0x43414147, 0x54414147, 0x47414147, 0x41434147, 0x43434147, 0x54434147, 0x47434147, 0x41544147, 0x43544147, 0x54544147, 0x47544147, 0x41474147, 0x43474147, 0x54474147, 0x47474147,
        0x41414347, 0x43414347, 0x54414347, 0x47414347, 0x41434347, 0x43434347, 0x54434347, 0x47434347, 0x41544347, 0x43544347, 0x54544347, 0x47544347, 0x41474347, 0x43474347, 0x54474347, 0x47474347,
        0x41415447, 0x43415447, 0x54415447, 0x47415447, 0x41435447, 0x43435447, 0x54435447, 0x47435447, 0x41545447, 0x43545447, 0x54545447, 0x47545447, 0x41475447, 0x43475447, 0x54475447, 0x47475447,
        0x41414747, 0x43414747, 0x54414747, 0x47414747, 0x41434747, 0x43434747, 0x54434747, 0x47434747, 0x41544747, 0x43544747, 0x54544747, 0x47544747, 0x41474747, 0x43474747, 0x54474747, 0x47474747};

    // 1 byte squashed actg stretch to 4 2bits
    const uint32_t actgStretch2bits[256] = {
        0x00000000, 0x01000000, 0x02000000, 0x03000000, 0x00010000, 0x01010000, 0x02010000, 0x03010000, 0x00020000, 0x01020000, 0x02020000, 0x03020000, 0x00030000, 0x01030000, 0x02030000, 0x03030000,
        0x00000100, 0x01000100, 0x02000100, 0x03000100, 0x00010100, 0x01010100, 0x02010100, 0x03010100, 0x00020100, 0x01020100, 0x02020100, 0x03020100, 0x00030100, 0x01030100, 0x02030100, 0x03030100,
        0x00000200, 0x01000200, 0x02000200, 0x03000200, 0x00010200, 0x01010200, 0x02010200, 0x03010200, 0x00020200, 0x01020200, 0x02020200, 0x03020200, 0x00030200, 0x01030200, 0x02030200, 0x03030200,
        0x00000300, 0x01000300, 0x02000300, 0x03000300, 0x00010300, 0x01010300, 0x02010300, 0x03010300, 0x00020300, 0x01020300, 0x02020300, 0x03020300, 0x00030300, 0x01030300, 0x02030300, 0x03030300,
        0x00000001, 0x01000001, 0x02000001, 0x03000001, 0x00010001, 0x01010001, 0x02010001, 0x03010001, 0x00020001, 0x01020001, 0x02020001, 0x03020001, 0x00030001, 0x01030001, 0x02030001, 0x03030001,
        0x00000101, 0x01000101, 0x02000101, 0x03000101, 0x00010101, 0x01010101, 0x02010101, 0x03010101, 0x00020101, 0x01020101, 0x02020101, 0x03020101, 0x00030101, 0x01030101, 0x02030101, 0x03030101,
        0x00000201, 0x01000201, 0x02000201, 0x03000201, 0x00010201, 0x01010201, 0x02010201, 0x03010201, 0x00020201, 0x01020201, 0x02020201, 0x03020201, 0x00030201, 0x01030201, 0x02030201, 0x03030201,
        0x00000301, 0x01000301, 0x02000301, 0x03000301, 0x00010301, 0x01010301, 0x02010301, 0x03010301, 0x00020301, 0x01020301, 0x02020301, 0x03020301, 0x00030301, 0x01030301, 0x02030301, 0x03030301,
        0x00000002, 0x01000002, 0x02000002, 0x03000002, 0x00010002, 0x01010002, 0x02010002, 0x03010002, 0x00020002, 0x01020002, 0x02020002, 0x03020002, 0x00030002, 0x01030002, 0x02030002, 0x03030002,
        0x00000102, 0x01000102, 0x02000102, 0x03000102, 0x00010102, 0x01010102, 0x02010102, 0x03010102, 0x00020102, 0x01020102, 0x02020102, 0x03020102, 0x00030102, 0x01030102, 0x02030102, 0x03030102,
        0x00000202, 0x01000202, 0x02000202, 0x03000202, 0x00010202, 0x01010202, 0x02010202, 0x03010202, 0x00020202, 0x01020202, 0x02020202, 0x03020202, 0x00030202, 0x01030202, 0x02030202, 0x03030202,
        0x00000302, 0x01000302, 0x02000302, 0x03000302, 0x00010302, 0x01010302, 0x02010302, 0x03010302, 0x00020302, 0x01020302, 0x02020302, 0x03020302, 0x00030302, 0x01030302, 0x02030302, 0x03030302,
        0x00000003, 0x01000003, 0x02000003, 0x03000003, 0x00010003, 0x01010003, 0x02010003, 0x03010003, 0x00020003, 0x01020003, 0x02020003, 0x03020003, 0x00030003, 0x01030003, 0x02030003, 0x03030003,
        0x00000103, 0x01000103, 0x02000103, 0x03000103, 0x00010103, 0x01010103, 0x02010103, 0x03010103, 0x00020103, 0x01020103, 0x02020103, 0x03020103, 0x00030103, 0x01030103, 0x02030103, 0x03030103,
        0x00000203, 0x01000203, 0x02000203, 0x03000203, 0x00010203, 0x01010203, 0x02010203, 0x03010203, 0x00020203, 0x01020203, 0x02020203, 0x03020203, 0x00030203, 0x01030203, 0x02030203, 0x03030203,
        0x00000303, 0x01000303, 0x02000303, 0x03000303, 0x00010303, 0x01010303, 0x02010303, 0x03010303, 0x00020303, 0x01020303, 0x02020303, 0x03020303, 0x00030303, 0x01030303, 0x02030303, 0x03030303};

};
