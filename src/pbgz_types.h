/*
 * pbgz_types.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <cstdint>   /* uint8_t/uint32_t */
#include <string>
#include <unistd.h>

/* Compression mode: archive (default) uses the high-ratio textual SAM/BAM path; fast
   uses the structured column path, quicker on BAM but trading a little ratio. */
enum {
    PBGZ_MODE_ARCHIVE = 0,
    PBGZ_MODE_FAST    = 1
};

/* Required record fields bitmask (same bit values as htslib's enum sam_fields).
   Used by library readers to skip reference-dependent columns for commands that
   only need flags/coordinates (quickcheck/idxstats/flagstat). */
#ifndef PBGZ_FIELD_QNAME
#define PBGZ_FIELD_QNAME 0x00000001u
#define PBGZ_FIELD_FLAG  0x00000002u
#define PBGZ_FIELD_RNAME 0x00000004u
#define PBGZ_FIELD_POS   0x00000008u
#define PBGZ_FIELD_MAPQ  0x00000010u
#define PBGZ_FIELD_CIGAR 0x00000020u
#define PBGZ_FIELD_RNEXT 0x00000040u
#define PBGZ_FIELD_PNEXT 0x00000080u
#define PBGZ_FIELD_TLEN  0x00000100u
#define PBGZ_FIELD_SEQ   0x00000200u
#define PBGZ_FIELD_QUAL  0x00000400u
#define PBGZ_FIELD_AUX   0x00000800u
#define PBGZ_FIELD_ALL   0x00000fffu
#endif

typedef struct PbgzParameter{
    std::string inputFile;
    bool isDecToGZ;   // Whether to decompress to GZ format
    bool isDecToBam;  // Whether to decompress SAM to BAM format
    std::string outputFile;  // 
    std::string outputDir;   // 
    std::string indexFile;   /* explicit .pbgzi path; empty = outputFile + ".pbgzi" */
    bool isOverwriteOutFile;         // Whether to force overwrite output file
    std::string referenceGenic;      // Reference genome
    std::string niIndexFile;         // Prebuilt NI index, an acceleration aid only
    std::string faiIndexFile;        // Prebuilt FAI index (CRAM-style)
    std::string gziIndexFile;        // BGZF GZI index paired with FAI
    std::string indexDir;            // -X: directory searched for NI/FAI/GZI indexes
    bool isUnpackRef;  
    uint8_t mode;              /* PBGZ_MODE_ARCHIVE or PBGZ_MODE_FAST */
    uint32_t threadNum; 
    uint8_t compressLevel;
    bool isRemoveOriginFile;    // Whether to remove source file
    uint8_t logLevel;
    std::string logFile;
    std::string refeGenePos;
    bool isMakeIndex;
    bool showHelp;
    bool showStat;
    bool verbose;
    bool statBlocks;   /* stats command: per-block table instead of data-series aggregation */

    /* Library embedding. Core code must not terminate the host process or print
       banners/statistics when these are set; CLI keeps the historical behaviour. */
    bool libraryMode;
    bool quiet;
    /* Embedded file-like writers (htslib bridge): when the input length is unknown,
       train and publish the QUAL prior before compression instead of deferring it. */
    bool eagerQualPrior;

    /* Raw BAM byte stream output for library readers (no BGZF framing, no SAM text). */
    bool rawBamOutput;

    /* Explicit source format (BlockType value), 0 = detect from inputFile.
       htslib/pipe callers have no file name to probe, so they set this. */
    uint32_t srcFileType;

    /* Fields needed by a library reader; default all. Partial masks allow
       header/flags-only commands to decode without an external reference. */
    uint32_t requiredFields;

    PbgzParameter() {
        isDecToGZ = false;
        isDecToBam = false;
        isOverwriteOutFile = false;
        isUnpackRef = false;
        mode = PBGZ_MODE_ARCHIVE;
        threadNum = sysconf(_SC_NPROCESSORS_ONLN);
        compressLevel = 5;
        isRemoveOriginFile = false;
        logLevel = 6;
        isMakeIndex = false;
        showHelp = false;
        showStat = false;
        verbose = false;
        statBlocks = false;
        libraryMode = false;
        quiet = false;
        eagerQualPrior = false;
        rawBamOutput = false;
        srcFileType = 0;
        requiredFields = PBGZ_FIELD_ALL;
    }
} PbgzParameter;


const std::string STDIN = "/dev/stdin";
const std::string STDOUT = "/dev/stdout";

const uint8_t PBGZ_VERSION_MAJOR = 2; // Major version of PBGZ file format
const uint8_t PBGZ_VERSION_MINOR = 3; // Minor version of PBGZ file format
const uint8_t PBGZ_VERSION_PATCH = 0; // Patch version

const int32_t GENE3_MAX_BASE = 1048760; // Maximum bases per FASTQ generation 3 record
const int32_t GENE2_MAX_BASE = 2048;  // Maximum bases per FASTQ generation 2 record
