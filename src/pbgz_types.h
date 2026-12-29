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

/* Compression mode: default uses the high-ratio textual SAM/BAM path; fast uses the
   structured column path, quicker on BAM but trading a little ratio.  archive is
   reserved for a future profile and is not implemented (and not accepted by the CLI). */
enum {
    PBGZ_MODE_DEFAULT = 0,
    PBGZ_MODE_FAST    = 1,
    PBGZ_MODE_ARCHIVE = 2   /* reserved, not implemented */
};

typedef struct PbgzParameter{
    std::string inputFile;
    bool isDecToGZ;   // Whether to decompress to GZ format
    bool isDecToBam;  // Whether to decompress SAM to BAM format
    std::string outputFile;  // 
    std::string outputDir;   // 
    bool isOverwriteOutFile;         // Whether to force overwrite output file
    std::string referenceGenic;      // Reference genome
    std::string niIndexFile;         // Prebuilt NI index, an acceleration aid only
    std::string faiIndexFile;        // Prebuilt FAI index (CRAM-style)
    std::string gziIndexFile;        // BGZF GZI index paired with FAI
    std::string indexDir;            // -X: directory searched for NI/FAI/GZI indexes
    bool isUnpackRef;  
    uint8_t mode;              /* PBGZ_MODE_DEFAULT or PBGZ_MODE_FAST; archive reserved */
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

    PbgzParameter() {
        isDecToGZ = false;
        isDecToBam = false;
        isOverwriteOutFile = false;
        isUnpackRef = false;
        mode = PBGZ_MODE_DEFAULT;
        threadNum = sysconf(_SC_NPROCESSORS_ONLN);
        compressLevel = 5;
        isRemoveOriginFile = false;
        logLevel = 6;
        isMakeIndex = false;
        showHelp = false;
        showStat = false;
        verbose = false;
    }
} PbgzParameter;


const std::string STDIN = "/dev/stdin";
const std::string STDOUT = "/dev/stdout";

const uint8_t PBGZ_VERSION_MAJOR = 2; // Major version of PBGZ file format
const uint8_t PBGZ_VERSION_MINOR = 2; // Minor version of PBGZ file format
const uint8_t PBGZ_VERSION_PATCH = 0; // Patch version

const int32_t GENE3_MAX_BASE = 1048760; // Maximum bases per FASTQ generation 3 record
const int32_t GENE2_MAX_BASE = 2048;  // Maximum bases per FASTQ generation 2 record
