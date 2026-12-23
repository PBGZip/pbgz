/*
 * qual_selector.h - encoder evaluation for the quality-value column. The column needs its own
 * path: its candidates (coder_qual, fcv2) need record-level input, and coder_qual.h cannot share
 * a translation unit with coder_fc.h.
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
#include <vector>
#include <string>

#include "preprocess_info.h"

/* One record from the sample; both evaluated candidates need this information. */
struct QualSampleRecord {
    std::string qual;   /* quality value */
    std::string seq;    /* corresponding base sequence, used by coder_qual as context */
    bool        rev;    /* strand direction, taken from bit 0x10 of FLAG, used by fcv2 to recover the cycle index */
};

/* Mean record length at which a file counts as long-read; fcv2 is dropped at or above it. */
extern const uint32_t QUAL_LONG_READ_LEN;

class QualSelector {
public:
    /* Trial-compress the candidates on the sampled records and return the smallest. freqByByte
       counts quality-value occurrences by raw byte value. priorTree selects the fcv2 Huffman
       tree the real encoder will use: the QUAL prior is trained from raw counts, so when a prior
       will be written the trial must use counts; without a prior the encoder uses rank weights.
       Returns SKIPPED for a too-small sample and FAILED when no candidate runs; both leave the
       caller's default encoder in place. */
    static FieldCodecSelection select(const std::vector<QualSampleRecord>& records,
                                      const std::vector<uint32_t>& freqByByte,
                                      uint8_t compressLevel = 5,
                                      bool priorTree = false,
                                      bool targetScenario = false);

    /* Same, with the candidate set given by the caller (how the FASTQ QUAL column is evaluated). */
    static FieldCodecSelection select(const std::vector<QualSampleRecord>& records,
                                      const std::vector<uint32_t>& freqByByte,
                                      uint8_t compressLevel,
                                      const std::vector<CoderType>& candidates,
                                      bool priorTree = false,
                                      bool targetScenario = false);
};
