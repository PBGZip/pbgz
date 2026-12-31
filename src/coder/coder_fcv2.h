/*
 * coder_fcv2.h - quality-value context-mixing coder for the SAM QUAL column.
 *
 * Builds several probability models of differing granularity per quality
 * symbol, mixes their predictions in the log-odds domain and feeds a binary
 * range coder. The interface is per record (strand and read length are
 * record-level). The implementation lives in the .cpp so this header can avoid
 * including fc/rangecoder.h (name clash with clr.h's RangeCoder).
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
#include <memory>
#include <vector>

#include "coder_io.h"

class fcv2_impl;

/*
 * Mixing models used by fcv2: m0..m4, always all five. The count is fixed and
 * is not carried in the stream header.
 */
const int FCV2_MODEL_COUNT = 5;

/* Huffman tree cap of the value alphabet; the coder's internal TREE_CAP. */
const int FCV2_TREE_CAP = 64;
/* Wide-alphabet streams encode symbols beyond the Huffman cap through a
   reserved escape leaf plus an order-0 extra-symbol tree.  The byte-oriented
   quality alphabet has at most 256 values. */
const int FCV2_MAX_ALPHA = 256;
const int FCV2_ESCAPE_LEAF = FCV2_TREE_CAP - 1;

/*
 * fcv2 stream header version, written as the stream's first symbol. Bump when
 * the parameter set, their order or the model layout changes.
 */
const uint8_t FCV2_STREAM_VERSION = 3;

/* Stream version used when the non-default counter-adaptation schedule is
   selected.  Version 3 stays byte-identical for the shipped schedule; version 4
   appends the mode byte. */
const uint8_t FCV2_STREAM_VERSION_TUNED = 4;

/* Wide-alphabet / long-read stream version: supports alpha up to 256 via an
   escape leaf and a cycle-wrap flag for reads longer than cycleMax. */
const uint8_t FCV2_STREAM_VERSION_LONG = 5;

/*
 * Parameter tiers of the fcv2 context model; chosen per data by QualSelector
 * and read back from the stream header.
 *   cycleMax / cycleBucket  position context upper bound and bin count
 *   prevShift               right shift quantizing the predecessor value in m3
 *   useDedup                enable adjacent duplicate read dedup
 */
struct Fcv2Cfg {
    int  cycleMax    = 96;
    int  cycleBucket = 16;
    int  prevShift   = 1;
    bool useDedup    = false;
    /* Counter-adaptation schedule: 0 = shipped, 1 = faster steady state. */
    int  counterMode = 0;
    /* Long-read cycle handling: wrap the read position modulo cycleMax instead
       of clamping every position >= cycleMax to the last bin. */
    bool cycleWrap   = false;

    bool operator==(const Fcv2Cfg& o) const
    {
        return cycleMax == o.cycleMax && cycleBucket == o.cycleBucket &&
               prevShift == o.prevShift && useDedup == o.useDedup &&
               counterMode == o.counterMode && cycleWrap == o.cycleWrap;
    }
    bool operator!=(const Fcv2Cfg& o) const { return !(*this == o); }
};

/*
 * The QUAL context presets worth trial-compressing against each other; the
 * selector trials them and keeps the smallest. minVolumeTier is the
 * levelVolumeTier() from which trialling the preset is worth the time. The
 * model count is fixed at FCV2_MODEL_COUNT for every preset.
 */
struct Fcv2Preset {
    const char* name;
    int         minVolumeTier;
    Fcv2Cfg     cfg;
};

const int FCV2_PRESET_COUNT = 3;

/* The three measured presets: ultra, ultra-80 and fine. */
const Fcv2Preset FCV2_PRESETS[FCV2_PRESET_COUNT] = {
    { "ultra",    0, { 96,  4, 0, false } },
    { "ultra-80", 0, { 80,  4, 0, false } },
    { "fine",     3, { 96, 24, 0, false } },
};

/* The name of a configuration, or nullptr when it is not one of the presets. */
inline const char* fcv2PresetName(const Fcv2Cfg& cfg)
{
    for (int i = 0; i < FCV2_PRESET_COUNT; ++i) {
        const Fcv2Cfg& p = FCV2_PRESETS[i].cfg;
        if (cfg.cycleMax == p.cycleMax && cfg.cycleBucket == p.cycleBucket &&
            cfg.prevShift == p.prevShift && cfg.useDedup == p.useDedup &&
            cfg.counterMode == p.counterMode && cfg.cycleWrap == p.cycleWrap) {
            return FCV2_PRESETS[i].name;
        }
    }
    return nullptr;
}

/*
 * The alphabet is data-derived: only the quality values that occur in the block
 * are admitted. Short alphabets keep ascending byte order; wide alphabets
 * (> FCV2_TREE_CAP) are ordered by descending frequency and encode the symbols
 * beyond the first FCV2_TREE_CAP-1 through the reserved escape leaf.
 */
class coder_fcv2 {
public:
    /*
     * freqTable passes the occurrence counts of the quality values, indexed by
     * symbol value (raw byte minus '!'), and is used to build the Huffman tree.
     * It improves speed but not the compression ratio.
     */
    coder_fcv2(coder_io* io, const std::vector<uint32_t>& freqTable);

    /*
     * Whether the stream's alphabet contains this quality byte; a value outside
     * it cannot be coded (encoding one fails with coder_io::IO_UNCODABLE).
     */
    bool coversByte(uint8_t b) const;

    /* Version taking context parameter tiers; cfg is written to the stream header. */
    coder_fcv2(coder_io* io, const std::vector<uint32_t>& freqTable, const Fcv2Cfg& cfg);

    /*
     * Creates a coder from a previously exported model snapshot. modelLoaded
     * reports whether the snapshot validated; on failure the model built from
     * freqTable stays in place.
     */
    coder_fcv2(coder_io* io, const std::vector<uint32_t>& freqTable,
               const std::vector<uint8_t>& modelBlob, bool* modelLoaded);

    /* Version taking context parameter tiers + a prior snapshot. */
    coder_fcv2(coder_io* io, const std::vector<uint32_t>& freqTable, const Fcv2Cfg& cfg,
               const std::vector<uint8_t>& modelBlob, bool* modelLoaded);
    ~coder_fcv2();

    /*
     * Exports the currently learned model. Returns false if there is no valid
     * alphabet to export or the output buffer could not be allocated.
     */
    bool export_model(std::vector<uint8_t>& out) const;

    /*
     * This coder needs the length and strand of every record; only the QUAL
     * column of an aligned SAM can provide these. The applicability check lives
     * in CoderFactory::coderSupports.
     */

    /*
     * Encodes one record of quality values. rev comes from FLAG's 0x10 bit and
     * recovers the true sequencing-cycle index. seq is the base sequence used
     * as the condition for the base context model; nullptr falls into the
     * "unknown" bin.
     */
    void encode_record(const uint8_t* qual, uint32_t len, bool rev,
                       const uint8_t* seq = nullptr, uint32_t seqLen = 0);

    /* Update the adaptive model for one record without emitting range-coded
       bytes.  Used only for prior training, whose compressed output is
       discarded; the resulting model snapshot is identical to encode_record. */
    void train_record(const uint8_t* qual, uint32_t len, bool rev,
                      const uint8_t* seq = nullptr, uint32_t seqLen = 0);

    /* End of encoding; returns the number of bytes written to io. */
    int32_t encode_flush();

    /*
     * Decodes one record of quality values into dst. The strand is read from
     * the stream; seq is the base sequence used as the condition for the base
     * context model and must agree with the encoding side.
     */
    int32_t decode_record(uint8_t* dst, uint32_t len,
                          const uint8_t* seq = nullptr, uint32_t seqLen = 0);

    /* Called once before decoding; reads the stream header. */
    int32_t begin_decode();

private:
    std::unique_ptr<fcv2_impl> impl;

    coder_fcv2(const coder_fcv2&) = delete;
    coder_fcv2& operator=(const coder_fcv2&) = delete;
};
