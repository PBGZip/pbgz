/*
 * option_strip.h - shared OPTION strip builder for the SAM and BAM archive paths.
 */
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

/* One tag segment of one record.  `value` points at the raw value bytes (BAM binary
   form or SAM text form); `valueHasNul` marks the trailing NUL of a BAM Z/H value. */
struct OptionSegView {
    const uint8_t* name = nullptr;   /* 2 tag bytes */
    char type = 0;
    const uint8_t* value = nullptr;
    uint32_t valueLen = 0;
    bool valueHasNul = false;
};

struct OptionStripResult {
    std::vector<std::vector<std::pair<std::string, std::string>>> sequences;
    std::vector<uint8_t> sidx;        /* varint sequence id per record */
    std::vector<uint8_t> valueTyped;
    std::vector<uint8_t> valueText;
    bool typedOk = true;
};

/* Build the SAM-style strip payloads: per-record sequence table + index, typed value
   stream (ints zigzag, Z/H without NUL) and text value stream (tab separated, record
   terminated by newline).  Returns false only on malformed input. */
bool buildOptionStrip(const std::vector<std::vector<OptionSegView>>& records,
                      OptionStripResult& out);
