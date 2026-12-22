/*
 * genomic_region.h - Shared genomic region parsing and overlap test for -p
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

#pragma once

#include <cstdint>
#include <limits>
#include <string>

/*
 * A -p region in samtools/CRAM syntax:
 *   chr             whole chromosome
 *   chr:start       start through end of chromosome
 *   chr:start-end   inclusive 1-based interval
 *   chr:start-      start through end of chromosome
 *   chr:-end        1 through end
 *
 * Records are selected when their aligned reference span overlaps the interval,
 * matching htslib's region-query behavior (not merely a POS range check).
 */
struct GenomicRegion {
    std::string chrom;
    uint32_t begin = 0;  /* 1-based inclusive; 0 with wholeChrom means all positions */
    uint32_t end = 0;    /* inclusive; UINT32_MAX means open-ended */
    bool wholeChrom = false;
    bool valid = false;

    bool overlaps(uint64_t pos, uint32_t refSpan) const
    {
        if (wholeChrom) {
            return true;
        }
        if (pos == 0) {
            return false;
        }
        const uint64_t readEnd = pos + ((refSpan > 0) ? (uint64_t)refSpan - 1 : 0);
        return pos <= (uint64_t)end && readEnd >= (uint64_t)begin;
    }
};

namespace genomic_region_detail {

inline bool parseCoordinate(const std::string& field, uint64_t& out)
{
    if (field.empty()) {
        return false;
    }
    uint64_t value = 0;
    bool sawDigit = false;
    for (char ch : field) {
        if (ch == ',') {
            continue;
        }
        if (ch < '0' || ch > '9') {
            return false;
        }
        sawDigit = true;
        value = value * 10 + (uint64_t)(ch - '0');
        if (value > (uint64_t)std::numeric_limits<uint32_t>::max()) {
            return false;
        }
    }
    if (!sawDigit) {
        return false;
    }
    out = value;
    return true;
}

}  // namespace genomic_region_detail

inline bool parseGenomicRegion(const std::string& spec, GenomicRegion& out)
{
    out = GenomicRegion{};
    if (spec.empty()) {
        return false;
    }
    const size_t colon = spec.find(':');
    if (colon == std::string::npos) {
        out.chrom = spec;
        out.begin = 0;
        out.end = 0;
        out.wholeChrom = true;
        out.valid = true;
        return true;
    }
    out.chrom = spec.substr(0, colon);
    if (out.chrom.empty()) {
        return false;
    }
    const std::string range = spec.substr(colon + 1);
    if (range.empty()) {
        return false;
    }
    const size_t dash = range.find('-');
    if (dash == std::string::npos) {
        uint64_t start = 0;
        if (!genomic_region_detail::parseCoordinate(range, start) || start == 0) {
            return false;
        }
        out.begin = (uint32_t)start;
        out.end = std::numeric_limits<uint32_t>::max();
        out.wholeChrom = false;
        out.valid = true;
        return true;
    }
    if (range.find('-', dash + 1) != std::string::npos) {
        return false;
    }
    const std::string left = range.substr(0, dash);
    const std::string right = range.substr(dash + 1);
    uint64_t start = 1;
    uint64_t end = std::numeric_limits<uint32_t>::max();
    if (!left.empty()) {
        if (!genomic_region_detail::parseCoordinate(left, start) || start == 0) {
            return false;
        }
    }
    if (!right.empty()) {
        if (!genomic_region_detail::parseCoordinate(right, end) || end == 0) {
            return false;
        }
    }
    if (end < start) {
        return false;
    }
    out.begin = (uint32_t)start;
    out.end = (uint32_t)end;
    out.wholeChrom = false;
    out.valid = true;
    return true;
}
