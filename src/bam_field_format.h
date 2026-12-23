/*
 * bam_field_format.h - shared BAM record field formatting helpers.
 *
 * The SAM-shaped field text used by codec trials (CIGAR strings and aux tags) must be
 * byte-identical to the fields a BAM record carries.  Keep the formatting in one place
 * so preprocessing and actuators cannot drift apart.
 *
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

namespace bamfmt {

namespace detail {
inline bool hasBytes(const uint8_t* p, const uint8_t* end, size_t n)
{
    return p <= end && (size_t)(end - p) >= n;
}
}  // namespace detail

/* One BAM CIGAR op (len<<4 | code) -> "<len><op>". */
inline void cigarOpText(uint32_t op, std::string& out)
{
    static constexpr char kOps[] = "MIDNSHP=XB";
    const uint32_t len = op >> 4;
    const unsigned code = op & 0xf;
    out += std::to_string(len);
    out += (code < sizeof(kOps) - 1) ? kOps[code] : 'M';
}

/* Render raw BAM aux bytes into SAM tag text appended to 'line' (each tag starts with '\t').
   Bounds checks keep malformed/truncated aux bytes from reading past 'end'. */
inline void renderTags(const uint8_t* p, const uint8_t* end, std::string& line)
{
    while (detail::hasBytes(p, end, 3)) {
        char tag[3] = {(char)p[0], (char)p[1], 0};
        const char type = (char)p[2];
        p += 3;
        line += "\t";
        line += tag;
        line += ":";
        line += 'i';            /* SAM integer subtypes are always printed as 'i' */
        line += ":";
        switch (type) {
        case 'A':
            if (!detail::hasBytes(p, end, 1)) {
                return;
            }
            line[line.size() - 2] = 'A';
            line += (char)*p;
            p += 1;
            break;
        case 'c':
            if (!detail::hasBytes(p, end, 1)) {
                return;
            }
            line += std::to_string((int)(int8_t)*p);
            p += 1;
            break;
        case 'C':
            if (!detail::hasBytes(p, end, 1)) {
                return;
            }
            line += std::to_string((int)*p);
            p += 1;
            break;
        case 's': {
            if (!detail::hasBytes(p, end, 2)) {
                return;
            }
            int16_t v;
            memcpy(&v, p, 2);
            line += std::to_string(v);
            p += 2;
            break;
        }
        case 'S': {
            if (!detail::hasBytes(p, end, 2)) {
                return;
            }
            uint16_t v;
            memcpy(&v, p, 2);
            line += std::to_string(v);
            p += 2;
            break;
        }
        case 'i': {
            if (!detail::hasBytes(p, end, 4)) {
                return;
            }
            int32_t v;
            memcpy(&v, p, 4);
            line += std::to_string(v);
            p += 4;
            break;
        }
        case 'I': {
            if (!detail::hasBytes(p, end, 4)) {
                return;
            }
            uint32_t v;
            memcpy(&v, p, 4);
            line += std::to_string(v);
            p += 4;
            break;
        }
        case 'f': {
            if (!detail::hasBytes(p, end, 4)) {
                return;
            }
            float v;
            memcpy(&v, p, 4);
            char bf[64];
            line[line.size() - 2] = 'f';
            snprintf(bf, sizeof(bf), "%g", (double)v);
            line += bf;
            p += 4;
            break;
        }
        case 'Z':
        case 'H': {
            const uint8_t* nul = (const uint8_t*)memchr(p, 0, (size_t)(end - p));
            line[line.size() - 2] = type;
            if (nul == nullptr) {
                line.append((const char*)p, (size_t)(end - p));
                return;
            }
            line.append((const char*)p, (size_t)(nul - p));
            p = nul + 1;
            break;
        }
        case 'B': {
            if (!detail::hasBytes(p, end, 1)) {
                return;
            }
            const char sub = (char)*p++;
            line[line.size() - 2] = 'B';
            line += sub;
            if (!detail::hasBytes(p, end, 4)) {
                return;
            }
            int32_t count = 0;
            memcpy(&count, p, 4);
            p += 4;
            for (int32_t i = 0; i < count; ++i) {
                const size_t need =
                    (sub == 'c' || sub == 'C') ? 1u :
                    (sub == 's' || sub == 'S') ? 2u :
                    (sub == 'i' || sub == 'I' || sub == 'f') ? 4u : 0u;
                if (need == 0 || !detail::hasBytes(p, end, need)) {
                    return;
                }
                line += ',';
                switch (sub) {
                case 'c': line += std::to_string((int)(int8_t)*p); p += 1; break;
                case 'C': line += std::to_string((int)*p); p += 1; break;
                case 's': {
                    int16_t v;
                    memcpy(&v, p, 2);
                    line += std::to_string(v);
                    p += 2;
                    break;
                }
                case 'S': {
                    uint16_t v;
                    memcpy(&v, p, 2);
                    line += std::to_string(v);
                    p += 2;
                    break;
                }
                case 'i': {
                    int32_t v;
                    memcpy(&v, p, 4);
                    line += std::to_string(v);
                    p += 4;
                    break;
                }
                case 'I': {
                    uint32_t v;
                    memcpy(&v, p, 4);
                    line += std::to_string(v);
                    p += 4;
                    break;
                }
                case 'f': {
                    float v;
                    memcpy(&v, p, 4);
                    char bf[64];
                    snprintf(bf, sizeof(bf), "%g", (double)v);
                    line += bf;
                    p += 4;
                    break;
                }
                default:
                    return;
                }
            }
            break;
        }
        default:
            return;
        }
    }
}

}  // namespace bamfmt
