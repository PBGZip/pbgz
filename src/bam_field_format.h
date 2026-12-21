/*
 * bam_field_format.h - shared BAM record field formatting helpers.
 *
 * The SAM-shaped field text used by codec trials (CIGAR strings and aux tags) must be
 * byte-identical to the fields a BAM record carries.  Keep the formatting in one place
 * so preprocessing and actuators cannot drift apart.
 *
 * Copyright (C) 2025 PBGZip
 */
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

namespace bamfmt {

/* One BAM CIGAR op (len<<4 | code) -> "<len><op>". */
inline void cigarOpText(uint32_t op, std::string& out)
{
    static const char* kOps = "MIDNSHP=XB";
    const uint32_t len = op >> 4;
    const unsigned code = op & 0xf;
    out += std::to_string(len);
    out += (code < 11) ? kOps[code] : 'M';
}

/* Render raw BAM aux bytes into SAM tag text appended to 'line' (each tag starts with '\t'). */
inline void renderTags(const uint8_t* p, const uint8_t* end, std::string& line)
{
    while (p + 3 <= end) {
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
            line[line.size() - 2] = 'A';
            line += (char)*p;
            p += 1;
            break;
        case 'c':
            line += std::to_string((int)(int8_t)*p);
            p += 1;
            break;
        case 'C':
            line += std::to_string((int)*p);
            p += 1;
            break;
        case 's': { int16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
        case 'S': { uint16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
        case 'i': { int32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
        case 'I': { uint32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
        case 'f': {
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
            const size_t n = strnlen((const char*)p, end - p);
            line[line.size() - 2] = type;
            line.append((const char*)p, n);
            p += n + 1;
            break;
        }
        case 'B': {
            const char sub = (char)*p++;
            int32_t count = 0;
            if (p + 4 <= end) {
                memcpy(&count, p, 4);
            }
            p += 4;
            line[line.size() - 2] = 'B';
            line += sub;
            for (int32_t i = 0; i < count && p + 1 <= end; ++i) {
                line += ',';
                switch (sub) {
                case 'c': line += std::to_string((int)(int8_t)*p); p += 1; break;
                case 'C': line += std::to_string((int)*p); p += 1; break;
                case 's': { int16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
                case 'S': { uint16_t v; memcpy(&v, p, 2); line += std::to_string(v); p += 2; } break;
                case 'i': { int32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
                case 'I': { uint32_t v; memcpy(&v, p, 4); line += std::to_string(v); p += 4; } break;
                case 'f': { float v; memcpy(&v, p, 4); char bf[64]; snprintf(bf, sizeof(bf), "%g", (double)v); line += bf; p += 4; } break;
                default: return;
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
