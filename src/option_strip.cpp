#include "option_strip.h"

#include <cstring>
#include <map>

namespace {

void appendVarint(std::vector<uint8_t>& out, uint64_t v)
{
    while (v >= 0x80) {
        out.push_back((uint8_t)(v | 0x80));
        v >>= 7;
    }
    out.push_back((uint8_t)v);
}

uint64_t zigzag(int64_t v)
{
    return ((uint64_t)v << 1) ^ (uint64_t)(v >> 63);
}

bool isInt(char t)
{
    return t == 'c' || t == 'C' || t == 's' || t == 'S' || t == 'i' || t == 'I';
}

int64_t readInt(const uint8_t* p, uint32_t /*n*/, char type)
{
    switch (type) {
        case 'c': { int8_t v = 0; std::memcpy(&v, p, 1); return v; }
        case 'C': return p[0];
        case 's': { int16_t v = 0; std::memcpy(&v, p, 2); return v; }
        case 'S': { uint16_t v = 0; std::memcpy(&v, p, 2); return v; }
        case 'i': { int32_t v = 0; std::memcpy(&v, p, 4); return v; }
        case 'I': { uint32_t v = 0; std::memcpy(&v, p, 4); return v; }
        default: return 0;
    }
}

}  // namespace

bool buildOptionStrip(const std::vector<std::vector<OptionSegView>>& records,
                      OptionStripResult& out)
{
    std::map<std::string, uint32_t> seqMap;
    out = OptionStripResult{};

    for (const auto& rec : records) {
        std::string key;
        key.reserve(rec.size() * 3);
        for (const OptionSegView& s : rec) {
            if (s.name == nullptr || s.value == nullptr) {
                return false;
            }
            key.append((const char*)s.name, 2);
            key.push_back(s.type);
        }
        auto it = seqMap.find(key);
        uint32_t id;
        if (it == seqMap.end()) {
            id = (uint32_t)out.sequences.size();
            seqMap.emplace(key, id);
            std::vector<std::pair<std::string, std::string>> seq;
            seq.reserve(rec.size());
            for (const OptionSegView& s : rec) {
                seq.emplace_back(std::string((const char*)s.name, 2),
                                 std::string(1, s.type));
            }
            out.sequences.push_back(std::move(seq));
        } else {
            id = it->second;
        }
        appendVarint(out.sidx, id);

        for (const OptionSegView& s : rec) {
            const uint32_t len = s.valueLen;
            if (isInt(s.type)) {
                const int64_t v = readInt(s.value, len, s.type);
                appendVarint(out.valueTyped, zigzag(v));
                char buf[24];
                int n = 0;
                uint64_t u = (v < 0) ? (uint64_t)(-(v + 1)) + 1 : (uint64_t)v;
                if (u == 0) {
                    buf[n++] = '0';
                }
                while (u != 0) {
                    buf[n++] = (char)('0' + (u % 10));
                    u /= 10;
                }
                if (v < 0) {
                    buf[n++] = '-';
                }
                while (n > 0) {
                    out.valueText.push_back((uint8_t)buf[--n]);
                }
            } else if (s.type == 'A') {
                if (len != 1) {
                    return false;
                }
                out.valueTyped.push_back(s.value[0]);
                out.valueText.push_back(s.value[0]);
            } else {
                const uint32_t vlen = (s.valueHasNul && len > 0) ? len - 1 : len;
                appendVarint(out.valueTyped, vlen);
                out.valueTyped.insert(out.valueTyped.end(), s.value, s.value + vlen);
                out.valueText.insert(out.valueText.end(), s.value, s.value + vlen);
            }
            out.valueText.push_back('\t');
        }
        if (!rec.empty()) {
            out.valueText.back() = '\n';
        } else {
            out.valueText.push_back('\n');
        }
    }
    return true;
}
