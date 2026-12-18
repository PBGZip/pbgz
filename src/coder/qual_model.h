/*
 * qual_model.h - Header file for pbgz project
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

#include <vector>
#include <stdint.h>
#include <memory.h>
#include <cinttypes> 

#include "clr.h"
#include "coder.h"

#define ABS(a)   ((a)>0?(a):-(a))
#define MIN(a, b) ((a)<(b)?(a):(b))
#define MAX(a, b) ((a)>(b)?(a):(b))

#define QUAL_MAX_FREQ (1 << 16) - 32

typedef std::vector<std::pair<uint16_t, uint16_t>> SYMFREQ;

struct QUAL_MODEL
{
    enum
    {
        /* Frequency increment per update; renormalized once the total passes QUAL_MAX_FREQ. */
        STEP = 8,
    };

    QUAL_MODEL(){};

    virtual ~QUAL_MODEL() {}

    inline void reset(const SYMFREQ &sf);

    inline void init(const SYMFREQ &sf);

    inline void encodeSymbol(RangeCoder *rc, uint16_t sym);

    inline int encodeNearSymbol(RangeCoder *rc, uint16_t sym, int dist);

    inline uint16_t decodeSymbol(RangeCoder *rc);

    inline void free_freq();

    //protected:
    inline void normalize();

    uint32_t TotFreq; // Total frequency
    uint32_t BubCnt;  // Periodic counter for bubble sort step

    // Array of Symbols approximately sorted by Freq.
    struct SymFreqs
    {
        uint16_t Symbol;
        uint16_t Freq;
    } sentinel; // , F[nsym + 1]

    struct SymFreqs *F;
};

inline void QUAL_MODEL::init(const SYMFREQ &sf)
{
    F = static_cast<struct SymFreqs*>(safe_alloc((sf.size() + 1) * sizeof(struct SymFreqs)));
    check_exit(F, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory alloc failed");
    reset(sf);
}

inline void QUAL_MODEL::free_freq()
{
    safe_free((void**)&F);
}

inline void QUAL_MODEL::reset(const SYMFREQ &sf)
{
    TotFreq = 0;
    for (size_t i = 0; i < sf.size(); i++)
    {
        F[i].Symbol = sf[i].first;
        F[i].Freq = sf[i].second;
        TotFreq += sf[i].second;
    }
    sentinel.Symbol = 0;
    sentinel.Freq = QUAL_MAX_FREQ; // Always first; simplifies sorting.
    BubCnt = 0;

    F[sf.size()].Freq = 0; // terminates normalize() loop. See below.
}

inline void QUAL_MODEL::normalize()
{
    /* Faster than F[i].Freq for 0 <= i < nsym */
    TotFreq = 0;
    for (SymFreqs *s = F; s->Freq; s++)
    {
        s->Freq -= s->Freq >> 1;
        TotFreq += s->Freq;
    }
}

inline void QUAL_MODEL::encodeSymbol(RangeCoder *rc, uint16_t sym)
{
    SymFreqs *s = F;
    uint32_t AccFreq = 0;

    while (s->Symbol != sym)
        AccFreq += s++->Freq;

    rc->Encode(AccFreq, s->Freq, TotFreq);
    s->Freq += STEP;
    TotFreq += STEP;

    if (TotFreq > QUAL_MAX_FREQ)
        normalize();

    /* Keeping approx sorted is disabled: custom symbols cannot be reordered. */
    // if (((++BubCnt & 15) == 0) && s[0].Freq > s[-1].Freq)
    // {
    //     SymFreqs t = s[0];
    //     s[0] = s[-1];
    //     s[-1] = t;
    // }
}

inline uint16_t QUAL_MODEL::decodeSymbol(RangeCoder *rc)
{
    SymFreqs *s = F;
    uint32_t freq = rc->GetFreq(TotFreq);
    uint32_t AccFreq;

    for (AccFreq = 0; (AccFreq += s->Freq) <= freq; s++)
        ;
    AccFreq -= s->Freq;

    rc->Decode(AccFreq, s->Freq);
    s->Freq += STEP;
    TotFreq += STEP;

    if (TotFreq > QUAL_MAX_FREQ)
        normalize();

    /* Keeping approx sorted is disabled: custom symbols cannot be reordered. */
    // if (((++BubCnt & 15) == 0) && s[0].Freq > s[-1].Freq)
    // {
    //     SymFreqs t = s[0];
    //     s[0] = s[-1];
    //     s[-1] = t;
    //     return t.Symbol;
    // }

    return s->Symbol;
}

struct QUAL_MODEL_ENGINE
{
public:
    QUAL_MODEL_ENGINE(const SYMFREQ &sf, const int64_t model_cnt)
    {
        int64_t i;
        sym_freq_initial.assign(sf.begin(), sf.end());
        ctx_cnt = model_cnt;
        pooledF = nullptr;
        
        // Replace problematic allocation with direct malloc
        model = static_cast<QUAL_MODEL*>(safe_calloc(model_cnt, sizeof(QUAL_MODEL)));
        ::check_exit(model, coder_ns::CODER_ERR_MEM_ALLOC_FAIL,  "Error: Insufficient memory: need %" PRIu64 " MB\n",
                   (static_cast<uint64_t>(sizeof(QUAL_MODEL)) * model_cnt) >> 20);
        /* One contiguous frequency-table arena for all context models: avoids one
           calloc/free per model (ctx_cnt ~20k per QUAL block) while initializing
           every model with the identical reset() contents. */
        const size_t stride = sf.size() + 1;
        pooledF = static_cast<QUAL_MODEL::SymFreqs*>(
            safe_alloc(stride * (size_t)model_cnt * sizeof(QUAL_MODEL::SymFreqs)));
        ::check_exit(pooledF, coder_ns::CODER_ERR_MEM_ALLOC_FAIL,
                     "Error: Insufficient memory for QUAL model tables\n");
        freqStride = stride;
    }

    virtual ~QUAL_MODEL_ENGINE()
    {
        safe_free((void**)&pooledF);
        safe_free((void**)&model);
    }

    /* Context models are initialized lazily on first use: pd.F stays null until the
       context is first encoded/decoded, at which point its slot in the contiguous
       arena is reset with the identical initial frequency table.  Unused contexts
       never touch their arena pages, which matters for blocks with many contexts
       (ctx_cnt ~327k) and small QUAL payloads. */
    inline void ensureModel(int64_t context)
    {
        QUAL_MODEL &m = model[context];
        m.F = pooledF + (size_t)context * freqStride;
        m.reset(sym_freq_initial);
    }

    inline void encodeSymbol(RangeCoder *rc, uint16_t sym, const int64_t context)
    {
        QUAL_MODEL &m = model[context];
        if (__builtin_expect(m.F == nullptr, 0)) {
            ensureModel(context);
        }
        return m.encodeSymbol(rc, sym);
    }

    inline uint16_t decodeSymbol(RangeCoder *rc, const int64_t context)
    {
        QUAL_MODEL &m = model[context];
        if (__builtin_expect(m.F == nullptr, 0)) {
            ensureModel(context);
        }
        return m.decodeSymbol(rc);
    }

private:
    int64_t ctx_cnt;
    QUAL_MODEL *model;
    QUAL_MODEL::SymFreqs *pooledF;
    size_t freqStride = 0;
    SYMFREQ sym_freq_initial; // Initialize which symbols the model has and their initial frequency values
};
