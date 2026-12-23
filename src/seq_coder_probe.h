/*
 * seq_coder_probe.h - SEQ match-stream coder trial shared by the SAM and BAM actuators.
 */
#pragma once

#include <cstdint>

#include "preprocess_info.h"

/* Trial one SEQ match-stream coder on a bounded prefix. Same sample for every candidate,
   so sizes and times are directly comparable. */
bool seqTrialCoder(CoderType type, const uint8_t* buf, uint32_t len, uint8_t level, bool noPack,
                   uint32_t& outSize, uint64_t& outUs);

/* Data-characteristic verdict: fc when it saves at least 3% and is not much slower (or
   saves 10%+); arith_ctx only when it is smaller than order-1 *and* faster than it;
   otherwise the speed tier order-1. */
CoderType seqDecideCoder(int64_t fcSize, int64_t ctxSize, int64_t akSize, uint64_t fileBytes);
