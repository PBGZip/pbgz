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

/* Data-characteristic verdict: three tiers.  Small/medium files use 3% FC / 5%
   arith_ctx gains; on large (>= 8 GiB effective) files the FC gate is 6% and the
   arith_ctx intermediate tier takes a 4% gain, otherwise order-1 is kept. */
CoderType seqDecideCoder(int64_t fcSize, int64_t ctxSize, int64_t akSize, uint64_t fileBytes);
