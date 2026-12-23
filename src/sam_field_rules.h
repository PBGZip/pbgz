/*
 * sam_field_rules.h - rules a SAM field's value follows, shared by the actuators that read the
 * same field from different representations (SamCodecActuator's text vs BamCodecActuator's BAM
 * columns), so the two cannot drift apart.
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <cstdint>

/* The template length a pair implies, in one of two aligner conventions differing by 1: bwa
   subtracts one (minusOne = true), minimap2 does not. The caller chooses the convention per
   block and decides whether the pair has a template length at all. */
static inline int32_t samTemplateLen(int64_t pos, int64_t nextPos, uint32_t selfSpan,
                                     uint32_t mateSpan, bool minusOne)
{
    const int64_t conv = minusOne ? 1 : 0;
    if (pos < nextPos) {
        return (int32_t)(nextPos + (int64_t)mateSpan - pos - conv);
    }
    if (pos > nextPos) {
        return (int32_t)-(pos + (int64_t)selfSpan - nextPos - conv);
    }
    /* The two ends coincide: the mate's side of the template decides, as in the positive branch. */
    return (int32_t)(nextPos + (int64_t)mateSpan - pos - conv);
}
