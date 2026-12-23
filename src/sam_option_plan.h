/*
 * sam_option_plan.h - file-level SAM OPTION layout plan
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

class Reference;

/* Build the per-tag layout plan from one block (runs on a reader-side thread).  `mode` is the
   compression profile (-m), so the trial encodes exactly as the blocks will.  For every tag it
   records the layout that won the exhaustive trial.  Returns the number of tags planned; 0
   means no plan (blocks then trial every layout). */
int32_t buildSamOptionPlan(uint8_t* buffer, uint32_t dataLen,
                           const std::vector<size_t>& npos, Reference* ref, uint8_t mode,
                           std::unordered_map<std::string, std::string>& out);

/*
 * Per-file OPTION layout plan, built once from the first data block.  It records the layout
 * that won the exhaustive trial for every tag; blocks then encode that layout directly and
 * skip the per-block comparison.  A tag the plan does not cover (or a block where the planned
 * layout cannot be produced) falls back to the full trial.
 *
 * The plan is built before the coder workers need it and is read-only afterwards, so the
 * archive does not depend on thread scheduling.
 */
struct SamOptionPlan {
    std::mutex mutex;
    std::condition_variable cv;
    /* Set (under the mutex) before the block that triggered the build is dispatched, so every
       worker that sees the plan knows it will become ready. */
    bool started = false;
    bool ready = false;
    /* Key: tag name + '\x1f' + tag type.  Value: the layout to write. */
    std::unordered_map<std::string, std::string> layout;
};
