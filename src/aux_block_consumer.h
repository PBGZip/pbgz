/*
 * aux_block_consumer.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#ifndef _AUX_BLOCK_CONSUMER_H_
#define _AUX_BLOCK_CONSUMER_H_

#include <memory>
#include <vector>

#include "io_block.h"

/*
 * Claimant for auxiliary blocks. The reader asks each registered claimant in turn;
 * each decides whether a block is for it. Unclaimed blocks are skipped. Adding a new
 * auxiliary block type only requires registering another claimant.
 *
 * Threading: claim runs only on the reader thread, but state it writes is read by
 * worker threads, so cross-thread visibility is the claimant's responsibility.
 */
class AuxBlockConsumer {
public:
    virtual ~AuxBlockConsumer() { }

    /*
     * Return true if the block is claimed, false to pass it to the next claimant.
     * packageIndex identifies the pbgz package the block belongs to (the parsed
     * package sequence number, valid for both files and pipes). Claimants must keep
     * blocks per package and not let a later one overwrite an earlier one.
     * Assumes at most one auxiliary block of each kind per package.
     */
    virtual bool claim(RoughIOBlock* blockPtr, int64_t packageIndex) = 0;
};

/* Auxiliary block payload shared by reference: a decoding data block must keep the payload it references alive until it finishes decoding. */
using AuxPayloadPtr = std::shared_ptr<const std::vector<uint8_t> >;

#endif
