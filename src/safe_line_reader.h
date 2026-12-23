/*
 * safe_line_reader.h - Bounds-safe line iteration over a RoughIOBlock
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <stdint.h>
#include <vector>

#include "io_block.h"

/* Iterates the newline-delimited lines of a RoughIOBlock in one place, clamping every
   offset against the block's data length, so a corrupt npos table can never drive an
   out-of-bounds read. Malformed lines are silently skipped. */
class SafeLineReader {
public:
    explicit SafeLineReader(RoughIOBlock* block)
        : buffer_(block ? block->getBuffer() : nullptr),
          npos_(block ? &block->getNpos() : nullptr),
          dataLen_(block ? (uint64_t)block->getDataLen() : 0),
          lineIdx_(0),
          scanned_(0)
    {
        if (npos_ == nullptr || buffer_ == nullptr || dataLen_ == 0) {
            lineCount_ = 0;
        } else {
            lineCount_ = (uint32_t)npos_->size();
        }
    }

    /* Advance to the next line; on success sets line/len (newline excluded) and returns
       true, false when exhausted. */
    bool nextLine(const uint8_t*& line, uint32_t& len)
    {
        while (lineIdx_ < lineCount_) {
            uint64_t start = (lineIdx_ == 0) ? 0 : (uint64_t)(*npos_)[lineIdx_ - 1] + 1;
            uint64_t end = (*npos_)[lineIdx_];
            ++lineIdx_;

            if (end > dataLen_) {
                end = dataLen_;
            }
            if (start >= end) {
                continue;
            }
            line = buffer_ + start;
            len = (uint32_t)(end - start);
            scanned_ += end - start + 1;
            return true;
        }
        return false;
    }

    uint64_t scannedBytes() const { return scanned_; }

private:
    const uint8_t* buffer_;
    const std::vector<size_t>* npos_;
    uint64_t dataLen_;
    uint32_t lineIdx_;
    uint32_t lineCount_;
    uint64_t scanned_;
};
