/*
 * bam_sort_actuator.h - BAM structured-record sorting actuator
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
#include <string>

#include "actuator.h"

/* One raw BAM record in a structured BAM sort block; offset/size point at the
   record payload (the BAM record bytes after the leading uint32 block_size). */
class BamSortItem {
public:
    int64_t referencePos;
    uint32_t offset;
    uint32_t size;

    BamSortItem() : referencePos(-1), offset(0), size(0) {}

    bool operator<(const BamSortItem& item) const
    {
        return referencePos < item.referencePos;
    }
};

/* Temp files from BAM sorting carry binary entries: int64 sortPos + uint32 size + raw BAM record. */
std::string getSortedBamFileName(uint16_t level, uint32_t blockId);

class BAMSortActuator : public Actuator {
public:
    BAMSortActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr)
        : Actuator(inPtr, outPtr, engine), headerBytes(0)
    {
    }

    virtual ~BAMSortActuator();

    virtual int32_t initial() override;

    virtual int32_t process() override;

    const std::vector<BamSortItem>& getSortItems() const { return sortItems; }

private:
    uint32_t headerBytes;
    std::vector<BamSortItem> sortItems;
};
