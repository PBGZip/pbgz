/*
 * sam_sort_actuator.h - SAM file sorting actuator header file
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <vector>
#include <string>
#include "actuator.h"

class SamSortItem {
public:
    int64_t referencePos;
    uint32_t lineId;

    SamSortItem() {
        referencePos = -1;
        lineId = 0;
    }

    bool operator<(const SamSortItem& item) const {
        return referencePos < item.referencePos;
    }
};

std::string getSortedHeadFileName();

std::string getSortedSamFileName(uint16_t level, uint32_t blockId);


class SAMSortActuator : public Actuator {
public:
    SAMSortActuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr) : Actuator(inPtr, outPtr, engine) {
        headLineNum = 0;
    }

    virtual ~SAMSortActuator();

    virtual int32_t initial() override;

    virtual int32_t process() override;

private:
    uint32_t headLineNum;
    std::vector<SamSortItem> mappedSamItem;
    std::vector<SamSortItem> unmappedSamItem;
};