/*
 * sam_sort.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <cstdint>   /* uint32_t/int64_t */
#include <string>    /* std::string, std::stoll */
#include <vector>
#include <queue>     /* std::priority_queue, used by the merge heap below */



struct SortedSamItem {
    uint32_t fileIndex;
    std::string samLine;

    SortedSamItem() {
        fileIndex = 0;
    }

    int64_t parseData(std::string& readLine) {
        size_t colonPos = readLine.find(':');
        if (colonPos != std::string::npos) {
            // Parse the string after ":"
            samLine = readLine.substr(colonPos + 1);
            // Parse the number before ":"
            return std::stoll(readLine.substr(0, colonPos));
        } 

        // No ":" found, treat entire line as samLine and set referencePos to -1
        samLine = readLine;
        return  -1;
        
    }
};


template <typename Data>
class SamFileSort {
protected:
    struct CompareItem {
        // Reference genome position
        int64_t dataPos;

        // Index of data in dataItem
        uint32_t dataIndex;

        // 
        uint32_t dataExtPos;


        bool operator>(const CompareItem& other) const {
            if (dataPos != other.dataPos) {
                return dataPos > other.dataPos;
            }
            
            return dataExtPos > other.dataExtPos;
        }

        bool operator<(const CompareItem& other) const {
            if (dataPos == other.dataPos) {
                return dataExtPos < other.dataExtPos;
            }
            return dataPos < other.dataPos;
        }
    };

public:
    Data& top() {
        return dataItem[minHeap.top().dataIndex];
    }

    int64_t topSortPos() {
        return minHeap.top().dataPos;
    }

    bool empty() const {
        return minHeap.empty();
    }

    size_t size() const {
        return minHeap.size();
    }

    void push(int64_t compareValue,  Data& data, uint32_t extCompareValue = 0) {
        uint32_t index;
        if (freeIndices.empty()) {
            index = dataItem.size();
            usedFlags.resize(index + 1, true);
            dataItem.push_back(data);
        } else {
            index = freeIndices.back();
            freeIndices.pop_back();
            usedFlags[index] = true;
            dataItem[index] = data;
        }
        minHeap.push({compareValue, index, extCompareValue});
    }

    void pop() {
        if (minHeap.empty()) return;
        uint32_t index = minHeap.top().dataIndex;
        minHeap.pop();
        usedFlags[index] = false;
        freeIndices.push_back(index);
    }

private:
    std::priority_queue<CompareItem, std::vector<CompareItem>, std::greater<CompareItem>> minHeap;
    std::vector<Data> dataItem;
    std::vector<bool> usedFlags;
    std::vector<uint32_t> freeIndices;
};