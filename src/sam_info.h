/*
 * sam_info.h - Header file for sam_info
 * Copyright (C) 2025 PBGZip
 * 
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <string>
#include <stdint.h>
#include <map>
#include <mutex>
#include <vector>

// Chromosome information structure
struct ChromosomeInfo {
    uint16_t id;        // Chromosome ID
    std::string name;   // Chromosome name
    uint32_t length;    // Chromosome length
    uint64_t position;  // Position offset of chromosome relative to start position
    
    ChromosomeInfo() : id(0), length(0), position(0) {}
    ChromosomeInfo(uint16_t id, const std::string& name, uint32_t length) 
        : id(id), name(name), length(length), position(0) {}
};

class SamInfo {

public:
    SamInfo() {
        chrIdCounter = 0; 
    }

    static SamInfo& getInstance() {
        static SamInfo instance;
        return instance;
    }

     // Add mapping of chromosome name and index
    void addChrNameIndex(const std::string& chrName);
    
     // Get index corresponding to chromosome name
    uint16_t getChrNameIndex(const std::string& chrName) const;
    
     // Check if chromosome name exists
    bool hasChrName(const std::string& chrName) const;
    
     // Add chromosome information (automatically gets ID, only needs name and length)
    void addChromosomeInfo(const std::string& name, uint32_t length);
    
     // Get chromosome information
    const ChromosomeInfo& getChromosomeInfo(uint16_t id) const;
    
     // Get all chromosome information
    const std::vector<ChromosomeInfo>& getAllChromosomeInfo() const;
    
     // Clear chromosome information
    void clearChromosomeInfo();
    
     // Get next chromosome ID (global counter)
    uint16_t getNextChrId();
    
     // Reset chromosome ID counter
    void resetChrIdCounter();
    
     // Calculate position offsets for all chromosomes
    void calculateChromosomePositions();

    int64_t getPositionByIndex(uint32_t index);

private:
    mutable std::mutex chrNameMutex;
    std::map<std::string, uint16_t> chrNameIndex;
    std::vector<ChromosomeInfo> chromosomeInfoList; // Chromosome information list
    uint16_t chrIdCounter; // Global chromosome ID counter
};

namespace SamUtil {
    int32_t parseChromosomeInfo(const std::string& sqLine);

    /* Pre-parse a block's header into the chromosome table (only @SQ is consumed). `npos` holds
       the block's newline positions; returns the number of header lines read, 0 when none. */
    int32_t prefetchHeaderChromosomes(const uint8_t* buffer, int64_t dataLen,
                                      const std::vector<size_t>& npos);

    /* Parse leading @SQ lines of a header block into a local chromosome table (same
       order and running offsets as the global SamInfo table), without touching the
       global table.  Used by the prefetch-time SEQ trial while the header block is
       still buffered. */
    int32_t parseHeaderChromosomes(const uint8_t* buffer, int64_t dataLen,
                                   const std::vector<size_t>& npos,
                                   std::vector<ChromosomeInfo>& out);
}