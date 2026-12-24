/*
 * pbgz_block_stat.h - per-block statistics for a pbgz file.
 */
#pragma once

#include <cstdint>
#include <string>

/* Print a table of block sizes, compression ratios and coders. */
int32_t pbgz_block_stat_file(const std::string& path, bool verbose,
                             bool perBlock = false);
