/*
 * pbgz_block_stat.cpp - convenience wrapper around StatEngine.
 */
#include "pbgz_block_stat.h"

#include <cstdio>

#include "pbgz/pbgz_hts.h"
#include "pbgz_types.h"
#include "stat_engine.h"

extern "C" int pbgz_hts_stats(const char *filename, FILE *out, int per_block, int verbose)
{
    if (filename == nullptr || out == nullptr) {
        return PBGZ_ERR_ARG;
    }

    PbgzParameter para;
    para.inputFile = filename;
    para.outputFile = STDOUT;
    para.libraryMode = true;
    para.quiet = true;
    para.threadNum = 1;
    para.verbose = verbose != 0;
    para.statBlocks = per_block != 0;
    para.logLevel = 6;

    StatEngine engine(para, out);
    if (engine.init() != 0) {
        return PBGZ_ERR_IO;
    }
    return engine.start() == 0 ? PBGZ_OK : PBGZ_ERR_IO;
}

int32_t pbgz_block_stat_file(const std::string& path, bool verbose, bool perBlock)
{
    return pbgz_hts_stats(path.c_str(), stdout, perBlock ? 1 : 0, verbose ? 1 : 0) == PBGZ_OK
               ? 0
               : 1;
}
