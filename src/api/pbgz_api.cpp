/*
 * pbgz_api.cpp - C ABI entry points for libpbgz.
 *
 * Keep this file free of htslib types. The record-streaming session API will
 * be added here on top of the existing engines.
 */
#include "pbgz/pbgz.h"

#include "reference.h"
#include "utils/path_util.h"

#include <stdio.h>
#include <string.h>

namespace {

const char *kFormatVersion = "2.3.0";
const char *kApiVersion = "0.1.0";

}  // namespace

extern "C" const char *pbgz_version(void)
{
    return kFormatVersion;
}

extern "C" const char *pbgz_api_version(void)
{
    return kApiVersion;
}

extern "C" int pbgz_options_init(pbgz_options *opt)
{
    if (opt == nullptr) {
        return PBGZ_ERR_ARG;
    }
    memset(opt, 0, sizeof(*opt));
    opt->struct_size = (uint32_t)sizeof(*opt);
    opt->mode = PBGZ_COMPRESS_MODE_ARCHIVE;
    opt->level = 5;
    opt->threads = 1;
    opt->embed_ref = 0;
    opt->write_index = 0;
    opt->src_file_type = PBGZ_SRC_UNKNOWN;
    opt->log_level = 6;
    opt->quiet = 1;
    opt->block_size = 0;
    return PBGZ_OK;
}

extern "C" int pbgz_makeref(const char *fasta_file, const char *ni_file, int threads)
{
    if (fasta_file == nullptr || *fasta_file == '\0' ||
        ni_file == nullptr || *ni_file == '\0' || threads < 1) {
        return PBGZ_ERR_ARG;
    }
    if (!PathUtil::isFile(fasta_file)) {
        return PBGZ_ERR_IO;
    }
    if (PathUtil::getAbsPath(fasta_file) == PathUtil::getAbsPath(ni_file)) {
        return PBGZ_ERR_ARG;
    }
    if (Reference::isNiFile(fasta_file)) {
        return PBGZ_ERR_FORMAT;
    }
    try {
        Reference reference(fasta_file, (uint32_t)threads);
        if (!reference.makeNiFile(ni_file)) {
            return PBGZ_ERR_IO;
        }
    } catch (...) {
        return PBGZ_ERR_IO;
    }
    return PBGZ_OK;
}
