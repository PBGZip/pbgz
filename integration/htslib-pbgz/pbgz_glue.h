#ifndef HTSLIB_PBGZ_GLUE_H
#define HTSLIB_PBGZ_GLUE_H

#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/hfile.h>

#ifdef __cplusplus
extern "C" {
#endif

void *pbgz_glue_reader_open(hFILE *fp, const char *fn);
sam_hdr_t *pbgz_glue_reader_header(void *handle);
int pbgz_glue_reader_read(void *handle, sam_hdr_t *hdr, bam1_t *b);
int pbgz_glue_reader_close(void *handle);
int pbgz_glue_reader_seek(void *handle, int tid, int64_t beg, int64_t end);
int pbgz_glue_reader_read_region(void *handle, sam_hdr_t *hdr, bam1_t *b);
int pbgz_glue_reader_set_regions(void *handle, const hts_reglist_t *reglist, int nreg);

void *pbgz_glue_writer_open(hFILE *fp, const char *fn, int level, int threads,
                           int fast);
int pbgz_glue_writer_header(void *handle, const sam_hdr_t *hdr);
int pbgz_glue_writer_write(void *handle, const sam_hdr_t *hdr, const bam1_t *b);
int pbgz_glue_writer_set_index(void *handle, const char *index_path);
int pbgz_glue_writer_flush(void *handle);
int pbgz_glue_writer_close(void *handle);
int pbgz_glue_reader_set_threads(void *handle, int n);
int pbgz_glue_reader_set_reference(void *handle, const char *fn);
int pbgz_glue_reader_set_required_fields(void *handle, int fields);
int pbgz_glue_writer_set_threads(void *handle, int n);
int pbgz_glue_writer_set_level(void *handle, int level);
int pbgz_glue_writer_set_reference(void *handle, const char *fn);
int pbgz_glue_index_build(const char *fn, const char *fnidx, int nthreads);
int pbgz_glue_index_read_stats(const char *fn, const char *fnidx,
                               uint64_t *mapped, uint64_t *unmapped,
                               int nref, uint64_t *no_coord);
int pbgz_glue_stats(const char *fn, FILE *out, int per_block, int verbose);
int pbgz_glue_makeref(const char *fasta, const char *ni_file, int threads);

#ifdef __cplusplus
}
#endif

#endif
