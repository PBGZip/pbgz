/*
 * pbgz_hts.h - htslib-facing record bridge.
 *
 * This layer is intentionally thin: it converts between htslib's sam_hdr_t /
 * bam1_t and the pbgz C ABI. The htslib format driver will call these functions
 * from sam_hdr_read/write and sam_read1/write1.
 */
#ifndef PBGZ_PBGZ_HTS_H
#define PBGZ_PBGZ_HTS_H

#include "pbgz/pbgz.h"

#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

struct sam_hdr_t;
struct bam1_t;

typedef struct pbgz_hts_writer pbgz_hts_writer;
typedef struct pbgz_hts_reader pbgz_hts_reader;

pbgz_hts_writer *pbgz_hts_writer_open(const pbgz_io *io, const pbgz_options *opt);
int pbgz_hts_writer_header(pbgz_hts_writer *w, const struct sam_hdr_t *hdr);
int pbgz_hts_writer_write(pbgz_hts_writer *w, const struct sam_hdr_t *hdr,
                          const struct bam1_t *b);
int pbgz_hts_writer_set_index(pbgz_hts_writer *w, const char *index_path);
int pbgz_hts_writer_set_threads(pbgz_hts_writer *w, int threads);
int pbgz_hts_writer_set_level(pbgz_hts_writer *w, int level);
int pbgz_hts_writer_set_reference(pbgz_hts_writer *w, const char *fasta, const char *ni);
int pbgz_hts_writer_flush(pbgz_hts_writer *w);
int pbgz_hts_writer_close(pbgz_hts_writer *w);

pbgz_hts_reader *pbgz_hts_reader_open(const pbgz_io *io, const pbgz_options *opt);
/* New header, owned by the caller (sam_hdr_destroy). */
struct sam_hdr_t *pbgz_hts_reader_header(pbgz_hts_reader *r);
/* 1 = record, 0 = EOF, <0 = error. */
int pbgz_hts_reader_read(pbgz_hts_reader *r, const struct sam_hdr_t *hdr,
                         struct bam1_t *b);
int pbgz_hts_reader_seek(pbgz_hts_reader *r, int tid, int64_t beg, int64_t end);
int pbgz_hts_reader_set_threads(pbgz_hts_reader *r, int threads);
int pbgz_hts_reader_set_reference(pbgz_hts_reader *r, const char *fasta, const char *ni);
int pbgz_hts_reader_set_required_fields(pbgz_hts_reader *r, uint32_t fields);
int pbgz_hts_reader_close(pbgz_hts_reader *r);

const char *pbgz_hts_last_error(pbgz_hts_writer *w);
const char *pbgz_hts_reader_last_error(pbgz_hts_reader *r);

/* Compression statistics for the samtools pbgz-size integration. */
int pbgz_hts_stats(const char *filename, FILE *out, int per_block, int verbose);

#ifdef __cplusplus
}
#endif

#endif /* PBGZ_PBGZ_HTS_H */
