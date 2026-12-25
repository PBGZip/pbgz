/*
 * pbgz_direct.h - internal structured BAM writer API for the htslib bridge.
 *
 * The htslib writer already has decoded bam1_t records.  Instead of serializing
 * them back into a raw BAM byte stream and parsing it again in CompressEngine,
 * pbgz_hts fills BamColumns directly and pushes complete column blocks through
 * this internal interface.  Only pbgz library/adapter code uses it; samtools
 * and htslib call the ordinary pbgz_hts_writer_* entry points unchanged.
 */
#pragma once

#include <cstddef>
#include <cstdint>

#include "bam_columns.h"

struct pbgz_session;

/* Enable the structured-BAM input path on a writer session. Must be called
   after pbgz_writer_open() and before any header/record is written. */
int pbgz_session_enable_bam_direct(pbgz_session *session);

/* Supply the SAM header text (without BAM binary framing) and reference count. */
int pbgz_session_bam_direct_header(pbgz_session *session, const char *text, size_t len,
                                   int32_t ref_count);

/* Queue one completed structured column block. */
int pbgz_session_bam_direct_push(pbgz_session *session, BamColumns &&cols, uint64_t raw_len);

/* Queue one raw BAM record stream block used as the rare malformed-record fallback. */
int pbgz_session_bam_direct_push_raw(pbgz_session *session, const void *data, size_t len);

/* Block splitting parameters matching BamBlockReader's structured mode. */
uint32_t pbgz_bam_direct_reads_per_block(int level);
size_t pbgz_bam_direct_block_max_bases(uint32_t reads_per_block);
