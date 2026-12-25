/*
 * pbgz.h - Public C ABI for embedding PBGZ into other tools (htslib/samtools).
 *
 * The core engine is C++; this header is the stable, C-compatible surface.
 * It intentionally does not include any htslib, STL or JSON types.
 *
 * Status: version query is implemented now; the reader/writer session API is
 * being added incrementally; see the main README for usage.
 */
#ifndef PBGZ_PBGZ_H
#define PBGZ_PBGZ_H

#include <stddef.h>
#include <stdint.h>
#include <sys/types.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Version of the file format implemented by this library. */
#define PBGZ_FORMAT_VERSION_MAJOR 2
#define PBGZ_FORMAT_VERSION_MINOR 3
#define PBGZ_FORMAT_VERSION_PATCH 0

/* Version of the C ABI itself. */
#define PBGZ_API_VERSION_MAJOR 0
#define PBGZ_API_VERSION_MINOR 1
#define PBGZ_API_VERSION_PATCH 0

enum {
    PBGZ_COMPRESS_MODE_ARCHIVE = 0, /* textual SAM/BAM column path, highest ratio */
    PBGZ_COMPRESS_MODE_FAST    = 1  /* structured BAM column path, faster */
};

enum {
    PBGZ_SRC_UNKNOWN = 0,
    PBGZ_SRC_SAM     = 1, /* source is SAM text */
    PBGZ_SRC_BAM     = 2, /* source is BAM records */
    PBGZ_SRC_FASTQ2  = 3, /* FASTQ, reads <= 2048 bp */
    PBGZ_SRC_FASTQ3  = 4  /* FASTQ, longer reads */
};

/* Required record fields bitmask; values match htslib's enum sam_fields. */
#ifndef PBGZ_FIELD_QNAME
#define PBGZ_FIELD_QNAME 0x00000001u
#define PBGZ_FIELD_FLAG  0x00000002u
#define PBGZ_FIELD_RNAME 0x00000004u
#define PBGZ_FIELD_POS   0x00000008u
#define PBGZ_FIELD_MAPQ  0x00000010u
#define PBGZ_FIELD_CIGAR 0x00000020u
#define PBGZ_FIELD_RNEXT 0x00000040u
#define PBGZ_FIELD_PNEXT 0x00000080u
#define PBGZ_FIELD_TLEN  0x00000100u
#define PBGZ_FIELD_SEQ   0x00000200u
#define PBGZ_FIELD_QUAL  0x00000400u
#define PBGZ_FIELD_AUX   0x00000800u
#define PBGZ_FIELD_ALL   0x00000fffu
#endif

enum {
    PBGZ_OK = 0,
    PBGZ_ERR_ARG    = -1,
    PBGZ_ERR_IO     = -2,
    PBGZ_ERR_FORMAT = -3,
    PBGZ_ERR_MEMORY = -4,
    PBGZ_ERR_STATE  = -5,
    PBGZ_ERR_INNER  = -6
};

/* Host-provided stream. read/write may return short counts; read must block
   while the stream is open and return 0 only at EOF. seek/tell may be NULL
   for non-seekable streams. */
typedef struct pbgz_io {
    void *ctx;
    ssize_t (*read)(void *ctx, void *buf, size_t len);
    ssize_t (*write)(void *ctx, const void *buf, size_t len);
    int64_t (*seek)(void *ctx, int64_t off, int whence);
    int64_t (*tell)(void *ctx);
    int (*flush)(void *ctx);
    int (*close)(void *ctx);
} pbgz_io;

/* Options are copied by pbgz_*_open; string pointers only need to stay valid
   for the duration of the call. */
typedef struct pbgz_options {
    uint32_t struct_size;   /* set to sizeof(pbgz_options) */
    int      mode;          /* PBGZ_MODE_ARCHIVE / PBGZ_MODE_FAST */
    int      level;         /* 1..9, also selects the I/O block size */
    int      threads;       /* >= 1; 0 means 1 in library mode */
    int      embed_ref;     /* 1: pack the reference into the archive */
    int      eager_qual_prior; /* 1: train/publish QUAL prior before compression when input size is unknown */
    int      write_index;   /* 1: write <file>.pbgzi on close */
    int      src_file_type; /* PBGZ_SRC_*; 0 = auto */
    int      log_level;     /* 0..6, 6 = off */
    int      quiet;         /* 1: no banners/statistics on stderr */
    uint32_t block_size;    /* 0 = derive from level */
    const char *reference;  /* FASTA path, optional */
    const char *ni;         /* .ni path, optional */
    const char *filename;   /* diagnostic/default index name, optional */
    const char *index_path; /* explicit .pbgzi output, optional */
} pbgz_options;

/* Opaque session object (reader or writer). */
typedef struct pbgz_session pbgz_session;

/* Open a reader/writer over host IO. The session takes ownership of the io
   callbacks (io->close, if set, is called exactly once by pbgz_*_close). */
pbgz_session *pbgz_reader_open(const pbgz_io *io, const pbgz_options *opt);
pbgz_session *pbgz_writer_open(const pbgz_io *io, const pbgz_options *opt);

/* Reader: returns the SAM header text (caller frees with pbgz_free) and its
   length. A file without a header block returns PBGZ_OK with *text == NULL. */
int pbgz_reader_header(pbgz_session *session, char **text, size_t *len);

/* Reader: 1 = one record line (without the trailing newline), 0 = EOF,
   <0 = error. The line is allocated by pbgz; free it with pbgz_free(). */
int pbgz_reader_read(pbgz_session *session, char **line, size_t *len);

/* Reader: reposition to the first block that may cover [beg,end) using
   <filename>.pbgzi. Must be called after pbgz_reader_header() (or
   pbgz_reader_bam_header()); records before beg inside that block are returned
   unfiltered (the caller filters). */
int pbgz_reader_seek(pbgz_session *session, int tid, int64_t beg, int64_t end);

/* Raw BAM reader API. Valid for SAM/BAM archives and avoids the SAM-text
   round-trip: decoding yields the native BAM byte stream. Must be chosen before
   the reader engine starts (otherwise a text-mode engine is already running).
   pbgz_reader_bam_header returns a complete BAM header starting with "BAM\1";
   pbgz_reader_read_bam returns one BAM record body (core fields + data, without
   the leading block_size) per call. Both allocations are freed with pbgz_free(). */
int pbgz_reader_bam_header(pbgz_session *session, void **hdr, size_t *len);
int pbgz_reader_read_bam(pbgz_session *session, void **record, size_t *len);

/* Writer: header and record lines. A missing trailing '\n' is added. */
int pbgz_writer_header(pbgz_session *session, const char *text, size_t len);
int pbgz_writer_write(pbgz_session *session, const char *line, size_t len);

/* Raw BAM input, valid for archive and fast writers: a complete BAM header
   (starting with "BAM\1") and complete BAM record bodies (core fields + b->data,
   without the leading block_size). The BAM structured-column path encodes the
   records directly; both modes use it. */
int pbgz_writer_bam_header(pbgz_session *session, const void *hdr, size_t len);
int pbgz_writer_write_bam(pbgz_session *session, const void *record, size_t len);
/* Batched form: data is a sequence of [LE32 length][BAM record] entries. */
int pbgz_writer_write_bam_batch(pbgz_session *session, const void *data, size_t len);

/* Request a block cut at the current complete-line boundary. The writer pipeline
   is asynchronous; call pbgz_writer_close() or hts_flush's host flush for the
   final durability point. */
int pbgz_writer_flush(pbgz_session *session);

/* Ask the writer to build an index at close. index_path may be NULL to use
   <filename>.pbgzi. Must be called before pbgz_writer_close(). */
int pbgz_writer_set_index(pbgz_session *session, const char *index_path);

/* Options that may be changed after open but before the first header/record.
   They return PBGZ_ERR_STATE once the engine has started. */
int pbgz_session_set_threads(pbgz_session *session, int threads);
int pbgz_session_set_level(pbgz_session *session, int level);
int pbgz_session_set_reference(pbgz_session *session, const char *fasta,
                               const char *ni);
/* Request only the given PBGZ_FIELD_* columns from a library reader. Must be
   called before data records are read; fields outside the mask are skipped
   (reference-coded SEQ/QUAL/AUX need not be decoded). */
int pbgz_session_set_required_fields(pbgz_session *session, uint32_t fields);

int pbgz_reader_close(pbgz_session *session);
int pbgz_writer_close(pbgz_session *session);

const char *pbgz_last_error(pbgz_session *session);
void pbgz_free(void *ptr);

/* Build <pbgz_file>.pbgzi (or index_file when non-NULL). The input must be a
   coordinate-sorted SAM/BAM pbgz file. Returns PBGZ_OK on success. */
int pbgz_index_build(const char *pbgz_file, const char *index_file, int threads);

/* Build a reusable PBGZ reference index (.ni) from a FASTA/.gz FASTA.
   threads must be >= 1. Returns PBGZ_OK on success. */
int pbgz_makeref(const char *fasta_file, const char *ni_file, int threads);

/* Load the idxstats sidecar written next to an index (<index_file>.stats).
   Arrays must hold at least nref entries; entries not present are left
   untouched. Returns PBGZ_OK when the sidecar was read, PBGZ_ERR_IO when it is
   missing (older indexes). */
int pbgz_index_read_stats(const char *index_file, uint64_t *mapped,
                          uint64_t *unmapped, int nref, uint64_t *no_coord);

/* Library/file-format version, e.g. "2.3.0". */
const char *pbgz_version(void);

/* C ABI version, e.g. "0.1.0". */
const char *pbgz_api_version(void);

/* Fills opt with library defaults. Returns PBGZ_OK. */
int pbgz_options_init(pbgz_options *opt);

#ifdef __cplusplus
}
#endif

#endif /* PBGZ_PBGZ_H */
