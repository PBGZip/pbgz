/*
 * pbgz_glue.c - htslib <-> libpbgz glue.
 *
 * Kept in htslib's source tree (C, no C++/STL exposure) so hts.c/sam.c can call
 * the pbgz format through a few opaque void* functions.
 */
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/hfile.h>

#include "pbgz/pbgz.h"
#include "pbgz/pbgz_hts.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef struct {
    hFILE *fp;
} pbgz_hfile_ctx;

static ssize_t pbgz_hread(void *ctx, void *buf, size_t len)
{
    pbgz_hfile_ctx *c = (pbgz_hfile_ctx *)ctx;
    return hread(c->fp, buf, len);
}

static ssize_t pbgz_hwrite(void *ctx, const void *buf, size_t len)
{
    pbgz_hfile_ctx *c = (pbgz_hfile_ctx *)ctx;
    return hwrite(c->fp, buf, len);
}

static int64_t pbgz_hseek(void *ctx, int64_t off, int whence)
{
    pbgz_hfile_ctx *c = (pbgz_hfile_ctx *)ctx;
    off_t r = hseek(c->fp, (off_t)off, whence);
    return (int64_t)r;
}

static int64_t pbgz_htell(void *ctx)
{
    pbgz_hfile_ctx *c = (pbgz_hfile_ctx *)ctx;
    return (int64_t)htell(c->fp);
}

static int pbgz_hflush(void *ctx)
{
    pbgz_hfile_ctx *c = (pbgz_hfile_ctx *)ctx;
    return hflush(c->fp);
}

static pbgz_io make_io(pbgz_hfile_ctx *ctx)
{
    pbgz_io io;
    memset(&io, 0, sizeof(io));
    io.ctx = ctx;
    io.read = pbgz_hread;
    io.write = pbgz_hwrite;
    io.seek = pbgz_hseek;
    io.tell = pbgz_htell;
    io.flush = pbgz_hflush;
    io.close = NULL;   /* htslib owns the hFILE and closes it in hts_close */
    return io;
}

static void fill_options(pbgz_options *opt, const char *fn, int level, int threads)
{
    pbgz_options_init(opt);
    opt->level = (level >= 1 && level <= 9) ? level : 5;
    opt->threads = threads > 0 ? threads : 1;
    opt->filename = fn;
    opt->quiet = 1;
    opt->src_file_type = PBGZ_SRC_SAM;
}

/* Opaque handle: session + the hFILE-backed io context. */
typedef struct {
    pbgz_hfile_ctx io;
    pbgz_hts_reader *reader;
    int region_active;
    int region_tid;
    int64_t region_beg;
    int64_t region_end;
    struct pbgz_region {
        int tid;
        int64_t beg, end;
    } *regions;
    int n_regions;
} pbgz_glue_reader;

typedef struct {
    pbgz_hfile_ctx io;
    pbgz_hts_writer *writer;
    hFILE *sink;   /* original host stream (non-seekable case) */
    hFILE *work;   /* temporary seekable file used for that case */
} pbgz_glue_writer;

int pbgz_glue_reader_seek(void *handle, int tid, int64_t beg, int64_t end);
int pbgz_glue_reader_read_region(void *handle, sam_hdr_t *hdr, bam1_t *b);

void *pbgz_glue_reader_open(hFILE *fp, const char *fn)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)calloc(1, sizeof(*g));
    if (g == NULL) {
        return NULL;
    }
    g->io.fp = fp;
    pbgz_io io = make_io(&g->io);
    pbgz_options opt;
    fill_options(&opt, fn, 5, 1);
    opt.src_file_type = PBGZ_SRC_UNKNOWN;
    g->reader = pbgz_hts_reader_open(&io, &opt);
    if (g->reader == NULL) {
        free(g);
        return NULL;
    }
    return g;
}

sam_hdr_t *pbgz_glue_reader_header(void *handle)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    return g != NULL ? pbgz_hts_reader_header(g->reader) : NULL;
}

int pbgz_glue_reader_read(void *handle, sam_hdr_t *hdr, bam1_t *b)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    if (g == NULL) {
        return PBGZ_ERR_ARG;
    }
    for (;;) {
        int rc = pbgz_hts_reader_read(g->reader, hdr, b);
        if (rc <= 0) {
            return rc;
        }
        if (g->n_regions > 0) {
            if (b->core.tid < 0 || b->core.flag & BAM_FUNMAP) {
                continue;
            }
            int matched = 0;
            for (int i = 0; i < g->n_regions; ++i) {
                if (b->core.tid == g->regions[i].tid &&
                    b->core.pos < g->regions[i].end &&
                    bam_endpos(b) > g->regions[i].beg) {
                    matched = 1;
                    break;
                }
            }
            if (!matched) {
                continue;
            }
            return rc;
        }
        if (!g->region_active) {
            return rc;
        }
        if (b->core.tid < 0 || b->core.flag & BAM_FUNMAP) {
            continue;
        }
        if (b->core.tid < g->region_tid) {
            continue;
        }
        if (b->core.tid > g->region_tid || b->core.pos >= g->region_end) {
            return 0;
        }
        if (bam_endpos(b) > g->region_beg) {
            return rc;
        }
    }
}

int pbgz_glue_reader_seek(void *handle, int tid, int64_t beg, int64_t end)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    if (g == NULL) {
        return PBGZ_ERR_ARG;
    }
    /* htslib positions are 0-based; pbgz index entries are 1-based. */
    int rc = pbgz_hts_reader_seek(g->reader, tid, beg + 1, end);
    if (rc == PBGZ_OK) {
        g->region_active = 1;
        g->region_tid = tid;
        g->region_beg = beg;
        g->region_end = end;
    }
    return rc;
}

int pbgz_glue_reader_read_region(void *handle, sam_hdr_t *hdr, bam1_t *b)
{
    return pbgz_glue_reader_read(handle, hdr, b);
}

int pbgz_glue_reader_set_regions(void *handle, const hts_reglist_t *reglist, int nreg)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    if (g == NULL || nreg < 0 || (nreg > 0 && reglist == NULL)) {
        return PBGZ_ERR_ARG;
    }
    free(g->regions);
    g->regions = NULL;
    g->n_regions = 0;
    g->region_active = 0;
    if (nreg == 0) {
        return PBGZ_OK;
    }
    size_t total = 0;
    for (int i = 0; i < nreg; ++i) {
        total += reglist[i].count;
    }
    if (total == 0) {
        return PBGZ_OK;
    }
    g->regions = (struct pbgz_region *)calloc(total, sizeof(*g->regions));
    if (g->regions == NULL) {
        return PBGZ_ERR_MEMORY;
    }
    size_t n = 0;
    for (int i = 0; i < nreg; ++i) {
        const hts_reglist_t *r = &reglist[i];
        for (uint32_t j = 0; j < r->count; ++j) {
            g->regions[n].tid = r->tid;
            g->regions[n].beg = r->intervals[j].beg;
            g->regions[n].end = r->intervals[j].end;
            ++n;
        }
    }
    g->n_regions = (int)n;

    /* Optional acceleration: start at the first (lowest tid/beg) interval. The
       read filter still handles all intervals and de-duplicates records. */
    int best = -1;
    for (size_t i = 0; i < n; ++i) {
        if (best < 0 ||
            g->regions[i].tid < g->regions[best].tid ||
            (g->regions[i].tid == g->regions[best].tid &&
             g->regions[i].beg < g->regions[best].beg)) {
            best = (int)i;
        }
    }
    if (best >= 0) {
        (void)pbgz_hts_reader_seek(g->reader, g->regions[best].tid,
                                   g->regions[best].beg + 1,
                                   g->regions[best].end);
    }
    return PBGZ_OK;
}

int pbgz_glue_reader_close(void *handle)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    if (g == NULL) {
        return 0;
    }
    int rc = pbgz_hts_reader_close(g->reader);
    free(g->regions);
    free(g);
    return rc;
}

void *pbgz_glue_writer_open(hFILE *fp, const char *fn, int level, int threads,
                           int fast)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)calloc(1, sizeof(*g));
    if (g == NULL) {
        return NULL;
    }

    /* The PBGZ writer patches the dynamic-meta offset in the file header at
       close. Stdout/pipe targets cannot seek, so stage those in a temp file and
       copy the finished package out on close. */
    hFILE *target = fp;
    off_t saved = htell(fp);
    errno = 0;
    int seekable = hseek(fp, 0, SEEK_END) >= 0;
    if (!seekable) {
        /* A failed probe sets hFILE::has_errno, which would otherwise make the
           later hclose() report an error on an otherwise healthy pipe. */
        fp->has_errno = 0;
        errno = 0;
    } else if (hseek(fp, saved >= 0 ? saved : 0, SEEK_SET) < 0) {
        seekable = 0;
        fp->has_errno = 0;
        errno = 0;
    }
    if (!seekable) {
        const char *tmpdir = getenv("TMPDIR");
        if (tmpdir == NULL || *tmpdir == '\0') {
            tmpdir = "/tmp";
        }
        size_t tlen = strlen(tmpdir) + sizeof("/pbgz-XXXXXX");
        char *tmpl = (char *)malloc(tlen);
        if (tmpl == NULL) {
            free(g);
            return NULL;
        }
        snprintf(tmpl, tlen, "%s/pbgz-XXXXXX", tmpdir);
        int fd = mkstemp(tmpl);
        if (fd >= 0) {
            (void)unlink(tmpl);
        }
        free(tmpl);
        if (fd < 0) {
            free(g);
            return NULL;
        }
        hFILE *tmp = hdopen(fd, "w+");
        if (tmp == NULL) {
            close(fd);
            free(g);
            return NULL;
        }
        g->sink = fp;
        g->work = tmp;
        target = tmp;
    }

    g->io.fp = target;
    pbgz_io io = make_io(&g->io);
    pbgz_options opt;
    fill_options(&opt, fn, level, threads);
    if (fast) {
        opt.mode = PBGZ_COMPRESS_MODE_FAST;
        opt.src_file_type = PBGZ_SRC_BAM;
    }
    g->writer = pbgz_hts_writer_open(&io, &opt);
    if (g->writer == NULL) {
        if (g->work != NULL) {
            int close_rc = hclose(g->work);
            (void)close_rc;
        }
        free(g);
        return NULL;
    }
    return g;
}

int pbgz_glue_writer_header(void *handle, const sam_hdr_t *hdr)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    return g != NULL ? pbgz_hts_writer_header(g->writer, hdr) : PBGZ_ERR_ARG;
}

int pbgz_glue_writer_write(void *handle, const sam_hdr_t *hdr, const bam1_t *b)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    return g != NULL ? pbgz_hts_writer_write(g->writer, hdr, b) : PBGZ_ERR_ARG;
}

int pbgz_glue_writer_set_index(void *handle, const char *index_path)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    return g != NULL ? pbgz_hts_writer_set_index(g->writer, index_path) : PBGZ_ERR_ARG;
}

int pbgz_glue_writer_flush(void *handle)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    return g != NULL ? pbgz_hts_writer_flush(g->writer) : PBGZ_ERR_ARG;
}

int pbgz_glue_reader_set_threads(void *handle, int n)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    return g != NULL ? pbgz_hts_reader_set_threads(g->reader, n) : PBGZ_ERR_ARG;
}

static char *reference_path(const char *fn)
{
    if (fn == NULL) return NULL;
    size_t len = strlen(fn);
    char *p = strdup(fn);
    if (p == NULL) return NULL;
    /* samtools passes the .fai path through hts_set_fai_filename; pbgz wants FASTA. */
    if (len >= 4 && strcmp(p + len - 4, ".fai") == 0) {
        p[len - 4] = '\0';
    }
    return p;
}

int pbgz_glue_reader_set_reference(void *handle, const char *fn)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    if (g == NULL) return PBGZ_ERR_ARG;
    char *ref = reference_path(fn);
    int rc = pbgz_hts_reader_set_reference(g->reader, ref, NULL);
    free(ref);
    return rc;
}

int pbgz_glue_reader_set_required_fields(void *handle, int fields)
{
    pbgz_glue_reader *g = (pbgz_glue_reader *)handle;
    return g != NULL ? pbgz_hts_reader_set_required_fields(g->reader, (uint32_t)fields)
                     : PBGZ_ERR_ARG;
}

int pbgz_glue_writer_set_threads(void *handle, int n)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    return g != NULL ? pbgz_hts_writer_set_threads(g->writer, n) : PBGZ_ERR_ARG;
}

int pbgz_glue_writer_set_level(void *handle, int level)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    return g != NULL ? pbgz_hts_writer_set_level(g->writer, level) : PBGZ_ERR_ARG;
}

int pbgz_glue_writer_set_reference(void *handle, const char *fn)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    if (g == NULL) return PBGZ_ERR_ARG;
    char *ref = reference_path(fn);
    int rc = pbgz_hts_writer_set_reference(g->writer, ref, NULL);
    free(ref);
    return rc;
}

int pbgz_glue_index_build(const char *fn, const char *fnidx, int nthreads)
{
    return pbgz_index_build(fn, fnidx, nthreads);
}

int pbgz_glue_stats(const char *fn, FILE *out, int per_block, int verbose)
{
    if (fn == NULL || out == NULL) return PBGZ_ERR_ARG;
    return pbgz_hts_stats(fn, out, per_block, verbose);
}

int pbgz_glue_index_read_stats(const char *fn, const char *fnidx,
                               uint64_t *mapped, uint64_t *unmapped,
                               int nref, uint64_t *no_coord)
{
    if (fn == NULL) return PBGZ_ERR_ARG;

    char *path = NULL;
    if (fnidx != NULL && *fnidx != '\0') {
        path = strdup(fnidx);
    } else {
        size_t len = strlen(fn) + sizeof(".pbgzi");
        path = malloc(len);
        if (path != NULL) snprintf(path, len, "%s.pbgzi", fn);
    }
    if (path == NULL) return PBGZ_ERR_IO;

    int rc = pbgz_index_read_stats(path, mapped, unmapped, nref, no_coord);
    free(path);
    return rc;
}

int pbgz_glue_writer_close(void *handle)
{
    pbgz_glue_writer *g = (pbgz_glue_writer *)handle;
    if (g == NULL) {
        return 0;
    }
    int rc = pbgz_hts_writer_close(g->writer);

    if (g->work != NULL) {
        if (rc == 0) {
            if (hseek(g->work, 0, SEEK_SET) != 0) {
                rc = PBGZ_ERR_IO;
            } else {
                char buf[1 << 16];
                ssize_t n;
                while ((n = hread(g->work, buf, sizeof(buf))) > 0) {
                    if (hwrite(g->sink, buf, (size_t)n) != n) {
                        rc = PBGZ_ERR_IO;
                        break;
                    }
                }
                if (n < 0) {
                    rc = PBGZ_ERR_IO;
                }
                if (rc == 0 && hflush(g->sink) != 0) {
                    rc = PBGZ_ERR_IO;
                }
            }
        }
        if (hclose(g->work) != 0 && rc == 0) {
            rc = PBGZ_ERR_IO;
        }
    }

    free(g);
    return rc;
}
