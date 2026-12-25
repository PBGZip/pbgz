/*
 * pbgz_hts_bridge_testcase.cpp - htslib record bridge prototype.
 *
 * This is the conversion the htslib adapter will use:
 *   sam_hdr_str / sam_format1 -> pbgz_writer
 *   pbgz_reader -> sam_hdr_parse / sam_parse1
 *
 * It deliberately stays outside htslib's format dispatch; it validates that the
 * public C ABI preserves headers and bam1_t records byte-for-byte at the SAM
 * text boundary.
 */
#include <gtest/gtest.h>

#include <htslib/sam.h>

#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>

#include "pbgz/pbgz.h"
#include "pbgz/pbgz_hts.h"

namespace {

struct FileCtx {
    FILE *fp;
};

ssize_t fileRead(void *ctx, void *buf, size_t len)
{
    return (ssize_t)fread(buf, 1, len, static_cast<FileCtx *>(ctx)->fp);
}

ssize_t fileWrite(void *ctx, const void *buf, size_t len)
{
    return (ssize_t)fwrite(buf, 1, len, static_cast<FileCtx *>(ctx)->fp);
}

int64_t fileSeek(void *ctx, int64_t off, int whence)
{
    return fseeko(static_cast<FileCtx *>(ctx)->fp, (off_t)off, whence);
}

int64_t fileTell(void *ctx)
{
    return ftello(static_cast<FileCtx *>(ctx)->fp);
}

int fileFlush(void *ctx)
{
    return fflush(static_cast<FileCtx *>(ctx)->fp);
}

std::string formatRecord(const sam_hdr_t *hdr, const bam1_t *b)
{
    kstring_t ks{0, 0, nullptr};
    const int n = sam_format1(hdr, b, &ks);
    std::string out = n >= 0 ? std::string(ks.s, (size_t)n) : std::string();
    free(ks.s);
    return out;
}

}  // namespace

TEST(PbgzHtsBridgeTest, HeaderAndRecordsRoundTrip)
{
    const char *headerText =
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:chr1\tLN:1000\n"
        "@SQ\tSN:chr2\tLN:2000\n";
    sam_hdr_t *hdr = sam_hdr_parse(std::strlen(headerText), headerText);
    ASSERT_NE(nullptr, hdr);

    const char *samLines[] = {
        "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        "r2\t16\tchr1\t20\t30\t4M1I6M\t=\t40\t0\tTGCATGCATGC\tJJJJJJJJJJJ",
        "r3\t4\t*\t0\t0\t*\t*\t0\t0\tNNNN\t####",
        "r4\t0\tchr2\t7\t60\t2S8M\t*\t0\t0\tGGACGTACGT\tHHHHHHHHHH\tNM:i:0\tAS:i:8",
    };

    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);
    FileCtx ctx{fp};
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;
    io.close = nullptr;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 2;
    opt.src_file_type = PBGZ_SRC_SAM;

    pbgz_session *writer = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    const char *hdrText = sam_hdr_str(hdr);
    ASSERT_NE(nullptr, hdrText);
    ASSERT_EQ(PBGZ_OK, pbgz_writer_header(writer, hdrText, std::strlen(hdrText)));

    std::string expected[4];
    for (size_t i = 0; i < 4; ++i) {
        bam1_t *b = bam_init1();
        ASSERT_NE(nullptr, b);
        kstring_t ks{0, 0, nullptr};
        ASSERT_GE(kputsn(samLines[i], std::strlen(samLines[i]), &ks), 0);
        ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
        expected[i] = formatRecord(hdr, b);
        ASSERT_EQ(PBGZ_OK, pbgz_writer_write(writer, expected[i].data(), expected[i].size()));
        free(ks.s);
        bam_destroy1(b);
    }
    ASSERT_EQ(PBGZ_OK, pbgz_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_session *reader = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);

    char *text = nullptr;
    size_t textLen = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(reader, &text, &textLen));
    ASSERT_NE(nullptr, text);
    sam_hdr_t *readHdr = sam_hdr_parse(textLen, text);
    pbgz_free(text);
    ASSERT_NE(nullptr, readHdr);

    for (size_t i = 0; i < 4; ++i) {
        char *line = nullptr;
        size_t lineLen = 0;
        ASSERT_EQ(1, pbgz_reader_read(reader, &line, &lineLen));
        bam1_t *b = bam_init1();
        ASSERT_NE(nullptr, b);
        kstring_t ks{lineLen, lineLen, line};
        ASSERT_GE(sam_parse1(&ks, readHdr, b), 0);
        EXPECT_EQ(expected[i], formatRecord(readHdr, b));
        bam_destroy1(b);
        pbgz_free(line);
    }

    char *line = nullptr;
    size_t lineLen = 0;
    EXPECT_EQ(0, pbgz_reader_read(reader, &line, &lineLen));
    EXPECT_EQ(PBGZ_OK, pbgz_reader_close(reader));

    sam_hdr_destroy(readHdr);
    sam_hdr_destroy(hdr);
    fclose(fp);
}

TEST(PbgzHtsBridgeTest, FastModeAdapterRoundTrip)
{
    const char *headerText =
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:chr1\tLN:1000\n";
    sam_hdr_t *hdr = sam_hdr_parse(std::strlen(headerText), headerText);
    ASSERT_NE(nullptr, hdr);

    const char *samLines[] = {
        "f1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tNM:i:0",
        "f2\t16\tchr1\t50\t20\t5M5S\t*\t0\t0\tTGCATGCATG\tJJJJJJJJJJ",
    };

    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);
    FileCtx ctx{fp};
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 2;
    opt.mode = PBGZ_COMPRESS_MODE_FAST;
    opt.src_file_type = PBGZ_SRC_BAM;

    pbgz_hts_writer *writer = pbgz_hts_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_header(writer, hdr));

    std::string expected[2];
    for (size_t i = 0; i < 2; ++i) {
        bam1_t *b = bam_init1();
        ASSERT_NE(nullptr, b);
        kstring_t ks{0, 0, nullptr};
        ASSERT_GE(kputsn(samLines[i], std::strlen(samLines[i]), &ks), 0);
        ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
        expected[i] = formatRecord(hdr, b);
        ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_write(writer, hdr, b));
        free(ks.s);
        bam_destroy1(b);
    }
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_hts_reader *reader = pbgz_hts_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);
    sam_hdr_t *readHdr = pbgz_hts_reader_header(reader);
    ASSERT_NE(nullptr, readHdr);

    for (size_t i = 0; i < 2; ++i) {
        bam1_t *b = bam_init1();
        ASSERT_NE(nullptr, b);
        ASSERT_EQ(1, pbgz_hts_reader_read(reader, readHdr, b));
        EXPECT_EQ(expected[i], formatRecord(readHdr, b));
        bam_destroy1(b);
    }

    bam1_t *b = bam_init1();
    ASSERT_NE(nullptr, b);
    EXPECT_EQ(0, pbgz_hts_reader_read(reader, readHdr, b));
    bam_destroy1(b);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_close(reader));

    sam_hdr_destroy(readHdr);
    sam_hdr_destroy(hdr);
    fclose(fp);
}

TEST(PbgzHtsBridgeTest, AdapterRoundTrip)
{
    const char *headerText =
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:chr1\tLN:1000\n";
    sam_hdr_t *hdr = sam_hdr_parse(std::strlen(headerText), headerText);
    ASSERT_NE(nullptr, hdr);

    const char *samLines[] = {
        "a1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        "a2\t16\tchr1\t50\t20\t5M5S\t*\t0\t0\tTGCATGCATG\tJJJJJJJJJJ",
    };

    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);
    FileCtx ctx{fp};
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 2;
    opt.src_file_type = PBGZ_SRC_SAM;

    pbgz_hts_writer *writer = pbgz_hts_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_header(writer, hdr));

    std::string expected[2];
    for (size_t i = 0; i < 2; ++i) {
        bam1_t *b = bam_init1();
        ASSERT_NE(nullptr, b);
        kstring_t ks{0, 0, nullptr};
        ASSERT_GE(kputsn(samLines[i], std::strlen(samLines[i]), &ks), 0);
        ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
        expected[i] = formatRecord(hdr, b);
        ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_write(writer, hdr, b));
        free(ks.s);
        bam_destroy1(b);
    }
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_hts_reader *reader = pbgz_hts_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);
    sam_hdr_t *readHdr = pbgz_hts_reader_header(reader);
    ASSERT_NE(nullptr, readHdr);

    for (size_t i = 0; i < 2; ++i) {
        bam1_t *b = bam_init1();
        ASSERT_NE(nullptr, b);
        ASSERT_EQ(1, pbgz_hts_reader_read(reader, readHdr, b));
        EXPECT_EQ(expected[i], formatRecord(readHdr, b));
        bam_destroy1(b);
    }

    bam1_t *b = bam_init1();
    ASSERT_NE(nullptr, b);
    EXPECT_EQ(0, pbgz_hts_reader_read(reader, readHdr, b));
    bam_destroy1(b);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_close(reader));

    sam_hdr_destroy(readHdr);
    sam_hdr_destroy(hdr);
    fclose(fp);
}

TEST(PbgzHtsBridgeTest, AmbiguousPhredNineQualityRoundTrip)
{
    const char *headerText =
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:chr1\tLN:1000\n";
    sam_hdr_t *hdr = sam_hdr_parse(std::strlen(headerText), headerText);
    ASSERT_NE(nullptr, hdr);

    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);
    FileCtx ctx{fp};
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 2;
    opt.src_file_type = PBGZ_SRC_BAM;

    pbgz_hts_writer *writer = pbgz_hts_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_header(writer, hdr));

    bam1_t *b = bam_init1();
    ASSERT_NE(nullptr, b);
    const char *line = "r1\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*";
    kstring_t ks{0, 0, nullptr};
    ASSERT_GE(kputsn(line, std::strlen(line), &ks), 0);
    ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
    free(ks.s);
    /* SAM has no spelling for a 1bp Phred-9 quality: force the BAM byte directly. */
    ASSERT_EQ(1, b->core.l_qseq);
    bam_get_qual(b)[0] = 9;
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_write(writer, hdr, b));
    bam_destroy1(b);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_hts_reader *reader = pbgz_hts_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);
    sam_hdr_t *readHdr = pbgz_hts_reader_header(reader);
    ASSERT_NE(nullptr, readHdr);

    bam1_t *out = bam_init1();
    ASSERT_NE(nullptr, out);
    ASSERT_EQ(1, pbgz_hts_reader_read(reader, readHdr, out));
    ASSERT_EQ(1, out->core.l_qseq);
    EXPECT_EQ(9, bam_get_qual(out)[0]);
    EXPECT_EQ(nullptr, bam_aux_get(out, "q9"));
    bam_destroy1(out);

    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_close(reader));
    sam_hdr_destroy(readHdr);
    sam_hdr_destroy(hdr);
    fclose(fp);
}

TEST(PbgzHtsBridgeTest, RequiredFieldsPartialDecode)
{
    const char *headerText =
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:chr1\tLN:1000\n";
    sam_hdr_t *hdr = sam_hdr_parse(std::strlen(headerText), headerText);
    ASSERT_NE(nullptr, hdr);

    const char *samLines[] = {
        "p1\t99\tchr1\t50\t20\t5M5S\t=\t80\t40\tACGTACGTAC\tIIIIIIIIII\tNM:i:0",
        "p2\t4\t*\t0\t0\t*\t*\t0\t0\tNNNN\t####",
    };

    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);
    FileCtx ctx{fp};
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 2;

    pbgz_hts_writer *writer = pbgz_hts_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_header(writer, hdr));
    for (const char *line : samLines) {
        bam1_t *b = bam_init1();
        ASSERT_NE(nullptr, b);
        kstring_t ks{0, 0, nullptr};
        ASSERT_GE(kputsn(line, std::strlen(line), &ks), 0);
        ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
        ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_write(writer, hdr, b));
        free(ks.s);
        bam_destroy1(b);
    }
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_hts_reader *reader = pbgz_hts_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_reader_set_required_fields(
                           reader, PBGZ_FIELD_FLAG | PBGZ_FIELD_MAPQ | PBGZ_FIELD_RNEXT));
    sam_hdr_t *readHdr = pbgz_hts_reader_header(reader);
    ASSERT_NE(nullptr, readHdr);

    bam1_t *out = bam_init1();
    ASSERT_NE(nullptr, out);
    ASSERT_EQ(1, pbgz_hts_reader_read(reader, readHdr, out));
    EXPECT_EQ(99, out->core.flag);
    EXPECT_EQ(20, out->core.qual);
    EXPECT_EQ(0, out->core.tid);
    EXPECT_EQ(0, out->core.mtid);
    EXPECT_EQ(0, out->core.l_qseq);
    ASSERT_EQ(1, pbgz_hts_reader_read(reader, readHdr, out));
    EXPECT_EQ(4, out->core.flag);
    EXPECT_EQ(-1, out->core.tid);
    EXPECT_EQ(-1, out->core.mtid);
    EXPECT_EQ(0, out->core.l_qseq);
    EXPECT_EQ(0, pbgz_hts_reader_read(reader, readHdr, out));
    bam_destroy1(out);
    sam_hdr_destroy(readHdr);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_close(reader));

    sam_hdr_destroy(hdr);
    fclose(fp);
}

TEST(PbgzHtsBridgeTest, ArgumentValidation)
{
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_header(nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_write(nullptr, nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_set_index(nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_set_threads(nullptr, 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_set_level(nullptr, 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_set_reference(nullptr, nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_flush(nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_writer_close(nullptr));
    EXPECT_EQ(nullptr, pbgz_hts_writer_open(nullptr, nullptr));
    EXPECT_STREQ("", pbgz_hts_last_error(nullptr));

    EXPECT_EQ(nullptr, pbgz_hts_reader_header(nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_reader_read(nullptr, nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_reader_seek(nullptr, 0, 0, 0));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_reader_set_threads(nullptr, 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_reader_set_reference(nullptr, nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_reader_set_required_fields(nullptr, PBGZ_FIELD_FLAG));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_hts_reader_close(nullptr));
    EXPECT_EQ(nullptr, pbgz_hts_reader_open(nullptr, nullptr));
    EXPECT_STREQ("", pbgz_hts_reader_last_error(nullptr));
}

TEST(PbgzHtsBridgeTest, SettersFlushIndexAndSeek)
{
    const std::string path = "pbgz_hts_state.pbgz";
    const std::string index = path + ".pbgzi";
    std::remove(path.c_str());
    std::remove(index.c_str());
    std::remove((index + ".stats").c_str());

    FILE *fp = fopen(path.c_str(), "wb+");
    ASSERT_NE(nullptr, fp);
    FileCtx ctx{fp};
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    const char *headerText =
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:chr1\tLN:1000\n";
    sam_hdr_t *hdr = sam_hdr_parse(std::strlen(headerText), headerText);
    ASSERT_NE(nullptr, hdr);

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.src_file_type = PBGZ_SRC_SAM;
    opt.filename = path.c_str();

    pbgz_hts_writer *w = pbgz_hts_writer_open(&io, &opt);
    ASSERT_NE(nullptr, w);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_set_threads(w, 2));
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_set_level(w, 1));
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_set_reference(w, nullptr, nullptr));
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_set_index(w, index.c_str()));
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_header(w, hdr));

    bam1_t *b = bam_init1();
    ASSERT_NE(nullptr, b);
    const char *line = "r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
    kstring_t ks{0, 0, nullptr};
    ASSERT_GE(kputsn(line, std::strlen(line), &ks), 0);
    ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_write(w, hdr, b));
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_flush(w));
    EXPECT_EQ(PBGZ_OK, pbgz_hts_writer_close(w));
    free(ks.s);
    bam_destroy1(b);
    sam_hdr_destroy(hdr);
    fclose(fp);

    EXPECT_TRUE(std::ifstream(index).good());
    uint64_t mapped = 0, unmapped = 0, noCoord = 0;
    EXPECT_EQ(PBGZ_OK, pbgz_index_read_stats(index.c_str(), &mapped, &unmapped, 1,
                                             &noCoord));
    EXPECT_EQ(1u, mapped);
    EXPECT_EQ(0u, unmapped);
    EXPECT_EQ(0u, noCoord);

    fp = fopen(path.c_str(), "rb");
    ASSERT_NE(nullptr, fp);
    FileCtx rctx{fp};
    pbgz_io rio;
    std::memset(&rio, 0, sizeof(rio));
    rio.ctx = &rctx;
    rio.read = fileRead;
    rio.seek = fileSeek;
    rio.tell = fileTell;

    pbgz_hts_reader *r = pbgz_hts_reader_open(&rio, &opt);
    ASSERT_NE(nullptr, r);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_set_threads(r, 2));
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_set_reference(r, nullptr, nullptr));
    sam_hdr_t *readHdr = pbgz_hts_reader_header(r);
    ASSERT_NE(nullptr, readHdr);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_seek(r, 0, 1, 20));
    bam1_t *rb = bam_init1();
    ASSERT_NE(nullptr, rb);
    EXPECT_EQ(1, pbgz_hts_reader_read(r, readHdr, rb));
    EXPECT_EQ(std::string("r1"), std::string(bam_get_qname(rb)));
    bam_destroy1(rb);
    sam_hdr_destroy(readHdr);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_close(r));
    fclose(fp);

    std::remove(path.c_str());
    std::remove(index.c_str());
    std::remove((index + ".stats").c_str());
}
