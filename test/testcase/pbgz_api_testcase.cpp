/*
 * pbgz_api_testcase.cpp - public C ABI smoke tests.
 *
 * These exercise the same record-streaming path the htslib adapter will use:
 * host callbacks -> pbgz_writer -> pbgz_reader -> host callbacks.
 */
#include <gtest/gtest.h>

#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <sys/types.h>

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

}  // namespace

TEST(PbgzApiTest, VersionAndDefaults)
{
    EXPECT_STREQ("2.3.0", pbgz_version());
    EXPECT_STREQ("0.1.0", pbgz_api_version());

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    EXPECT_EQ((uint32_t)sizeof(pbgz_options), opt.struct_size);
    EXPECT_EQ(PBGZ_COMPRESS_MODE_ARCHIVE, opt.mode);
    EXPECT_EQ(5, opt.level);
    EXPECT_EQ(1, opt.threads);
    EXPECT_EQ(1, opt.quiet);
}

TEST(PbgzApiTest, ReaderSeekUsesIndex)
{
    const std::string path = "pbgz_api_seek.pbgz";
    const std::string index = path + ".pbgzi";
    std::remove(path.c_str());
    std::remove(index.c_str());

    FILE *fp = fopen(path.c_str(), "wb+");
    ASSERT_NE(nullptr, fp);

    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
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
    opt.filename = path.c_str();

    pbgz_session *writer = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    const char *header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:1000000\n";
    ASSERT_EQ(PBGZ_OK, pbgz_writer_header(writer, header, std::strlen(header)));
    for (int i = 0; i < 12000; ++i) {
        const std::string record = "q" + std::to_string(i) + "\t0\tchrA\t" +
                                   std::to_string(i + 1) +
                                   "\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
        ASSERT_EQ(PBGZ_OK, pbgz_writer_write(writer, record.data(), record.size()));
    }
    ASSERT_EQ(PBGZ_OK, pbgz_writer_close(writer));
    ASSERT_EQ(PBGZ_OK, pbgz_index_build(path.c_str(), nullptr, 2));

    /* The idxstats sidecar lives next to the index and must match the records. */
    uint64_t mapped = 0, unmapped = 0, noCoord = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_index_read_stats(index.c_str(), &mapped, &unmapped, 1,
                                             &noCoord));
    EXPECT_EQ(12000u, mapped);
    EXPECT_EQ(0u, unmapped);
    EXPECT_EQ(0u, noCoord);

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_session *reader = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);
    char *text = nullptr;
    size_t textLen = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(reader, &text, &textLen));
    pbgz_free(text);

    /* First-block seek must restart cleanly as well (the header block is not
       emitted, so the writer reorder base has to start at block 1). */
    ASSERT_EQ(PBGZ_OK, pbgz_reader_seek(reader, 0, 1, 5));
    char *firstLine = nullptr;
    size_t firstLen = 0;
    ASSERT_EQ(1, pbgz_reader_read(reader, &firstLine, &firstLen));
    EXPECT_NE(std::string::npos, std::string(firstLine, firstLen).find("\tchrA\t1\t"));
    pbgz_free(firstLine);

    /* 12000 records at level 1 split into 10000 + 2000; position 11000 must
       start at the second data block. */
    ASSERT_EQ(PBGZ_OK, pbgz_reader_seek(reader, 0, 11000, 11000));

    int count = 0;
    char *line = nullptr;
    size_t lineLen = 0;
    int rc = 0;
    while ((rc = pbgz_reader_read(reader, &line, &lineLen)) == 1) {
        if (count == 0) {
            const std::string first(line, lineLen);
            EXPECT_NE(std::string::npos, first.find("\tchrA\t10001\t"));
        }
        ++count;
        pbgz_free(line);
        line = nullptr;
    }
    EXPECT_EQ(0, rc);
    EXPECT_EQ(2000, count);
    EXPECT_EQ(PBGZ_OK, pbgz_reader_close(reader));

    fclose(fp);
    std::remove(path.c_str());
    std::remove(index.c_str());
    std::remove((index + ".stats").c_str());
}

TEST(PbgzApiTest, HeaderOnlyRoundTrip)
{
    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);

    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.src_file_type = PBGZ_SRC_SAM;

    pbgz_session *writer = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    const char *header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
    ASSERT_EQ(PBGZ_OK, pbgz_writer_header(writer, header, std::strlen(header)));
    ASSERT_EQ(PBGZ_OK, pbgz_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_session *reader = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);
    char *text = nullptr;
    size_t textLen = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(reader, &text, &textLen));
    ASSERT_NE(nullptr, text);
    EXPECT_NE(std::string::npos, std::string(text, textLen).find("@SQ\tSN:chr1"));
    pbgz_free(text);

    char *line = nullptr;
    size_t lineLen = 0;
    EXPECT_EQ(0, pbgz_reader_read(reader, &line, &lineLen));
    EXPECT_EQ(PBGZ_OK, pbgz_reader_close(reader));

    fclose(fp);
}

TEST(PbgzApiTest, SessionRoundTrip)
{
    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);

    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;
    /* Keep the FILE open across the writer/reader sessions. */
    io.close = nullptr;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 2;
    opt.src_file_type = PBGZ_SRC_SAM;
    opt.filename = nullptr;

    pbgz_session *writer = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);

    const char *header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
    ASSERT_EQ(PBGZ_OK, pbgz_writer_header(writer, header, std::strlen(header)));

    const char *records[] = {
        "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        "r2\t0\tchr1\t20\t60\t10M\t*\t0\t0\tTGCATGCATG\tJJJJJJJJJJ",
    };
    for (const char *record : records) {
        ASSERT_EQ(PBGZ_OK, pbgz_writer_write(writer, record, std::strlen(record)));
    }
    ASSERT_EQ(PBGZ_OK, pbgz_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));

    pbgz_session *reader = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);

    char *text = nullptr;
    size_t textLen = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(reader, &text, &textLen));
    ASSERT_NE(nullptr, text);
    EXPECT_NE(std::string::npos, std::string(text, textLen).find("@SQ\tSN:chr1"));
    pbgz_free(text);

    for (const char *expected : records) {
        char *line = nullptr;
        size_t lineLen = 0;
        ASSERT_EQ(1, pbgz_reader_read(reader, &line, &lineLen));
        EXPECT_EQ(std::string(expected), std::string(line, lineLen));
        pbgz_free(line);
    }

    char *line = nullptr;
    size_t lineLen = 0;
    EXPECT_EQ(0, pbgz_reader_read(reader, &line, &lineLen));
    ASSERT_EQ(PBGZ_OK, pbgz_reader_close(reader));

    fclose(fp);
}

TEST(PbgzApiTest, NonseekableStreamRoundTrip)
{
    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);

    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = nullptr;    /* stdin/stdout-style pipe stream */
    io.tell = nullptr;
    io.flush = fileFlush;
    io.close = nullptr;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 2;
    opt.src_file_type = PBGZ_SRC_SAM;
    opt.filename = nullptr;

    pbgz_session *writer = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, writer);
    const char *header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
    ASSERT_EQ(PBGZ_OK, pbgz_writer_header(writer, header, std::strlen(header)));
    const char *records[] = {
        "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        "r2\t0\tchr1\t20\t60\t10M\t*\t0\t0\tTGCATGCATG\tJJJJJJJJJJ",
    };
    for (const char *record : records) {
        ASSERT_EQ(PBGZ_OK, pbgz_writer_write(writer, record, std::strlen(record)));
    }
    ASSERT_EQ(PBGZ_OK, pbgz_writer_close(writer));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_session *reader = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, reader);
    char *text = nullptr;
    size_t textLen = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(reader, &text, &textLen));
    ASSERT_NE(nullptr, text);
    EXPECT_NE(std::string::npos, std::string(text, textLen).find("@SQ\tSN:chr1"));
    pbgz_free(text);

    for (const char *expected : records) {
        char *line = nullptr;
        size_t lineLen = 0;
        ASSERT_EQ(1, pbgz_reader_read(reader, &line, &lineLen));
        EXPECT_EQ(std::string(expected), std::string(line, lineLen));
        pbgz_free(line);
    }
    char *line = nullptr;
    size_t lineLen = 0;
    EXPECT_EQ(0, pbgz_reader_read(reader, &line, &lineLen));
    ASSERT_EQ(PBGZ_OK, pbgz_reader_close(reader));
    fclose(fp);
}

TEST(PbgzApiTest, MakeReferenceIndex)
{
    const std::string fasta = "pbgz_makeref_test.fa";
    const std::string ni = fasta + ".ni";
    const std::string ni2 = fasta + ".second.ni";
    std::remove(fasta.c_str());
    std::remove(ni.c_str());
    std::remove(ni2.c_str());

    FILE *fp = fopen(fasta.c_str(), "wb");
    ASSERT_NE(nullptr, fp);
    fputs(">chrA\nACGTACGTAC\n>chrB\nTTTT\n", fp);
    fclose(fp);

    EXPECT_EQ(PBGZ_OK, pbgz_makeref(fasta.c_str(), ni.c_str(), 2));
    FILE *in = fopen(ni.c_str(), "rb");
    ASSERT_NE(nullptr, in);
    char magic[4] = {0};
    ASSERT_EQ(4u, fread(magic, 1, 4, in));
    EXPECT_EQ(0, memcmp(magic, "PBGZ", 4));
    fseek(in, 0, SEEK_END);
    EXPECT_GT(ftell(in), 4L);
    fclose(in);

    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_makeref(fasta.c_str(), fasta.c_str(), 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_makeref(fasta.c_str(), ni.c_str(), 0));
    EXPECT_EQ(PBGZ_ERR_FORMAT, pbgz_makeref(ni.c_str(), ni2.c_str(), 1));
    EXPECT_EQ(PBGZ_ERR_IO, pbgz_makeref("pbgz_makeref_missing.fa", ni2.c_str(), 1));

    std::remove(fasta.c_str());
    std::remove(ni.c_str());
    std::remove(ni2.c_str());
}

TEST(PbgzApiTest, ArgumentValidation)
{
    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_options_init(nullptr));

    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    EXPECT_EQ(nullptr, pbgz_reader_open(nullptr, &opt));
    EXPECT_EQ(nullptr, pbgz_writer_open(nullptr, &opt));
    EXPECT_EQ(nullptr, pbgz_reader_open(&io, &opt));
    EXPECT_EQ(nullptr, pbgz_writer_open(&io, &opt));

    char *text = nullptr;
    size_t len = 0;
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_header(nullptr, &text, &len));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_read(nullptr, &text, &len));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_header(nullptr, "x", 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_write(nullptr, "x", 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_flush(nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_set_index(nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_seek(nullptr, 0, 0, 0));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_close(nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_close(nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_session_set_threads(nullptr, 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_session_set_level(nullptr, 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_session_set_reference(nullptr, nullptr, nullptr));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_session_set_required_fields(nullptr, PBGZ_FIELD_FLAG));
    EXPECT_STREQ("", pbgz_last_error(nullptr));
    EXPECT_STREQ("", pbgz_hts_reader_last_error(nullptr));
    pbgz_free(nullptr);

    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_index_build(nullptr, nullptr, 1));
    uint64_t mapped = 0, unmapped = 0, noCoord = 0;
    EXPECT_EQ(PBGZ_ERR_IO,
              pbgz_index_read_stats("/no/such/pbgz-index", &mapped, &unmapped, 1,
                                    &noCoord));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_index_read_stats(nullptr, nullptr, nullptr, 0, nullptr));
}

TEST(PbgzApiTest, WriterStateSettersAndFlush)
{
    const std::string path = "pbgz_api_state.pbgz";
    const std::string index = path + ".pbgzi";
    std::remove(path.c_str());
    std::remove(index.c_str());
    std::remove((index + ".stats").c_str());

    FILE *fp = fopen(path.c_str(), "wb+");
    ASSERT_NE(nullptr, fp);
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.threads = 1;
    opt.src_file_type = PBGZ_SRC_SAM;
    opt.filename = path.c_str();

    pbgz_session *w = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, w);
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_session_set_threads(w, 0));
    EXPECT_EQ(PBGZ_OK, pbgz_session_set_threads(w, 2));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_session_set_level(w, 0));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_session_set_level(w, 10));
    EXPECT_EQ(PBGZ_OK, pbgz_session_set_level(w, 1));
    EXPECT_EQ(PBGZ_OK, pbgz_session_set_reference(w, nullptr, nullptr));
    EXPECT_EQ(PBGZ_OK, pbgz_writer_set_index(w, index.c_str()));

    const char *header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
    EXPECT_EQ(PBGZ_OK, pbgz_writer_header(w, header, std::strlen(header)));
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_writer_header(w, header, std::strlen(header)));
    EXPECT_EQ(PBGZ_OK, pbgz_writer_flush(w));

    const char *records[] = {
        "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        "u1\t4\tchr1\t20\t0\t*\t*\t0\t0\tACGT\tIIII",
        "u2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII",
    };
    for (const char *r : records) {
        EXPECT_EQ(PBGZ_OK, pbgz_writer_write(w, r, std::strlen(r)));
        EXPECT_EQ(PBGZ_OK, pbgz_writer_flush(w));
    }
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_session_set_threads(w, 1));
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_session_set_level(w, 1));
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_session_set_reference(w, nullptr, nullptr));
    EXPECT_EQ(PBGZ_OK, pbgz_writer_close(w));
    fclose(fp);

    EXPECT_TRUE(std::ifstream(index).good());
    EXPECT_TRUE(std::ifstream(index + ".stats").good());

    uint64_t mapped = 0, unmapped = 0, noCoord = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_index_read_stats(index.c_str(), &mapped, &unmapped, 1,
                                             &noCoord));
    EXPECT_EQ(1u, mapped);
    EXPECT_EQ(1u, unmapped);
    EXPECT_EQ(1u, noCoord);

    std::remove(path.c_str());
    std::remove(index.c_str());
    std::remove((index + ".stats").c_str());
}

TEST(PbgzApiTest, ReaderStateAndSeekEdges)
{
    const std::string path = "pbgz_api_seek_edges.pbgz";
    const std::string index = path + ".pbgzi";
    std::remove(path.c_str());
    std::remove(index.c_str());
    std::remove((index + ".stats").c_str());

    FILE *fp = fopen(path.c_str(), "wb+");
    ASSERT_NE(nullptr, fp);
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.src_file_type = PBGZ_SRC_SAM;
    opt.filename = path.c_str();

    pbgz_session *w = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, w);
    const char *header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
    ASSERT_EQ(PBGZ_OK, pbgz_writer_header(w, header, std::strlen(header)));
    for (int i = 0; i < 100; ++i) {
        const std::string r = "r" + std::to_string(i) + "\t0\tchr1\t" +
                              std::to_string(i + 1) + "\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
        ASSERT_EQ(PBGZ_OK, pbgz_writer_write(w, r.data(), r.size()));
    }
    ASSERT_EQ(PBGZ_OK, pbgz_writer_close(w));
    ASSERT_EQ(PBGZ_OK, pbgz_index_build(path.c_str(), index.c_str(), 1));

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_session *r = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, r);
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_seek(r, -1, 0, 0));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_seek(r, 0, -1, 0));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_seek(r, 0, 10, 5));
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_reader_seek(r, 0, 0, 10));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_header(r, header, std::strlen(header)));
    EXPECT_EQ(PBGZ_OK, pbgz_session_set_threads(r, 2));
    EXPECT_EQ(PBGZ_OK, pbgz_session_set_level(r, 2));
    EXPECT_EQ(PBGZ_OK, pbgz_session_set_reference(r, nullptr, nullptr));

    char *text = nullptr;
    size_t len = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(r, &text, &len));
    pbgz_free(text);
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(r, &text, &len));
    pbgz_free(text);
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_reader_seek(r, 0, 10, 5));
    /* The reader may be reconfigured after its header: it restarts from the
       beginning with the new worker count and skips the cached header. */
    EXPECT_EQ(PBGZ_OK, pbgz_session_set_threads(r, 1));
    {
        char *firstLine = nullptr;
        size_t firstLen = 0;
        EXPECT_EQ(1, pbgz_reader_read(r, &firstLine, &firstLen));
        EXPECT_NE(nullptr, firstLine);
        EXPECT_EQ(0u, std::strncmp(firstLine, "r0\t", 3));
        pbgz_free(firstLine);
    }
    /* Once records have been consumed, a mid-stream thread change would
       rewind and duplicate them; only post-header/initial state is allowed. */
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_session_set_threads(r, 2));
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_session_set_level(r, 1));
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_session_set_reference(r, nullptr, nullptr));

    /* Unknown tid: the index has no block, so the reader immediately reports EOF. */
    EXPECT_EQ(PBGZ_OK, pbgz_reader_seek(r, 99, 0, 10));
    char *line = nullptr;
    size_t lineLen = 0;
    EXPECT_EQ(0, pbgz_reader_read(r, &line, &lineLen));
    EXPECT_EQ(PBGZ_OK, pbgz_reader_close(r));

    /* Missing index: seek has to fail with IO, not ARG/STATE. */
    std::remove(index.c_str());
    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    r = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, r);
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(r, &text, &len));
    pbgz_free(text);
    EXPECT_EQ(PBGZ_ERR_IO, pbgz_reader_seek(r, 0, 0, 10));
    EXPECT_EQ(PBGZ_OK, pbgz_reader_close(r));

    fclose(fp);
    std::remove(path.c_str());
    std::remove((index + ".stats").c_str());
}

TEST(PbgzApiTest, FastModeArgumentAndStateErrors)
{
    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.mode = PBGZ_COMPRESS_MODE_FAST;
    opt.src_file_type = PBGZ_SRC_BAM;

    pbgz_session *w = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, w);
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_bam_header(w, nullptr, 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_bam_header(w, "x", 0));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_write_bam(w, nullptr, 1));
    EXPECT_EQ(PBGZ_ERR_ARG, pbgz_writer_write_bam(w, "x", 0));
    const char *text = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_writer_header(w, text, std::strlen(text)));
    /* BAM structured columns are indexed in both archive and fast modes. */
    EXPECT_EQ(PBGZ_OK, pbgz_writer_set_index(w, nullptr));
    const char bamHeader[] = {'B', 'A', 'M', 1, 0, 0, 0, 0, 0, 0, 0, 0};
    EXPECT_EQ(PBGZ_OK, pbgz_writer_bam_header(w, bamHeader, sizeof(bamHeader)));
    EXPECT_EQ(PBGZ_ERR_STATE, pbgz_writer_bam_header(w, bamHeader, sizeof(bamHeader)));
    EXPECT_EQ(PBGZ_OK, pbgz_writer_close(w));
    fclose(fp);
}

TEST(PbgzApiTest, ConcatenatedPackagesReadAsOneStream)
{
    FILE *fp = tmpfile();
    ASSERT_NE(nullptr, fp);
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    FileCtx ctx{fp};
    io.ctx = &ctx;
    io.write = fileWrite;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;
    io.flush = fileFlush;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.src_file_type = PBGZ_SRC_SAM;

    const char *header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
    const char *records[][2] = {
        {"a1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
         "a2\t0\tchr1\t20\t60\t10M\t*\t0\t0\tTGCATGCATG\tJJJJJJJJJJ"},
        {"b1\t0\tchr1\t40\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
         "b2\t0\tchr1\t60\t60\t10M\t*\t0\t0\tTGCATGCATG\tJJJJJJJJJJ"},
    };

    for (int pkg = 0; pkg < 2; ++pkg) {
        pbgz_session *w = pbgz_writer_open(&io, &opt);
        ASSERT_NE(nullptr, w);
        ASSERT_EQ(PBGZ_OK, pbgz_writer_header(w, header, std::strlen(header)));
        for (int i = 0; i < 2; ++i) {
            ASSERT_EQ(PBGZ_OK, pbgz_writer_write(w, records[pkg][i],
                                                 std::strlen(records[pkg][i])));
        }
        ASSERT_EQ(PBGZ_OK, pbgz_writer_close(w));
    }

    ASSERT_EQ(0, fseeko(fp, 0, SEEK_SET));
    pbgz_session *r = pbgz_reader_open(&io, &opt);
    ASSERT_NE(nullptr, r);
    char *text = nullptr;
    size_t len = 0;
    ASSERT_EQ(PBGZ_OK, pbgz_reader_header(r, &text, &len));
    pbgz_free(text);

    int count = 0;
    char *line = nullptr;
    size_t lineLen = 0;
    while (pbgz_reader_read(r, &line, &lineLen) == 1) {
        EXPECT_NE('@', line[0]);  // no header line may leak
        EXPECT_NE(std::string::npos, std::string(line, lineLen).find("\tchr1\t"));
        ++count;
        pbgz_free(line);
        line = nullptr;
    }
    EXPECT_EQ(4, count);
    EXPECT_EQ(PBGZ_OK, pbgz_reader_close(r));
    fclose(fp);
}
