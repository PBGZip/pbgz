/*
 * pbgz_block_stat_testcase.cpp - tests for the `pbgz stats` table.
 */
#include <gtest/gtest.h>

#include <htslib/sam.h>

#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>

#include <unistd.h>

#include "pbgz/pbgz.h"
#include "pbgz/pbgz_hts.h"
#include "pbgz_block_stat.h"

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

std::string tempPath()
{
    char tmpl[] = "/tmp/pbgz-block-stat-XXXXXX";
    const int fd = mkstemp(tmpl);
    if (fd >= 0) {
        close(fd);
    }
    return tmpl;
}

class StdoutCapture {
public:
    StdoutCapture()
    {
        path_ = tempPath();
        saved_ = dup(STDOUT_FILENO);
        FILE *fp = fopen(path_.c_str(), "wb");
        if (fp != nullptr) {
            dup2(fileno(fp), STDOUT_FILENO);
            fclose(fp);
        }
    }

    ~StdoutCapture()
    {
        stop();
        if (!path_.empty()) {
            unlink(path_.c_str());
        }
    }

    std::string stop()
    {
        fflush(stdout);
        if (saved_ >= 0) {
            dup2(saved_, STDOUT_FILENO);
            close(saved_);
            saved_ = -1;
        }
        std::ifstream in(path_);
        return std::string(std::istreambuf_iterator<char>(in),
                           std::istreambuf_iterator<char>());
    }

private:
    std::string path_;
    int saved_ = -1;
};

void writeArchive(const std::string &path)
{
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

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 1;
    opt.src_file_type = PBGZ_SRC_SAM;

    pbgz_session *w = pbgz_writer_open(&io, &opt);
    ASSERT_NE(nullptr, w);
    const char *header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
    ASSERT_EQ(PBGZ_OK, pbgz_writer_header(w, header, std::strlen(header)));
    const char *record = "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
    ASSERT_EQ(PBGZ_OK, pbgz_writer_write(w, record, std::strlen(record)));
    ASSERT_EQ(PBGZ_OK, pbgz_writer_close(w));
    fclose(fp);
}

void writeFast(const std::string &path)
{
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
    opt.mode = PBGZ_COMPRESS_MODE_FAST;
    opt.src_file_type = PBGZ_SRC_BAM;

    pbgz_hts_writer *w = pbgz_hts_writer_open(&io, &opt);
    ASSERT_NE(nullptr, w);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_header(w, hdr));

    bam1_t *b = bam_init1();
    ASSERT_NE(nullptr, b);
    const char *line = "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
    kstring_t ks{0, 0, nullptr};
    ASSERT_GE(kputsn(line, std::strlen(line), &ks), 0);
    ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_write(w, hdr, b));
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_close(w));
    free(ks.s);
    bam_destroy1(b);
    sam_hdr_destroy(hdr);
    fclose(fp);
}

}  // namespace

/* Archive-mode BAM written through the bridge, i.e. with an unknown input length. */
void writeArchiveBam(const std::string &path, int numReads, bool variedQuality,
                     bool eagerQualPrior = false)
{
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
        "@SQ\tSN:chr1\tLN:1000000\n";
    sam_hdr_t *hdr = sam_hdr_parse(std::strlen(headerText), headerText);
    ASSERT_NE(nullptr, hdr);

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.level = 5;
    opt.src_file_type = PBGZ_SRC_BAM;
    opt.eager_qual_prior = eagerQualPrior ? 1 : 0;

    pbgz_hts_writer *w = pbgz_hts_writer_open(&io, &opt);
    ASSERT_NE(nullptr, w);
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_header(w, hdr));

    bam1_t *b = bam_init1();
    ASSERT_NE(nullptr, b);
    const std::string seq(100, 'A');
    for (int r = 0; r < numReads; ++r) {
        /* Illumina-like decay: strong cycle dependence, which is what coder_fcv2
           exploits (and therefore what makes the QUAL prior eligible). */
        std::string qual;
        qual.reserve(100);
        for (int i = 0; i < 100; ++i) {
            const int phred = variedQuality
                                  ? std::max(2, std::min(40, 40 - i / 4 + (((r + i) % 5 == 0) ? 1 : 0)))
                                  : 40;
            qual.push_back((char)('!' + phred));
        }
        const std::string line = "r" + std::to_string(r) + "\t0\tchr1\t" +
                                 std::to_string(1 + r * 2) + "\t60\t100M\t*\t0\t0\t" +
                                 seq + "\t" + qual;
        kstring_t ks{0, 0, nullptr};
        ASSERT_GE(kputsn(line.c_str(), line.size(), &ks), 0);
        ASSERT_GE(sam_parse1(&ks, hdr, b), 0);
        free(ks.s);
        ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_write(w, hdr, b));
    }
    ASSERT_EQ(PBGZ_OK, pbgz_hts_writer_close(w));
    bam_destroy1(b);
    sam_hdr_destroy(hdr);
    fclose(fp);
}

/* Decode every record and sum the raw QUAL bytes, so a stream that references a
   mid-file prior (or deliberately does not) is proven readable. */
void readAllBam(const std::string &path, int &records, uint64_t &qualSum)
{
    records = 0;
    qualSum = 0;
    FILE *fp = fopen(path.c_str(), "rb");
    ASSERT_NE(nullptr, fp);
    FileCtx ctx{fp};
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    io.read = fileRead;
    io.seek = fileSeek;
    io.tell = fileTell;

    pbgz_options opt;
    ASSERT_EQ(PBGZ_OK, pbgz_options_init(&opt));
    opt.src_file_type = PBGZ_SRC_BAM;
    pbgz_hts_reader *r = pbgz_hts_reader_open(&io, &opt);
    ASSERT_NE(nullptr, r);
    sam_hdr_t *hdr = pbgz_hts_reader_header(r);
    ASSERT_NE(nullptr, hdr);
    bam1_t *b = bam_init1();
    ASSERT_NE(nullptr, b);
    for (;;) {
        const int rc = pbgz_hts_reader_read(r, hdr, b);
        ASSERT_GE(rc, 0);
        if (rc == 0) {
            break;
        }
        ++records;
        const uint8_t *q = bam_get_qual(b);
        for (int32_t i = 0; i < b->core.l_qseq; ++i) {
            qualSum += q[i];
        }
    }
    bam_destroy1(b);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_reader_close(r));
    sam_hdr_destroy(hdr);
    fclose(fp);
}

TEST(PbgzBlockStatTest, DeferredQualPriorPublishedWhenVolumePaysOff)
{
    /* One 10k-read block contributes ~1 MB of QUAL, so this triggers on the second
       block: the first block is coded prior-less, the rest reference the prior. */
    ASSERT_EQ(0, setenv("PBGZ_QUAL_PRIOR_MIN_BYTES", "1500000", 1));
    const std::string path = tempPath();
    writeArchiveBam(path, 40000, true);

    StdoutCapture capture;
    EXPECT_EQ(0, pbgz_block_stat_file(path, true, true));
    const std::string out = capture.stop();
    unsetenv("PBGZ_QUAL_PRIOR_MIN_BYTES");

    EXPECT_NE(std::string::npos, out.find("qual_prior")) << out;

    int records = 0;
    uint64_t qualSum = 0;
    readAllBam(path, records, qualSum);
    EXPECT_EQ(40000, records);
    EXPECT_EQ(112768000u, qualSum);   /* 5*2800 + 96 per five reads, 8000 groups */
    unlink(path.c_str());
}

TEST(PbgzBlockStatTest, DeferredQualPriorDroppedWhenInputEndsEarly)
{
    unsetenv("PBGZ_QUAL_PRIOR_MIN_BYTES");
    const std::string path = tempPath();
    writeArchiveBam(path, 30000, true);

    StdoutCapture capture;
    EXPECT_EQ(0, pbgz_block_stat_file(path, true, true));
    const std::string out = capture.stop();

    EXPECT_EQ(std::string::npos, out.find("qual_prior")) << out;

    int records = 0;
    uint64_t qualSum = 0;
    readAllBam(path, records, qualSum);
    EXPECT_EQ(30000, records);
    EXPECT_EQ(84576000u, qualSum);
    unlink(path.c_str());
}

TEST(PbgzBlockStatTest, EagerQualPriorPublishedBeforeCompression)
{
    /* The htslib adapter requests eager prior training: even a short input below the
       deferred break-even threshold is pretrained and published before compression. */
    unsetenv("PBGZ_QUAL_PRIOR_MIN_BYTES");
    const std::string path = tempPath();
    writeArchiveBam(path, 30000, true, true);

    StdoutCapture capture;
    EXPECT_EQ(0, pbgz_block_stat_file(path, true, true));
    const std::string out = capture.stop();

    EXPECT_NE(std::string::npos, out.find("qual_prior")) << out;

    int records = 0;
    uint64_t qualSum = 0;
    readAllBam(path, records, qualSum);
    EXPECT_EQ(30000, records);
    EXPECT_EQ(84576000u, qualSum);
    unlink(path.c_str());
}

TEST(PbgzBlockStatTest, ArchiveFilePrintsDataSeriesTable)
{
    const std::string path = tempPath();
    writeArchive(path);

    StdoutCapture capture;
    EXPECT_EQ(0, pbgz_block_stat_file(path, false));
    const std::string out = capture.stop();

    EXPECT_NE(std::string::npos, out.find("#   Content_ID"));
    EXPECT_NE(std::string::npos, out.find("CORE"));
    EXPECT_NE(std::string::npos, out.find("QNAME"));
    EXPECT_NE(std::string::npos, out.find("coder_bwt_cm"));
    EXPECT_NE(std::string::npos, out.find("Number of records"));
    EXPECT_NE(std::string::npos, out.find("Number of blocks"));
    unlink(path.c_str());
}

TEST(PbgzBlockStatTest, PerBlockTableIsAvailable)
{
    const std::string path = tempPath();
    writeArchive(path);

    StdoutCapture capture;
    EXPECT_EQ(0, pbgz_block_stat_file(path, true, true));
    const std::string out = capture.stop();

    EXPECT_NE(std::string::npos, out.find("src_type  : SAM"));
    EXPECT_NE(std::string::npos, out.find("header"));
    EXPECT_NE(std::string::npos, out.find("coder_bwt_cm"));
    EXPECT_NE(std::string::npos, out.find("sam.QNAME"));
    unlink(path.c_str());
}

TEST(PbgzBlockStatTest, FastFileAggregatesBamColumns)
{
    const std::string path = tempPath();
    writeFast(path);

    StdoutCapture capture;
    EXPECT_EQ(0, pbgz_block_stat_file(path, true));
    const std::string out = capture.stop();

    EXPECT_NE(std::string::npos, out.find("QNAME"));
    EXPECT_NE(std::string::npos, out.find("SEQ"));
    EXPECT_NE(std::string::npos, out.find("coder_rans"));
    EXPECT_NE(std::string::npos, out.find("#   Content_ID"));
    unlink(path.c_str());
}

TEST(PbgzBlockStatTest, FastPerBlockModeShowsBamStreams)
{
    const std::string path = tempPath();
    writeFast(path);

    StdoutCapture capture;
    EXPECT_EQ(0, pbgz_block_stat_file(path, true, true));
    const std::string out = capture.stop();

    EXPECT_NE(std::string::npos, out.find("src_type  : BAM"));
    EXPECT_NE(std::string::npos, out.find("bam.QNAME"));
    EXPECT_NE(std::string::npos, out.find("coder_rans"));
    unlink(path.c_str());
}

TEST(PbgzBlockStatTest, CAbiStatsWritesToStream)
{
    const std::string path = tempPath();
    writeArchive(path);

    FILE *out = tmpfile();
    ASSERT_NE(nullptr, out);
    EXPECT_EQ(PBGZ_OK, pbgz_hts_stats(path.c_str(), out, 0, 0));
    ASSERT_EQ(0, fseeko(out, 0, SEEK_SET));
    std::string text;
    char buf[512];
    size_t n;
    while ((n = fread(buf, 1, sizeof(buf), out)) > 0) {
        text.append(buf, n);
    }
    fclose(out);
    unlink(path.c_str());

    EXPECT_NE(std::string::npos, text.find("#   Content_ID"));
    EXPECT_NE(std::string::npos, text.find("Number of records"));
}

TEST(PbgzBlockStatTest, InvalidFilesReturnError)
{
    EXPECT_EQ(1, pbgz_block_stat_file("/no/such/file.pbgz", false));

    const std::string path = tempPath();
    {
        std::ofstream out(path);
        out << "not a pbgz file";
    }
    StdoutCapture capture;
    EXPECT_EQ(1, pbgz_block_stat_file(path, false));
    unlink(path.c_str());
}
