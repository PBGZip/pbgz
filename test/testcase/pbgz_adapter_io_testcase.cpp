/*
 * pbgz_adapter_io_testcase.cpp - unit tests for the adapter I/O layer.
 *
 * Covers callback-backed streams, the in-memory byte queue, and the staged
 * stdout writer used by the pbgz CLI when the destination is not seekable.
 */
#include <gtest/gtest.h>

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include <fcntl.h>
#include <unistd.h>

#include "io/callback_io.h"
#include "io/queue_io.h"
#include "io_wrapper.h"

namespace {

struct CallbackCtx {
    std::vector<uint8_t> data;
    size_t pos = 0;
    bool failRead = false;
    bool failWrite = false;
    bool shortWrite = false;
    bool failSeek = false;
    int closes = 0;
    int flushes = 0;
};

ssize_t cbRead(void *ctx, void *buf, size_t len)
{
    auto *c = static_cast<CallbackCtx *>(ctx);
    if (c->failRead) {
        errno = EIO;
        return -1;
    }
    const size_t n = std::min(len, c->data.size() - std::min(c->pos, c->data.size()));
    if (n > 0) {
        std::memcpy(buf, c->data.data() + c->pos, n);
        c->pos += n;
    }
    return (ssize_t)n;
}

ssize_t cbWrite(void *ctx, const void *buf, size_t len)
{
    auto *c = static_cast<CallbackCtx *>(ctx);
    if (c->failWrite) {
        errno = EIO;
        return -1;
    }
    const size_t n = c->shortWrite ? std::min<size_t>(len, 2) : len;
    if (c->pos + n > c->data.size()) {
        c->data.resize(c->pos + n);
    }
    std::memcpy(c->data.data() + c->pos, buf, n);
    c->pos += n;
    return (ssize_t)n;
}

int64_t cbSeek(void *ctx, int64_t off, int whence)
{
    auto *c = static_cast<CallbackCtx *>(ctx);
    if (c->failSeek) {
        errno = EIO;
        return -1;
    }
    int64_t base = 0;
    if (whence == SEEK_CUR) {
        base = (int64_t)c->pos;
    } else if (whence == SEEK_END) {
        base = (int64_t)c->data.size();
    }
    const int64_t next = base + off;
    if (next < 0) {
        return -1;
    }
    c->pos = (size_t)next;
    return next;
}

int64_t cbTell(void *ctx)
{
    return (int64_t)static_cast<CallbackCtx *>(ctx)->pos;
}

int cbFlush(void *ctx)
{
    ++static_cast<CallbackCtx *>(ctx)->flushes;
    return 0;
}

int cbClose(void *ctx)
{
    ++static_cast<CallbackCtx *>(ctx)->closes;
    return 0;
}

pbgz_io makeIo(CallbackCtx &ctx, bool seekable, bool withCallbacks = true)
{
    pbgz_io io;
    std::memset(&io, 0, sizeof(io));
    io.ctx = &ctx;
    if (withCallbacks) {
        io.read = cbRead;
        io.write = cbWrite;
        io.flush = cbFlush;
        io.close = cbClose;
    }
    if (seekable) {
        io.seek = cbSeek;
        io.tell = cbTell;
    }
    return io;
}

TEST(CallbackIOReaderTest, SeekableReadLineAndClose)
{
    CallbackCtx ctx;
    ctx.data = {'a', 'b', 'c', '\n', 'd', 'e'};
    pbgz_io io = makeIo(ctx, true);
    std::unique_ptr<IOReader> reader(makeCallbackReader(io));
    ASSERT_NE(nullptr, reader);
    EXPECT_NE(nullptr, dynamic_cast<SeekableReader *>(reader.get()));

    char buf[4] = {0};
    EXPECT_EQ(3u, reader->readIO(buf, 3));
    EXPECT_EQ(0, std::memcmp(buf, "abc", 3));

    std::string line;
    EXPECT_EQ(0u, reader->readLine(line));  // current char is '\n'
    EXPECT_EQ(2u, reader->readLine(line));
    EXPECT_EQ("de", line);

    auto *seek = dynamic_cast<SeekableReader *>(reader.get());
    ASSERT_NE(nullptr, seek);
    EXPECT_EQ(6u, seek->getFileSize());
    EXPECT_EQ(6u, seek->getCurrentPos());
    EXPECT_EQ(0, seek->seekIO(0, IOWhence::IO_WHENCE_SET));
    EXPECT_EQ(0u, seek->getCurrentPos());
    EXPECT_EQ(0, seek->seekIO(2, IOWhence::IO_WHENCE_CUR));
    EXPECT_EQ(2u, seek->getCurrentPos());

    reader->closeIO();
    EXPECT_EQ(1, ctx.closes);
    reader->closeIO();
    EXPECT_EQ(1, ctx.closes);
}

TEST(CallbackIOReaderTest, ErrorsAndNonSeekableFactory)
{
    CallbackCtx ctx;
    pbgz_io io = makeIo(ctx, false);
    std::unique_ptr<IOReader> reader(makeCallbackReader(io));
    ASSERT_NE(nullptr, reader);
    EXPECT_EQ(nullptr, dynamic_cast<SeekableReader *>(reader.get()));
    EXPECT_EQ(0u, reader->readIO(nullptr, 0));

    ctx.failRead = true;
    char c = 0;
    EXPECT_EQ((size_t)-1, reader->readIO(&c, 1));

    pbgz_io empty;
    std::memset(&empty, 0, sizeof(empty));
    std::unique_ptr<IOReader> noRead(makeCallbackReader(empty));
    EXPECT_EQ(0u, noRead->readIO(&c, 1));

    std::string line;
    EXPECT_EQ(0u, noRead->readLine(line));
}

TEST(CallbackIOWriterTest, ShortWritesSeekPatchFlushAndClose)
{
    CallbackCtx ctx;
    ctx.shortWrite = true;
    pbgz_io io = makeIo(ctx, true);
    std::unique_ptr<IOWriter> writer(makeCallbackWriter(io));
    ASSERT_NE(nullptr, writer);
    auto *seek = dynamic_cast<SeekableWriter *>(writer.get());
    ASSERT_NE(nullptr, seek);

    EXPECT_EQ(8u, writer->writeIO("abcdefgh", 8));
    EXPECT_EQ(0, writer->getWriteError());
    EXPECT_EQ(8u, seek->getFileSize());
    EXPECT_EQ(8u, seek->getCurrentPos());

    EXPECT_EQ(0, seek->writeIOAt(1, "XY", 2));
    EXPECT_EQ((size_t)8, seek->getCurrentPos());
    EXPECT_EQ(0, seek->seekToEnd());
    EXPECT_EQ(8u, seek->getCurrentPos());
    seek->flushIO();
    EXPECT_EQ(1, ctx.flushes);

    writer->closeIO();
    EXPECT_EQ(2, ctx.flushes);
    EXPECT_EQ(1, ctx.closes);
    writer->closeIO();
    EXPECT_EQ(1, ctx.closes);

    const std::string got(ctx.data.begin(), ctx.data.end());
    EXPECT_EQ("aXYdefgh", got);
}

TEST(CallbackIOWriterTest, ErrorsAreLatched)
{
    CallbackCtx ctx;
    pbgz_io io = makeIo(ctx, false);
    std::unique_ptr<IOWriter> writer(makeCallbackWriter(io));
    ASSERT_NE(nullptr, writer);

    ctx.failWrite = true;
    EXPECT_EQ(0u, writer->writeIO("x", 1));
    EXPECT_NE(0, writer->getWriteError());

    pbgz_io noWrite;
    std::memset(&noWrite, 0, sizeof(noWrite));
    std::unique_ptr<IOWriter> nullWriter(makeCallbackWriter(noWrite));
    EXPECT_EQ(0u, nullWriter->writeIO("x", 1));
    EXPECT_EQ(EINVAL, nullWriter->getWriteError());

    CallbackCtx seekCtx;
    pbgz_io seekIo = makeIo(seekCtx, true);
    std::unique_ptr<IOWriter> seekWriter(makeCallbackWriter(seekIo));
    auto *seek = dynamic_cast<SeekableWriter *>(seekWriter.get());
    ASSERT_NE(nullptr, seek);
    seekCtx.failSeek = true;
    EXPECT_EQ(-1, seek->seekIO(0));
    EXPECT_EQ(-1, seek->writeIOAt(0, "x", 1));
}

TEST(ByteQueueTest, DataBoundaryAndEof)
{
    ByteQueue q(8);
    const char *msg = "abcdef";
    EXPECT_TRUE(q.push(msg, 6));
    char buf[8] = {0};
    EXPECT_EQ(4u, q.pop(buf, 4));
    EXPECT_EQ(0, std::memcmp(buf, "abcd", 4));
    EXPECT_EQ(2u, q.pop(buf, 4));
    EXPECT_EQ(0, std::memcmp(buf, "ef", 2));

    q.requestBoundary();
    EXPECT_EQ(0u, q.pop(buf, 4));
    EXPECT_TRUE(q.isBoundary());
    q.clearBoundary();
    EXPECT_FALSE(q.isBoundary());

    q.closeInput();
    EXPECT_TRUE(q.inputClosed());
    EXPECT_TRUE(q.isEof());
    EXPECT_EQ(0u, q.pop(buf, 4));
    EXPECT_FALSE(q.push(msg, 1));

    q.closeOutput();
    EXPECT_TRUE(q.outputClosed());
    EXPECT_FALSE(q.push(msg, 1));
}

TEST(QueueIOAdapterTest, ReaderWriterRoundTrip)
{
    ByteQueue q;
    QueueIOWriter writer(q);
    EXPECT_EQ(6u, writer.writeIO("ab\ncd\n", 6));
    writer.closeIO();  // closes queue input

    QueueIOReader reader(q);
    std::string line;
    EXPECT_EQ(2u, reader.readLine(line));
    EXPECT_EQ("ab", line);
    EXPECT_EQ(2u, reader.readLine(line));
    EXPECT_EQ("cd", line);
    EXPECT_EQ(0u, reader.readLine(line));
    EXPECT_TRUE(reader.isEOF());
}

TEST(QueueIOAdapterTest, WriterFailsAfterOutputClosed)
{
    ByteQueue q;
    QueueIOWriter writer(q);
    q.closeOutput();
    EXPECT_EQ(0u, writer.writeIO("x", 1));
    EXPECT_EQ(EPIPE, writer.getWriteError());
}

#if !defined(_WIN32)
class StdoutCapture {
public:
    StdoutCapture()
    {
        char tmpl[] = "/tmp/pbgz-stdout-capture-XXXXXX";
        fd_ = mkstemp(tmpl);
        path_ = tmpl;
        saved_ = dup(STDOUT_FILENO);
        if (fd_ >= 0 && saved_ >= 0) {
            dup2(fd_, STDOUT_FILENO);
            close(fd_);
            fd_ = -1;
        }
    }

    ~StdoutCapture()
    {
        if (saved_ >= 0) {
            fflush(stdout);
            dup2(saved_, STDOUT_FILENO);
            close(saved_);
        }
        if (!path_.empty()) {
            unlink(path_.c_str());
        }
    }

    std::string contents()
    {
        fflush(stdout);
        if (saved_ >= 0) {
            dup2(saved_, STDOUT_FILENO);
            close(saved_);
            saved_ = -1;
        }
        FILE *fp = fopen(path_.c_str(), "rb");
        if (fp == nullptr) {
            return {};
        }
        std::string out;
        char buf[256];
        size_t n;
        while ((n = fread(buf, 1, sizeof(buf), fp)) > 0) {
            out.append(buf, n);
        }
        fclose(fp);
        return out;
    }

private:
    int fd_ = -1;
    int saved_ = -1;
    std::string path_;
};

TEST(StagedPipeWriterTest, WritesSeekPatchesAndCopiesToStdout)
{
    StdoutCapture capture;
    StagedPipeWriter writer;
    EXPECT_EQ(0, writer.openIO());
    EXPECT_EQ(8u, writer.writeIO("abcdefgh", 8));
    EXPECT_EQ(8u, writer.getFileSize());
    EXPECT_EQ(0, writer.seekIO(0, IOWhence::IO_WHENCE_SET));
    EXPECT_EQ(8, writer.writeIOAt(1, "XY", 2));
    EXPECT_EQ(3u, writer.getCurrentPos());
    EXPECT_EQ(0, writer.seekToEnd());
    writer.flushIO();
    writer.closeIO();
    EXPECT_EQ(0, writer.getWriteError());
    writer.closeIO();  // idempotent

    EXPECT_EQ("aXYdefgh", capture.contents());
}

TEST(StagedPipeWriterTest, UnopenedOperationsReportErrors)
{
    StagedPipeWriter writer;
    EXPECT_EQ(0u, writer.getFileSize());
    EXPECT_EQ(0u, writer.getCurrentPos());
    EXPECT_EQ(0u, writer.writeIO("x", 1));
    EXPECT_NE(0, writer.getWriteError());

    StagedPipeWriter seekWriter;
    EXPECT_EQ(-1, seekWriter.seekIO(0));
    EXPECT_EQ(-1, seekWriter.writeIOAt(0, "x", 1));

    StagedPipeWriter closeWriter;
    closeWriter.closeIO();
    closeWriter.closeIO();
}

TEST(StagedPipeWriterTest, OpenFailurePropagates)
{
    const char *old = getenv("TMPDIR");
    const std::string oldValue = old != nullptr ? old : "";
    setenv("TMPDIR", "/definitely/not/a/real/pbgz/dir", 1);

    StagedPipeWriter writer;
    EXPECT_EQ(-1, writer.openIO());
    EXPECT_NE(0, writer.getWriteError());

    if (old != nullptr) {
        setenv("TMPDIR", oldValue.c_str(), 1);
    } else {
        unsetenv("TMPDIR");
    }
}
#endif

}  // namespace
