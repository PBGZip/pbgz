/*
 * callback_io.cpp - host callback stream adapters.
 */
#include "io/callback_io.h"

#include <cerrno>
#include <cstdio>
#include <cstring>

void CallbackIOReader::closeIO()
{
    if (!closed_) {
        closed_ = true;
        if (io_.close != nullptr) {
            io_.close(io_.ctx);
        }
    }
}

size_t CallbackIOReader::readIO(void *pBuffer, size_t readSize)
{
    if (io_.read == nullptr || readSize == 0) {
        return 0;
    }
    const ssize_t n = io_.read(io_.ctx, pBuffer, readSize);
    if (n < 0) {
        return (size_t)-1;
    }
    if (n == 0) {
        eofFlag = true;
    }
    return (size_t)n;
}

size_t CallbackIOReader::readLine(std::string &line)
{
    line.clear();
    char c = 0;
    while (readIO(&c, 1) == 1) {
        if (c == '\n') {
            return line.size();
        }
        line.push_back(c);
    }
    return line.size();
}

static int toWhence(IOWhence whence)
{
    switch (whence) {
    case IOWhence::IO_WHENCE_CUR: return SEEK_CUR;
    case IOWhence::IO_WHENCE_END: return SEEK_END;
    case IOWhence::IO_WHENCE_SET:
    default:                      return SEEK_SET;
    }
}

int32_t CallbackSeekableIOReader::seekIO(uint64_t seekOffset, IOWhence whence)
{
    if (io_.seek == nullptr) {
        return -1;
    }
    if (io_.seek(io_.ctx, (int64_t)seekOffset, toWhence(whence)) < 0) {
        return -1;
    }
    eofFlag = false;
    return 0;
}

size_t CallbackSeekableIOReader::getCurrentPos()
{
    if (io_.tell == nullptr) {
        return 0;
    }
    const int64_t pos = io_.tell(io_.ctx);
    return pos < 0 ? 0 : (size_t)pos;
}

size_t CallbackSeekableIOReader::getFileSize()
{
    if (io_.seek == nullptr || io_.tell == nullptr) {
        return 0;
    }
    const int64_t saved = io_.tell(io_.ctx);
    if (saved < 0 || io_.seek(io_.ctx, 0, SEEK_END) < 0) {
        return 0;
    }
    const int64_t end = io_.tell(io_.ctx);
    (void)io_.seek(io_.ctx, saved, SEEK_SET);
    return end < 0 ? 0 : (size_t)end;
}

void CallbackIOWriter::closeIO()
{
    if (!closed_) {
        closed_ = true;
        if (io_.flush != nullptr) {
            io_.flush(io_.ctx);
        }
        if (io_.close != nullptr) {
            io_.close(io_.ctx);
        }
    }
}

size_t CallbackIOWriter::writeIO(const void *pBuffer, size_t writeLen)
{
    if (io_.write == nullptr) {
        latchWriteError(EINVAL);
        return 0;
    }
    const uint8_t *src = static_cast<const uint8_t *>(pBuffer);
    size_t done = 0;
    while (done < writeLen) {
        const ssize_t n = io_.write(io_.ctx, src + done, writeLen - done);
        if (n <= 0) {
            latchWriteError(n < 0 ? errno : EIO);
            break;
        }
        done += (size_t)n;
    }
    return done;
}

int32_t CallbackSeekableIOWriter::seekIO(uint64_t seekOffset, IOWhence whence)
{
    if (io_.seek == nullptr) {
        return -1;
    }
    return io_.seek(io_.ctx, (int64_t)seekOffset, toWhence(whence)) < 0 ? -1 : 0;
}

int32_t CallbackSeekableIOWriter::seekToEnd()
{
    return seekIO(0, IOWhence::IO_WHENCE_END);
}

int32_t CallbackSeekableIOWriter::writeIOAt(size_t seekOffset, const void *pBuffer, size_t writeLen)
{
    /* Patch an earlier header field without moving the logical append position:
       writeFilePostProc() patches the dynamic-meta offset and then appends the
       dynamic meta at the end of the stream. */
    const int64_t saved = (io_.tell != nullptr) ? io_.tell(io_.ctx) : -1;
    if (seekIO(seekOffset, IOWhence::IO_WHENCE_SET) != 0) {
        return -1;
    }
    const bool ok = writeIO(pBuffer, writeLen) == writeLen;
    if (saved >= 0) {
        (void)io_.seek(io_.ctx, saved, SEEK_SET);
    }
    return ok ? 0 : -1;
}

void CallbackSeekableIOWriter::flushIO()
{
    if (io_.flush != nullptr) {
        io_.flush(io_.ctx);
    }
}

size_t CallbackSeekableIOWriter::getCurrentPos()
{
    if (io_.tell == nullptr) {
        return 0;
    }
    const int64_t pos = io_.tell(io_.ctx);
    return pos < 0 ? 0 : (size_t)pos;
}

size_t CallbackSeekableIOWriter::getFileSize()
{
    if (io_.seek == nullptr || io_.tell == nullptr) {
        return 0;
    }
    const int64_t saved = io_.tell(io_.ctx);
    if (saved < 0 || io_.seek(io_.ctx, 0, SEEK_END) < 0) {
        return 0;
    }
    const int64_t end = io_.tell(io_.ctx);
    (void)io_.seek(io_.ctx, saved, SEEK_SET);
    return end < 0 ? 0 : (size_t)end;
}

IOReader *makeCallbackReader(const pbgz_io &io)
{
    if (io.seek != nullptr && io.tell != nullptr) {
        return new CallbackSeekableIOReader(io);
    }
    return new CallbackIOReader(io);
}

IOWriter *makeCallbackWriter(const pbgz_io &io)
{
    if (io.seek != nullptr && io.tell != nullptr) {
        return new CallbackSeekableIOWriter(io);
    }
    return new CallbackIOWriter(io);
}
