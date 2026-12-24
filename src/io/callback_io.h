/*
 * callback_io.h - adapt a host pbgz_io callback table to the engine IO interfaces.
 */
#pragma once

#include "io_interface.h"
#include "pbgz/pbgz.h"

class CallbackIOReader : public IOReader {
public:
    explicit CallbackIOReader(const pbgz_io &io) : io_(io) {}

    int32_t openIO() override { return 0; }
    void closeIO() override;

    size_t readIO(void *pBuffer, size_t readSize) override;
    size_t readLine(std::string &line) override;

private:
    pbgz_io io_;
    bool closed_ = false;
};

class CallbackSeekableIOReader : public CallbackIOReader, public SeekableReader {
public:
    explicit CallbackSeekableIOReader(const pbgz_io &io) : CallbackIOReader(io), io_(io) {}

    int32_t seekIO(uint64_t seekOffset, IOWhence whence = IOWhence::IO_WHENCE_SET) override;
    size_t getFileSize() override;
    size_t getCurrentPos() override;

private:
    pbgz_io io_;
};

class CallbackIOWriter : public IOWriter {
public:
    explicit CallbackIOWriter(const pbgz_io &io) : io_(io) {}

    int32_t openIO() override { return 0; }
    void closeIO() override;

    size_t writeIO(const void *pBuffer, size_t writeLen) override;

private:
    pbgz_io io_;
    bool closed_ = false;
};

class CallbackSeekableIOWriter : public CallbackIOWriter, public SeekableWriter {
public:
    explicit CallbackSeekableIOWriter(const pbgz_io &io) : CallbackIOWriter(io), io_(io) {}

    int32_t seekIO(uint64_t seekOffset, IOWhence whence = IOWhence::IO_WHENCE_SET) override;
    int32_t seekToEnd() override;
    int32_t writeIOAt(size_t seekOffset, const void *pBuffer, size_t writeLen) override;
    void flushIO() override;
    size_t getCurrentPos() override;
    size_t getFileSize() override;

private:
    pbgz_io io_;
};

/* Return a reader/writer matching the host capabilities. The caller owns it. */
IOReader *makeCallbackReader(const pbgz_io &io);
IOWriter *makeCallbackWriter(const pbgz_io &io);
