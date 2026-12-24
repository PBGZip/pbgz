/*
 * queue_io.h - Bounded in-memory byte streams used to embed the pbgz engines.
 *
 * A QueueIOReader feeds records into CompressEngine; a QueueIOWriter drains
 * DecompressEngine output into the host. The bounded queue supplies backpressure
 * and the boundary marker lets a host flush a partial block without closing the
 * stream.
 */
#pragma once

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <cerrno>
#include <mutex>
#include <string>
#include <vector>

#include "io_interface.h"

class ByteQueue {
public:
    explicit ByteQueue(size_t capacity = 64u << 20) : capacity_(capacity) {}

    /* Producer side: blocks while the queue is full. Returns false once the
       consumer has closed the stream. */
    bool push(const void *data, size_t len);

    /* Producer side: append a flush boundary marker. */
    void requestBoundary();

    /* Consumer side: blocks until data/boundary/EOF. Returns bytes copied, or 0
       at a boundary or EOF. Check isBoundary()/isEof() to distinguish. */
    size_t pop(void *data, size_t len);

    bool isBoundary() const;
    void clearBoundary();

    void closeInput();   /* producer is done */
    void closeOutput();  /* consumer is done; pushes fail */

    bool isEof() const;        /* input closed and all data consumed */
    bool inputClosed() const;
    bool outputClosed() const;

private:
    struct Chunk {
        std::vector<uint8_t> data;
        size_t offset = 0;
        bool boundary = false;
    };

    mutable std::mutex mutex_;
    std::condition_variable notEmpty_;
    std::condition_variable notFull_;
    std::deque<Chunk> chunks_;
    size_t buffered_ = 0;
    size_t capacity_;
    bool boundary_ = false;
    bool inputClosed_ = false;
    bool outputClosed_ = false;
};

/* Feeds a ByteQueue as the engine's input. */
class QueueIOReader : public IOReader {
public:
    explicit QueueIOReader(ByteQueue &queue) : queue_(queue) {}

    int32_t openIO() override { return 0; }
    void closeIO() override {}

    size_t readIO(void *pBuffer, size_t readSize) override
    {
        return queue_.pop(pBuffer, readSize);
    }

    size_t readLine(std::string &line) override;

    bool isEOF() override { return queue_.isEof(); }
    bool isBoundary() const override { return queue_.isBoundary(); }
    void clearBoundary() override { queue_.clearBoundary(); }

    void requestBoundary() { queue_.requestBoundary(); }
    void closeInput() { queue_.closeInput(); }

private:
    ByteQueue &queue_;
};

/* Captures DecompressEngine output into a ByteQueue. */
class QueueIOWriter : public IOWriter {
public:
    explicit QueueIOWriter(ByteQueue &queue) : queue_(queue) {}

    int32_t openIO() override { return 0; }
    void closeIO() override { queue_.closeInput(); }

    size_t writeIO(const void *pBuffer, size_t writeLen) override
    {
        if (!queue_.push(pBuffer, writeLen)) {
            latchWriteError(EPIPE);
            return 0;
        }
        return writeLen;
    }

    void closeOutput() { queue_.closeOutput(); }

private:
    ByteQueue &queue_;
};
