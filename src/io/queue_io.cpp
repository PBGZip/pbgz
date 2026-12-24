/*
 * queue_io.cpp - bounded byte queue and IO adapters.
 */
#include "io/queue_io.h"

#include <algorithm>
#include <cstring>

bool ByteQueue::push(const void *data, size_t len)
{
    if (len == 0) {
        return true;
    }
    const uint8_t *src = static_cast<const uint8_t *>(data);
    size_t remaining = len;

    std::unique_lock<std::mutex> lock(mutex_);
    while (remaining > 0) {
        notFull_.wait(lock, [this] {
            return outputClosed_ || inputClosed_ || buffered_ < capacity_;
        });
        if (outputClosed_ || inputClosed_) {
            return false;
        }

        const size_t room = capacity_ - buffered_;
        const size_t take = std::min(remaining, room);
        Chunk chunk;
        chunk.data.assign(src, src + take);
        chunks_.push_back(std::move(chunk));
        buffered_ += take;
        src += take;
        remaining -= take;
        notEmpty_.notify_one();
    }
    return true;
}

void ByteQueue::requestBoundary()
{
    std::lock_guard<std::mutex> lock(mutex_);
    if (inputClosed_) {
        return;
    }
    Chunk boundary;
    boundary.boundary = true;
    chunks_.push_back(std::move(boundary));
    notEmpty_.notify_one();
}

size_t ByteQueue::pop(void *data, size_t len)
{
    if (len == 0) {
        return 0;
    }
    uint8_t *dst = static_cast<uint8_t *>(data);
    size_t copied = 0;

    std::unique_lock<std::mutex> lock(mutex_);
    notEmpty_.wait(lock, [this] {
        return boundary_ || outputClosed_ || !chunks_.empty() || inputClosed_;
    });

    if (boundary_ || outputClosed_) {
        return 0;
    }
    if (chunks_.empty()) {
        return 0;   /* inputClosed_ */
    }

    Chunk &front = chunks_.front();
    if (front.boundary) {
        chunks_.pop_front();
        boundary_ = true;
        notFull_.notify_one();
        return 0;
    }

    const size_t available = front.data.size() - front.offset;
    const size_t take = std::min(len, available);
    std::memcpy(dst, front.data.data() + front.offset, take);
    copied = take;
    front.offset += take;
    if (front.offset == front.data.size()) {
        chunks_.pop_front();
    }
    buffered_ -= take;
    notFull_.notify_one();
    return copied;
}

bool ByteQueue::isBoundary() const
{
    std::lock_guard<std::mutex> lock(mutex_);
    return boundary_;
}

void ByteQueue::clearBoundary()
{
    std::lock_guard<std::mutex> lock(mutex_);
    boundary_ = false;
}

void ByteQueue::closeInput()
{
    std::lock_guard<std::mutex> lock(mutex_);
    inputClosed_ = true;
    notEmpty_.notify_all();
    notFull_.notify_all();
}

void ByteQueue::closeOutput()
{
    std::lock_guard<std::mutex> lock(mutex_);
    outputClosed_ = true;
    chunks_.clear();
    buffered_ = 0;
    boundary_ = false;
    notEmpty_.notify_all();
    notFull_.notify_all();
}

bool ByteQueue::isEof() const
{
    std::lock_guard<std::mutex> lock(mutex_);
    return inputClosed_ && chunks_.empty() && !boundary_;
}

bool ByteQueue::inputClosed() const
{
    std::lock_guard<std::mutex> lock(mutex_);
    return inputClosed_;
}

bool ByteQueue::outputClosed() const
{
    std::lock_guard<std::mutex> lock(mutex_);
    return outputClosed_;
}

size_t QueueIOReader::readLine(std::string &line)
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
