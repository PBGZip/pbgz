/*
 * blocking_queue.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */


#pragma once

#include <queue>
#include <mutex>
#include <stdint.h>
#include <condition_variable>

template<typename T>
class BlockingQueue {
public:
    BlockingQueue(const BlockingQueue&) = delete;
    BlockingQueue& operator=(const BlockingQueue&) = delete;

    BlockingQueue() : maxQueueSize(0) {}

    BlockingQueue(uint32_t maxSize) : maxQueueSize(maxSize) { }

    virtual ~BlockingQueue() { }

    /*
     * Push element to queue, block if queue is full
     **/
    virtual void push(const T &item) {
        std::unique_lock<std::mutex> lock(mutex);
        notFullCondVar.wait(lock, [this]{return (0 == maxQueueSize) ? true : (dataQueue.size() < maxQueueSize);});
        dataQueue.push(std::move(item));
        notEmptyCondVar.notify_one();
    }

    /*
     * Push element to queue without blocking
     **/
    virtual void pushForce(const T &item) {
        std::unique_lock<std::mutex> lock(mutex);
        dataQueue.push(std::move(item));
        notEmptyCondVar.notify_one();
    }

    /*
     * Pop element from queue, block if queue is empty
     **/
    virtual T get() {
        std::unique_lock<std::mutex> lock(mutex);
        notEmptyCondVar.wait(lock, [this]{return !this->dataQueue.empty();});
        T value = std::move(dataQueue.front());
        dataQueue.pop();
        notFullCondVar.notify_one();
        return value;
    }

    /**
     * Return whether queue is empty
     */
    bool empty() {
        std::lock_guard<std::mutex> lock(mutex);
        return dataQueue.empty();
    }

    void clear() {
        std::lock_guard<std::mutex> lock(mutex);
        while(!dataQueue.empty()) {
            dataQueue.pop();
        }
    }

    /*
     * Return number of elements in queue
     * */
    size_t size() {
        std::lock_guard<std::mutex> lock(mutex);
        return dataQueue.size();
    }

    void setCapility(uint32_t capility) {
        maxQueueSize = capility;
    }

    uint32_t getCapility() {
        return maxQueueSize;
    }

private:
    uint32_t maxQueueSize;
    mutable std::mutex mutex;
    mutable std::condition_variable notFullCondVar;
    mutable std::condition_variable notEmptyCondVar;
    std::queue<T> dataQueue;
};
