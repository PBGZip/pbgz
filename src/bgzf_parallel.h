/*
 * bgzf_parallel.h - parallel BGZF decoder for the BAM read path
 *
 * Cuts BGZF gzip members out of the raw stream by their BC/BSIZE field and inflates
 * them in parallel (a creator thread plus N inflate workers), serving inflated bytes
 * to the reader in member order. Falls back to serial inflate for plain gzip. A
 * corrupt member latches failed() and stops read(); the BAM reader turns that into
 * a hard error so a truncated input is never archived as a successful run.
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#ifndef _BGZF_PARALLEL_H_
#define _BGZF_PARALLEL_H_

#include "bgzf_codec.h"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <deque>
#include <mutex>
#include <pthread.h>   /* pthread_setname_np: the two thread roles below are visible in ps -L */
#include <string>
#include <thread>
#include <vector>

class BgzfParallelDecoder {
public:
    /* Raw source: return bytes actually read into dst (0 = EOF). The callback
       is only ever called from the creator thread, sequentially. */
    typedef size_t (*RawRead)(void* ctx, void* dst, size_t n);

    static constexpr int kMaxInflated = 1 << 16;  /* 64 KiB per BGZF member */
    static constexpr int kRingSize    = 96;       /* ~6 MiB of blocks in flight */

    BgzfParallelDecoder()
        : started_(false), stopped_(false), serialMode_(false) {}

    /* True once a member header or its deflate payload was found corrupt/truncated. */
    bool failed() const { return failed_.load(); }
    bool inflateFailed() const { return inflateFailed_.load(); }
    int errorCode() const { return errorCode_.load(); }
    uint64_t errorOffset() const { return errorOffset_.load(); }

    /* Human-readable reason for the failure; empty when failed() is false. */
    std::string errorText() const
    {
        std::lock_guard<std::mutex> lk(mtx_);
        return errText_;
    }

    ~BgzfParallelDecoder() { stop(); }

    BgzfParallelDecoder(const BgzfParallelDecoder&) = delete;
    BgzfParallelDecoder& operator=(const BgzfParallelDecoder&) = delete;

    /* Probe the stream head and, if it is BGZF, start the creator + workers.
       Returns false if the stream is not cuttable BGZF (nothing consumed); the
       caller then falls back to serial inflate. */
    bool start(void* ctx, RawRead rr, const uint8_t* head, size_t headLen, int threads)
    {
        ctx_ = ctx;
        rr_ = rr;
        headStart_ = head;
        headLen_ = headLen;
        headOff_ = 0;
        produced_ = 0;
        consumed_ = 0;
        noMore_ = false;
        stopped_ = false;
        failed_ = false;
        inflateFailed_ = false;
        errorCode_ = 0;
        errorOffset_ = 0;
        errText_.clear();
        collectErr_.clear();
        rawPos_ = 0;

        if (threads < 1) threads = 1;
        if (threads > 8) threads = 8;

        if (!looksBgzf(head, headLen)) {
            return false;
        }
        serialMode_ = false;

        ring_.resize(kRingSize);
        for (auto& m : ring_) {
            m.outLen = 0;
            m.ready = false;
        }
        inflaters_.clear();
        inflaters_.reserve(threads);
        try {
            for (int i = 0; i < threads; ++i)
                inflaters_.emplace_back(&BgzfParallelDecoder::inflateLoop, this, i);
            creator_ = std::thread(&BgzfParallelDecoder::creatorLoop, this);
        } catch (...) {
            stop();
            return false;
        }
        started_ = true;
        return true;
    }

    /* Pull n inflated bytes; 0 means end of stream or (when failed()) corrupt input. */
    size_t read(void* dst, size_t n)
    {
        if (!started_ || stopped_)
            return 0;
        uint8_t* out = static_cast<uint8_t*>(dst);
        size_t got = 0;
        std::unique_lock<std::mutex> lk(mtx_);
        while (got < n) {
            if (failed_.load()) {
                /* Stop handing out bytes from a stream whose block failed to inflate. */
                break;
            }
            BgzfMember& m = ring_[consumed_ % kRingSize];
            if (m.ready) {
                /* Copy what remains of this member. */
                const size_t avail = (size_t)m.outLen - m.outOff;
                const size_t take = std::min(avail, n - got);
                if (take > 0) {
                    memcpy(out + got, m.out + m.outOff, take);
                    m.outOff += (uint32_t)take;
                    got += take;
                }
                if (m.outOff == (uint32_t)m.outLen) {
                    /* Whole member consumed. */
                    if (m.outLen == 0 && produced_ > consumed_ + 1) {
                        /* A zero-output member in the middle is abnormal; the
                           only legal one is the final BGZF EOF marker. */
                    }
                    const uint64_t seq = consumed_;
                    m.ready = false;
                    /* Keep capacity so the creator/ring can recycle the buffer
                       without a malloc/free for every BGZF member. */
                    m.comp.clear();
                    ++consumed_;
                    cvCreator_.notify_all();
                    if (seq + 1 == produced_ && noMore_) {
                        /* Consumer caught up with the producer end. */
                        break;
                    }
                }
                continue;
            }
            if (noMore_) {
                /* No member available and the producer is done. */
                break;
            }
            cvRead_.wait(lk);
        }
        return got;
    }

    void stop()
    {
        bool expected = false;
        if (!stopped_.compare_exchange_strong(expected, true))
            return; /* already stopping / stopped */
        if (!started_)
            return;
        cvCreator_.notify_all();
        cvWork_.notify_all();
        cvRead_.notify_all();
        if (creator_.joinable())
            creator_.join();
        for (auto& t : inflaters_)
            if (t.joinable())
                t.join();
        inflaters_.clear();
        started_ = false;
    }

private:
    struct BgzfMember {
        std::vector<uint8_t> comp;  /* compressed member bytes */
        uint8_t out[kMaxInflated];  /* inflated payload */
        uint32_t outLen;
        uint32_t outOff;            /* reader offset inside out */
        uint64_t rawOff;            /* byte offset of this member in the input */
        bool ready;
        BgzfMember() : outLen(0), outOff(0), rawOff(0), ready(false) {}
    };

    /*
     * Latch the first corruption seen by the creator or an inflate worker. The reader
     * stops serving bytes and the BAM block reader turns this into a hard failure, so
     * a truncated archive can never be reported as a successful compression.
     */
    void noteError(bool inflate, int code, uint64_t offset, std::string text)
    {
        {
            /* Publish the message before failed_ becomes visible, so a reader that wakes on
               the flag never observes an empty diagnostic. */
            std::lock_guard<std::mutex> lk(mtx_);
            if (failed_.load()) {
                return;
            }
            errText_ = std::move(text);
            inflateFailed_.store(inflate);
            errorCode_.store(code);
            errorOffset_.store(offset);
            failed_.store(true);
        }
        cvRead_.notify_all();
        cvWork_.notify_all();
        cvCreator_.notify_all();
    }

    /* ---- raw byte source (creator thread only) ---- */
    size_t readRaw(void* dst, size_t n)
    {
        size_t got = 0;
        uint8_t* out = static_cast<uint8_t*>(dst);
        while (got < n) {
            if (headOff_ < headLen_) {
                const size_t c = std::min(n - got, headLen_ - headOff_);
                memcpy(out + got, headStart_ + headOff_, c);
                headOff_ += c;
                got += c;
                continue;
            }
            const size_t r = rr_(ctx_, out + got, n - got);
            if (r == 0)
                break;
            got += r;
        }
        rawPos_ += got;
        return got;
    }

    /* ---- BGZF header probing (no consumption) ---- */
    static bool looksBgzf(const uint8_t* b, size_t n)
    {
        if (n < 12 || b[0] != 0x1f || b[1] != 0x8b || b[2] != 0x08)
            return false;
        const uint8_t flg = b[3];
        if (!(flg & 0x04))   /* no FEXTRA => no BC subfield => not BGZF */
            return false;
        const size_t xlen = (size_t)b[10] | ((size_t)b[11] << 8);
        if (12 + xlen > n)
            return false;
        for (size_t i = 12; i + 4 <= 12 + xlen; ++i) {
            if (b[i] == 'B' && b[i + 1] == 'C' &&
                b[i + 2] == 0x02 && b[i + 3] == 0x00) {
                return true;  /* found the BC (BSIZE) subfield */
            }
        }
        return false;
    }

    /* Read one gzip member header from the raw source, then its whole
       compressed body, returning the member size; 0 on clean EOF, ~0 on
       a truncated/corrupt header. */
    uint64_t collectMember(std::vector<uint8_t>& out)
    {
        uint8_t hdr[18];
        size_t h = readRaw(hdr, 12);
        if (h == 0)
            return 0; /* EOF */
        if (h < 12) {
            collectErr_ = "unexpected end of file in BGZF member header";
            return UINT64_MAX; /* truncated header */
        }
        if (hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 0x08) {
            collectErr_ = "invalid gzip/BGZF member header";
            return UINT64_MAX;
        }
        const uint8_t flg = hdr[3];
        size_t skip = 10;
        size_t xlen = 0;
        if (flg & 0x04) {
            xlen = (size_t)hdr[10] | ((size_t)hdr[11] << 8);
            skip = 12 + xlen;
        }
        uint64_t memberSize = 0;
        bool foundBc = false;
        /* The header may extend beyond the 12 bytes we already have: reread
           the whole variable-length header so parsing is straightforward. */
        std::vector<uint8_t> varHeadVec;
        uint8_t varHeadStack[512];
        uint8_t* varHead = varHeadStack;
        if (skip > sizeof(varHeadStack)) {
            varHeadVec.resize(skip);
            varHead = varHeadVec.data();
        }
        if (skip > 12) {
            memcpy(varHead, hdr, 12);
            size_t have = 12;
            while (have < skip) {
                const size_t r = readRaw(varHead + have, skip - have);
                if (r == 0) {
                    collectErr_ = "unexpected end of file in BGZF member header";
                    return UINT64_MAX;
                }
                have += r;
            }
            /* memberSize comes from the BC extra subfield, when present */
            for (size_t i = 12; i + 6 <= skip; ++i) {
                if (varHead[i] == 'B' && varHead[i + 1] == 'C' &&
                    varHead[i + 2] == 0x02 && varHead[i + 3] == 0x00) {
                    memberSize = (uint64_t)(varHead[i + 4] | (varHead[i + 5] << 8)) + 1;
                    foundBc = true;
                    break;
                }
            }
        } else {
            memberSize = 0;
        }

        auto shortHeader = [this]() {
            collectErr_ = "unexpected end of file in BGZF member header";
            return UINT64_MAX;
        };
        if (flg & 0x08) { /* FNAME: NUL-terminated */
            uint8_t c;
            do {
                if (readRaw(&c, 1) == 0)
                    return shortHeader();
            } while (c != 0);
        }
        if (flg & 0x10) { /* FCOMMENT */
            uint8_t c;
            do {
                if (readRaw(&c, 1) == 0)
                    return shortHeader();
            } while (c != 0);
        }
        if (flg & 0x02) { /* FHCRC: 2 bytes */
            uint8_t two[2];
            if (readRaw(two, 2) != 2)
                return shortHeader();
        }

        if (!foundBc) {
            collectErr_ = "gzip member is not BGZF (missing BC extra field)";
            return UINT64_MAX; /* cannot split; caller falls back */
        }

        out.resize((size_t)memberSize);
        if (memberSize <= skip) {
            memcpy(out.data(), hdr, std::min((size_t)memberSize, (size_t)12));
            if (memberSize > 12)
                memcpy(out.data() + 12, varHead + 12, memberSize - 12);
            return memberSize;
        }
        memcpy(out.data(), hdr, 12);
        if (skip > 12) {
            memcpy(out.data() + 12, varHead + 12, skip - 12);
        }
        size_t have = skip;
        while (have < memberSize) {
            const size_t r = readRaw(out.data() + have, (size_t)(memberSize - have));
            if (r == 0) {
                collectErr_ = "unexpected end of file inside a BGZF member";
                return UINT64_MAX;
            }
            have += r;
        }
        return memberSize;
    }

    /* ---- creator: cut members / fall back to serial inflate ---- */
    void creatorLoop()
    {
        pthread_setname_np(pthread_self(), "bgzfcreator");
        std::vector<uint8_t> memberBuf;
        for (;;) {
            if (stopped_)
                return;
            /* Bound the number of produced-but-unconsumed members. */
            {
                std::unique_lock<std::mutex> lk(mtx_);
                cvCreator_.wait(lk, [this] {
                    return stopped_ || (consumed_ + (uint64_t)kRingSize > produced_);
                });
                if (stopped_)
                    return;
            }
            const uint64_t seq = produced_;
            const uint64_t memberOff = rawPos_;
            const uint64_t sz = collectMember(memberBuf);
            if (sz == UINT64_MAX) {
                /* Let the members already handed to the workers finish first: when a broken
                   block is what threw the cutter off, the inflate failure is the useful
                   diagnostic, not the bogus header it happened to land on. */
                {
                    std::unique_lock<std::mutex> lk(mtx_);
                    cvWork_.wait(lk, [this] { return stopped_ || inflateDone_ == produced_; });
                }
                noteError(false, 0, memberOff,
                          collectErr_ + " at offset " + std::to_string(memberOff));
                std::lock_guard<std::mutex> lk(mtx_);
                noMore_ = true;
                cvRead_.notify_all();
                return;
            }
            if (sz == 0) { /* raw EOF */
                break;
            }
            {
                std::lock_guard<std::mutex> lk(mtx_);
                BgzfMember& m = ring_[seq % kRingSize];
                m.comp.swap(memberBuf);
                memberBuf.clear();
                m.outOff = 0;
                m.rawOff = memberOff;
                ++produced_;
            }
            {
                std::lock_guard<std::mutex> lk(mtx_);
                jobQ_.push_back(seq);
            }
            cvWork_.notify_one();
        }
        /* Producer EOF: wait for every enqueued member to be inflated, then
           publish end-of-stream so the reader can return short/EOF. */
        {
            std::unique_lock<std::mutex> lk(mtx_);
            cvWork_.wait(lk, [this] { return stopped_ || inflateDone_ == produced_; });
        }
        {
            std::lock_guard<std::mutex> lk(mtx_);
            noMore_ = true;
            cvRead_.notify_all();
        }
    }

    /*
     * One reusable libdeflate inflater per worker thread. Each call receives a
     * complete BGZF gzip member (header + deflate payload + crc32/isize trailer)
     * and validates the gzip wrapper and checksum. Benchmarks show libdeflate
     * inflates BGZF members faster than ISA-L on x86, so the read path stays on
     * libdeflate while the write path uses ISA-L igzip deflate.
     */
    struct MemberInflater {
        libdeflate_decompressor* decompressor;
        MemberInflater() : decompressor(libdeflate_alloc_decompressor()) {}
        ~MemberInflater()
        {
            if (decompressor != nullptr) {
                libdeflate_free_decompressor(decompressor);
            }
        }
        MemberInflater(const MemberInflater&) = delete;
        MemberInflater& operator=(const MemberInflater&) = delete;
        bool inflate(const std::vector<uint8_t>& comp, uint8_t* out, size_t outCap,
                     size_t& outLen, int& code)
        {
            if (decompressor == nullptr) {
                code = -1;
                return false;
            }
            const enum libdeflate_result rc = libdeflate_gzip_decompress(
                decompressor, comp.data(), comp.size(), out, outCap, &outLen);
            code = (int)rc;
            return rc == LIBDEFLATE_SUCCESS;
        }
    };

    void inflateLoop(int idx)
    {
        pthread_setname_np(pthread_self(),
                           std::string("bgzfinflate_").append(std::to_string(idx)).c_str());
        MemberInflater inflater;
        for (;;) {
            uint64_t seq;
            {
                std::unique_lock<std::mutex> lk(mtx_);
                cvWork_.wait(lk, [this] { return stopped_ || !jobQ_.empty(); });
                if (stopped_)
                    break;
                seq = jobQ_.front();
                jobQ_.pop_front();
            }
            BgzfMember& m = ring_[seq % kRingSize];
            /* Each job is a complete BGZF gzip member (header + deflate payload
               + crc32/isize trailer), so it inflates in one shot into the full
               64 KiB member buffer. The gzip trailer is validated (CRC + ISIZE)
               exactly like the previous zlib path. */
            size_t actualOut = 0;
            int code = 0;
            const bool ok = inflater.inflate(
                m.comp, m.out, (size_t)kMaxInflated, actualOut, code);
            if (!ok) {
                /* A member that will not inflate is a corrupt input, not EOF: latch it so
                   the reader aborts instead of silently dropping the block. */
                noteError(true, code, m.rawOff,
                          std::string("BGZF member at offset ") + std::to_string(m.rawOff) +
                          " failed to inflate (rc=" + std::to_string(code) + ")");
            }
            {
                std::lock_guard<std::mutex> lk(mtx_);
                /* On failure the output buffer is not published as valid data. */
                m.outLen = ok ? (uint32_t)actualOut : 0;
                m.ready = true;
                ++inflateDone_;
                cvRead_.notify_all();
                cvWork_.notify_all(); /* wake the creator's end-of-stream wait */
            }
        }
    }

private:
    void* ctx_ = nullptr;
    RawRead rr_ = nullptr;
    const uint8_t* headStart_ = nullptr;
    size_t headLen_ = 0;
    size_t headOff_ = 0;

    std::vector<BgzfMember> ring_;
    std::deque<uint64_t> jobQ_;

    std::atomic<bool> started_{false};
    std::atomic<bool> stopped_{false};
    bool serialMode_;

    /* First corruption seen; the reader consults these before returning more bytes. */
    std::atomic<bool> failed_{false};
    std::atomic<bool> inflateFailed_{false};
    std::atomic<int> errorCode_{0};
    std::atomic<uint64_t> errorOffset_{0};
    std::string errText_;          /* guarded by mtx_ */
    std::string collectErr_;       /* creator thread only */
    uint64_t rawPos_ = 0;          /* creator thread only: bytes consumed from the source */

    mutable std::mutex mtx_;
    std::condition_variable cvRead_;    /* reader waits for its member/EOF */
    std::condition_variable cvWork_;    /* inflaters wait for jobs */
    std::condition_variable cvCreator_; /* creator waits for a free slot */

    uint64_t produced_ = 0;     /* members handed to the inflaters */
    uint64_t consumed_ = 0;     /* members fully read by read() */
    uint64_t inflateDone_ = 0;  /* members inflated (workers) */
    bool noMore_ = false;       /* producer finished, no more members */

    std::thread creator_;
    std::vector<std::thread> inflaters_;
};


/*
 * Parallel BGZF encoder for the BAM write path.
 *
 * The writer acts as producer/consumer: it submits raw 64 KiB members, N deflate
 * workers compress them, and completed members are written back in order through a
 * sink callback. The writer thread only copies/submits and calls the sink, so the
 * deflate CPU cost no longer sits on it (the mirror of BgzfParallelDecoder).
 */
class BgzfParallelEncoder {
public:
    typedef int32_t (*CompressFn)(const uint8_t* src, size_t srcLen, std::vector<uint8_t>& out);
    typedef int32_t (*WriteFn)(void* ctx, const uint8_t* data, size_t len);

    static constexpr size_t kMaxBlock = 1 << 16;  /* uncompressed payload per BGZF member */
    static constexpr int kRingSize = 96;          /* members in flight (~12 MiB incl. output) */

    BgzfParallelEncoder() = default;
    ~BgzfParallelEncoder() { stop(); }

    BgzfParallelEncoder(const BgzfParallelEncoder&) = delete;
    BgzfParallelEncoder& operator=(const BgzfParallelEncoder&) = delete;

    /* Start the deflate worker pool. threads <= 0 means hardware_concurrency; capped at 8. */
    bool start(int threads, CompressFn compress, void* ctx, WriteFn sink)
    {
        if (started_ || compress == nullptr || sink == nullptr) {
            return false;
        }
        compress_ = compress;
        ctx_ = ctx;
        sink_ = sink;
        if (threads <= 0) {
            threads = (int)std::thread::hardware_concurrency();
            if (threads <= 0) {
                threads = 2;
            }
        }
        if (threads > 8) {
            threads = 8;
        }

        ring_.resize(kRingSize);
        produced_ = 0;
        consumed_ = 0;
        failed_ = false;
        stopped_ = false;
        pending_.clear();
        pendingPos_ = 0;

        workers_.clear();
        workers_.reserve((size_t)threads);
        /* Mark started before spawning: if a spawn throws, stop() must join the
           workers that did get created. */
        started_ = true;
        try {
            for (int i = 0; i < threads; ++i) {
                workers_.emplace_back(&BgzfParallelEncoder::deflateLoop, this, i);
            }
        } catch (...) {
            stop();
            return false;
        }
        return true;
    }

    /* Append raw BAM bytes; full members are submitted and ready output is written via sink. */
    int32_t write(const void* data, size_t len)
    {
        if (!started_ || stopped_) {
            return -1;
        }
        if (len != 0) {
            const uint8_t* p = static_cast<const uint8_t*>(data);
            pending_.insert(pending_.end(), p, p + len);
        }
        int32_t rc = submitPending(false);
        if (rc != 0) {
            return rc;
        }
        drainReady();
        return failed_ ? -1 : 0;
    }

    /* Submit the trailing partial member and write every remaining compressed member. */
    int32_t finish()
    {
        if (!started_ || stopped_) {
            return -1;
        }
        int32_t rc = submitPending(true);
        if (rc != 0) {
            return rc;
        }
        while (true) {
            {
                std::lock_guard<std::mutex> lk(mtx_);
                if (consumed_ >= produced_) {
                    break;
                }
                if (failed_) {
                    return -1;
                }
            }
            rc = takeOneAndWrite();
            if (rc != 0) {
                return rc;
            }
        }
        pending_.clear();
        pendingPos_ = 0;
        return failed_ ? -1 : 0;
    }

    void stop()
    {
        bool expected = false;
        if (!stopped_.compare_exchange_strong(expected, true)) {
            return;   /* already stopping / stopped */
        }
        if (!started_) {
            return;
        }
        cvWork_.notify_all();
        cvReady_.notify_all();
        for (auto& t : workers_) {
            if (t.joinable()) {
                t.join();
            }
        }
        workers_.clear();
        started_ = false;
    }

private:
    struct Member {
        std::vector<uint8_t> raw;   /* uncompressed payload */
        std::vector<uint8_t> comp;  /* complete BGZF bytes */
        bool ready = false;
        bool failed = false;
    };

    size_t pendingSize() const { return pending_.size() - pendingPos_; }

    /* Compact the producer-side pending buffer after its consumed prefix grows. */
    void compactPending()
    {
        if (pendingPos_ == pending_.size()) {
            pending_.clear();
            pendingPos_ = 0;
        } else if (pendingPos_ >= (1u << 20)) {
            pending_.erase(pending_.begin(), pending_.begin() + (std::ptrdiff_t)pendingPos_);
            pendingPos_ = 0;
        }
    }

    /* Submit full members (and the tail when final). Waits for a free slot by draining. */
    int32_t submitPending(bool final)
    {
        while (true) {
            const size_t avail = pendingSize();
            if (avail == 0) {
                break;
            }
            size_t take = 0;
            if (avail >= kMaxBlock) {
                take = kMaxBlock;
            } else if (final) {
                take = avail;
            } else {
                break;
            }

            if (!trySubmit(pending_.data() + pendingPos_, take)) {
                const int32_t rc = takeOneAndWrite();
                if (rc != 0) {
                    return rc;
                }
                continue;
            }
            pendingPos_ += take;
        }
        compactPending();
        return 0;
    }

    /* Copy one member into the ring; false when every slot is still in flight. */
    bool trySubmit(const uint8_t* data, size_t len)
    {
        uint64_t seq = 0;
        {
            std::lock_guard<std::mutex> lk(mtx_);
            if (stopped_ || produced_ >= consumed_ + (uint64_t)kRingSize) {
                return false;
            }
            seq = produced_++;
            Member& m = ring_[seq % kRingSize];
            m.raw.assign(data, data + len);
            m.comp.clear();
            m.ready = false;
            m.failed = false;
            jobQ_.push_back(seq);
        }
        cvWork_.notify_one();
        return true;
    }

    /* Write every member that is already compressed, without waiting. */
    void drainReady()
    {
        while (true) {
            std::vector<uint8_t> block;
            {
                std::lock_guard<std::mutex> lk(mtx_);
                if (stopped_ || consumed_ >= produced_) {
                    return;
                }
                Member& m = ring_[consumed_ % kRingSize];
                if (!m.ready) {
                    return;
                }
                if (m.failed) {
                    failed_ = true;
                    return;
                }
                block.swap(m.comp);
                m.ready = false;
                m.raw.clear();
                ++consumed_;
            }
            if (!block.empty() && sink_(ctx_, block.data(), block.size()) != 0) {
                std::lock_guard<std::mutex> lk(mtx_);
                failed_ = true;
                return;
            }
        }
    }

    /* Wait for the next in-order member, then write it via the sink. */
    int32_t takeOneAndWrite()
    {
        std::vector<uint8_t> block;
        {
            std::unique_lock<std::mutex> lk(mtx_);
            cvReady_.wait(lk, [this] {
                return stopped_ || failed_ || consumed_ >= produced_ ||
                       ring_[consumed_ % kRingSize].ready;
            });
            if (stopped_ || failed_) {
                return -1;
            }
            if (consumed_ >= produced_) {
                return 0;
            }
            Member& m = ring_[consumed_ % kRingSize];
            if (!m.ready) {
                return 0;
            }
            if (m.failed) {
                failed_ = true;
                return -1;
            }
            block.swap(m.comp);
            m.ready = false;
            m.raw.clear();
            ++consumed_;
        }
        if (!block.empty() && sink_(ctx_, block.data(), block.size()) != 0) {
            std::lock_guard<std::mutex> lk(mtx_);
            failed_ = true;
            return -1;
        }
        return 0;
    }

    void deflateLoop(int idx)
    {
        pthread_setname_np(pthread_self(),
                           std::string("bgzfdeflate_").append(std::to_string(idx)).c_str());
        for (;;) {
            uint64_t seq = 0;
            {
                std::unique_lock<std::mutex> lk(mtx_);
                cvWork_.wait(lk, [this] { return stopped_ || !jobQ_.empty(); });
                if (stopped_) {
                    return;
                }
                seq = jobQ_.front();
                jobQ_.pop_front();
            }

            Member& m = ring_[seq % kRingSize];
            std::vector<uint8_t> comp;
            const int32_t rc = compress_(m.raw.data(), m.raw.size(), comp);
            {
                std::lock_guard<std::mutex> lk(mtx_);
                if (rc != 0) {
                    m.failed = true;
                    failed_ = true;
                } else {
                    m.comp.swap(comp);
                }
                m.ready = true;
            }
            cvReady_.notify_all();
        }
    }

private:
    CompressFn compress_ = nullptr;
    WriteFn sink_ = nullptr;
    void* ctx_ = nullptr;

    std::vector<Member> ring_;
    std::deque<uint64_t> jobQ_;
    std::vector<std::thread> workers_;

    std::mutex mtx_;
    std::condition_variable cvWork_;   /* deflaters wait for jobs */
    std::condition_variable cvReady_;  /* producer waits for the next in-order member */

    uint64_t produced_ = 0;   /* members submitted */
    uint64_t consumed_ = 0;   /* members written */
    bool started_ = false;
    std::atomic<bool> stopped_{false};
    std::atomic<bool> failed_{false};

    /* Producer-side partial member; only touched by the writer thread. */
    std::vector<uint8_t> pending_;
    size_t pendingPos_ = 0;
};

#endif
