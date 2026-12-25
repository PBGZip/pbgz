/*
 * pbgz_session.cpp - record-streaming sessions used by the htslib adapter.
 *
 * Writer: host bytes -> ByteQueue -> CompressEngine -> pbgz_io
 * Reader: pbgz_io -> DecompressEngine -> ByteQueue -> host bytes
 *
 * The engines are the same ones the standalone CLI uses; this file only adapts
 * their stream boundary to a host-provided record stream.
 */
#include "pbgz/pbgz.h"

#include "compress_engine.h"
#include "decompress_engine.h"
#include "index_engine.h"
#include "io/callback_io.h"
#include "io/queue_io.h"
#include "io_block.h"
#include "pbgz_index.h"
#include "pbgz_types.h"
#include "block_wrapper.h"
#include "sam_actuator.h"
#include "coder_json.h"

#include <atomic>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <memory>
#include <mutex>
#include <new>
#include <set>
#include <string>
#include <thread>
#include <vector>

#include "hts/pbgz_direct.h"
#include "utils/path_util.h"

/* Shared state between the htslib writer thread (producer of BamColumns) and the
   CompressEngine reader thread (consumer). */
class StructuredBamDirectState {
public:
    struct Block {
        bool raw = false;
        std::shared_ptr<BamColumns> cols;
        std::vector<uint8_t> rawData;
        uint64_t rawLen = 0;
    };

    void setHeader(const char *text, size_t len, int32_t refCount)
    {
        std::lock_guard<std::mutex> lock(mutex_);
        headerText_.assign(text != nullptr ? text : "", text != nullptr ? len : 0);
        refCount_ = refCount;
    }

    void getHeader(std::string &out, int32_t &refCount) const
    {
        std::lock_guard<std::mutex> lock(mutex_);
        out = headerText_;
        refCount = refCount_;
    }

    int32_t getRefCount() const
    {
        std::lock_guard<std::mutex> lock(mutex_);
        return refCount_;
    }

    bool push(Block &&block)
    {
        std::unique_lock<std::mutex> lock(mutex_);
        notFull_.wait(lock, [this] {
            return blocks_.size() < kMaxQueuedBlocks || closed_ || failed_;
        });
        if (closed_ || failed_) {
            return false;
        }
        blocks_.push_back(std::move(block));
        notEmpty_.notify_one();
        return true;
    }

    bool pop(Block &out)
    {
        std::unique_lock<std::mutex> lock(mutex_);
        notEmpty_.wait(lock, [this] {
            return !blocks_.empty() || closed_ || failed_;
        });
        if (failed_) {
            return false;
        }
        if (blocks_.empty()) {
            return false;   /* closed and drained */
        }
        out = std::move(blocks_.front());
        blocks_.pop_front();
        notFull_.notify_one();
        return true;
    }

    void closeInput()
    {
        std::lock_guard<std::mutex> lock(mutex_);
        closed_ = true;
        notEmpty_.notify_all();
        notFull_.notify_all();
    }

    void setError(const std::string &message)
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!failed_) {
            failed_ = true;
            errorText_ = message;
        }
        notEmpty_.notify_all();
        notFull_.notify_all();
    }

    bool failed() const
    {
        std::lock_guard<std::mutex> lock(mutex_);
        return failed_;
    }

private:
    static constexpr size_t kMaxQueuedBlocks = 4;
    mutable std::mutex mutex_;
    std::condition_variable notEmpty_;
    std::condition_variable notFull_;
    std::deque<Block> blocks_;
    std::string headerText_;
    int32_t refCount_ = -1;
    bool closed_ = false;
    bool failed_ = false;
    std::string errorText_;
};

/* BlockReader that serves a pre-built header block followed by already-parsed BAM
   column blocks (or rare raw fallback blocks) from StructuredBamDirectState. */
class StructuredBamBlockReader : public BlockReader {
public:
    explicit StructuredBamBlockReader(std::shared_ptr<StructuredBamDirectState> state)
        : BlockReader(nullptr), state_(std::move(state)) {}

    int64_t readBlock(RoughIOBlock *blockPtr, BlockType /*fileType*/ = TYPE_UNKNOW) override
    {
        if (blockPtr == nullptr || state_ == nullptr) {
            return -1;
        }
        blockPtr->reset();
        if (!headerSent_) {
            headerSent_ = true;
            std::string header;
            int32_t refCount = -1;
            state_->getHeader(header, refCount);
            if (header.empty()) {
                header = "@HD\tVN:1.6\n";
            }
            if (header.back() != '\n') {
                header.push_back('\n');
            }
            if (blockPtr->ensureCapacity(header.size()) != 0) {
                readError_ = true;
                return -1;
            }
            memcpy(blockPtr->getBuffer(), header.data(), header.size());
            for (size_t i = 0; i < header.size(); ++i) {
                if (header[i] == '\n') {
                    blockPtr->getNpos().push_back(i);
                }
            }
            blockPtr->setDataLen((int64_t)header.size());
            blockPtr->setBlockId(blockId++);
            blockPtr->setBlockType(BAM);
            lastBlockHasData_ = false;
            return (int64_t)header.size();
        }

        StructuredBamDirectState::Block block;
        if (!state_->pop(block)) {
            lastBlockHasData_ = false;
            if (state_->failed()) {
                readError_ = true;
                return -1;
            }
            return 0;
        }
        blockPtr->setBlockId(blockId++);
        if (block.raw) {
            if (blockPtr->ensureCapacity(block.rawData.size()) != 0) {
                readError_ = true;
                state_->setError("failed to size raw BAM fallback block");
                return -1;
            }
            if (!block.rawData.empty()) {
                memcpy(blockPtr->getBuffer(), block.rawData.data(), block.rawData.size());
            }
            blockPtr->setDataLen((int64_t)block.rawData.size());
            blockPtr->setBlockType(BINARY);
            lastBlockHasData_ = true;
            return (int64_t)block.rawData.size();
        }
        if (block.cols == nullptr || block.cols->lSeq.empty()) {
            readError_ = true;
            state_->setError("empty structured BAM block");
            return -1;
        }
        block.cols->columnsBuilt = true;
        block.cols->nRecords = (uint32_t)block.cols->lSeq.size();
        block.cols->recordStreamOffset = 0;
        block.cols->refCount = state_->getRefCount();
        blockPtr->setBlockType(BAM);
        blockPtr->setBamColumns(block.cols);
        blockPtr->setBamRawReady(false);
        blockPtr->setDataLen((int64_t)block.rawLen);
        lastBlockHasData_ = true;
        return (int64_t)block.rawLen;
    }

    bool blockHasData(const RoughIOBlock * /*blockPtr*/) const override
    {
        return lastBlockHasData_;
    }

    bool hasReadError() const override
    {
        return readError_ || state_->failed();
    }

private:
    std::shared_ptr<StructuredBamDirectState> state_;
    bool headerSent_ = false;
    bool lastBlockHasData_ = false;
    bool readError_ = false;
};

struct pbgz_session {
    bool writer = false;
    bool closed = false;
    bool initialized = false;
    bool started = false;
    bool embedRefRequested = false;
    bool fastMode = false;
    bool headerDone = false;
    bool eof = false;

    PbgzParameter para;
    pbgz_io hostIo{};
    std::string indexPath;
    bool skipHeaderOnRead = false;
    std::unique_ptr<ByteQueue> queue;
    QueueIOReader *queueReader = nullptr;
    QueueIOWriter *queueWriter = nullptr;
    CallbackIOReader *callbackReader = nullptr;
    CallbackIOWriter *callbackWriter = nullptr;
    std::shared_ptr<StructuredBamDirectState> bamDirect;

    std::unique_ptr<CompressEngine> compressor;
    std::unique_ptr<DecompressEngine> decompressor;
    std::thread engineThread;
    std::atomic<bool> engineDone{false};
    std::atomic<int> engineResult{0};

    mutable std::mutex errMutex;
    std::string error;

    /* Reader line assembly (SAM text mode). */
    std::string lineBuf;
    bool pendingValid = false;
    std::string pendingLine;
    std::string headerText;
    bool headerCached = false;
    bool dataRead = false;

    /* Reader raw-BAM mode. Mode is fixed before the engine starts; text and BAM
       APIs cannot be mixed on one session. */
    bool bamMode = false;
    bool bamHeaderCached = false;
    bool bamHeaderParsed = false;
    bool bamSkipHeaderOnRead = false;
    std::vector<uint8_t> bamHeaderBytes;
    std::vector<uint8_t> bamBuf;
};

namespace {

BlockType toBlockType(int src)
{
    switch (src) {
    case PBGZ_SRC_SAM:    return SAM;
    case PBGZ_SRC_BAM:    return BAM;
    case PBGZ_SRC_FASTQ2: return FASTQ_GEN2;
    case PBGZ_SRC_FASTQ3: return FASTQ_GEN3;
    default:              return TYPE_UNKNOW;
    }
}

void setError(pbgz_session *s, const char *msg)
{
    if (s == nullptr) {
        return;
    }
    std::lock_guard<std::mutex> lock(s->errMutex);
    if (s->error.empty()) {
        s->error = msg ? msg : "unknown error";
    }
}

/* Session owns the host stream: internal callback adapters get a copy with
   close==nullptr so they can be destroyed/recreated for seeks, and the session
   closes the original exactly once. */
void closeHost(pbgz_session *s)
{
    if (s != nullptr && s->hostIo.close != nullptr) {
        s->hostIo.close(s->hostIo.ctx);
        s->hostIo.close = nullptr;
    }
}

pbgz_io hostWithoutClose(const pbgz_session *s)
{
    pbgz_io io = s->hostIo;
    io.close = nullptr;
    return io;
}

void fillParameter(pbgz_session *s, const pbgz_options *opt)
{
    PbgzParameter &p = s->para;
    p.threadNum = (opt != nullptr && opt->threads > 0) ? (uint32_t)opt->threads : 1;
    p.compressLevel = (opt != nullptr && opt->level >= 1 && opt->level <= 9) ? (uint8_t)opt->level : 5;
    p.mode = (opt != nullptr && opt->mode == PBGZ_COMPRESS_MODE_FAST) ? PBGZ_MODE_FAST : PBGZ_MODE_ARCHIVE;
    p.libraryMode = true;
    p.quiet = (opt == nullptr) || opt->quiet != 0;
    p.eagerQualPrior = (opt != nullptr && opt->eager_qual_prior != 0);
    p.showStat = false;
    p.verbose = false;
    p.logLevel = (uint8_t)((opt != nullptr && opt->log_level >= 0 && opt->log_level <= 6)
                               ? opt->log_level : 6);
    p.srcFileType = (opt != nullptr) ? (uint32_t)toBlockType(opt->src_file_type) : 0;
    p.isUnpackRef = (opt == nullptr) || opt->embed_ref == 0;
    p.referenceGenic = (opt != nullptr && opt->reference != nullptr) ? opt->reference : "";
    p.niIndexFile = (opt != nullptr && opt->ni != nullptr) ? opt->ni : "";
    p.indexFile = (opt != nullptr && opt->index_path != nullptr) ? opt->index_path : "";
    p.isMakeIndex = (opt != nullptr && opt->write_index != 0);
    p.isDecToBam = false;
    p.isDecToGZ = false;
    p.isRemoveOriginFile = false;
    p.inputFile = (opt != nullptr && opt->filename != nullptr) ? opt->filename : STDIN;
    p.outputFile = (opt != nullptr && opt->filename != nullptr) ? opt->filename : STDOUT;
}

void startEngine(pbgz_session *s)
{
    s->engineThread = std::thread([s]() {
        int rc = 0;
        try {
            rc = s->writer ? s->compressor->start() : s->decompressor->start();
        } catch (const std::exception &e) {
            setError(s, e.what());
            rc = -1;
        } catch (...) {
            setError(s, "pbgz engine threw an unknown exception");
            rc = -1;
        }
        if (rc != 0) {
            setError(s, "pbgz engine failed");
        }
        s->engineResult.store(rc);
        s->engineDone.store(true);
        if (rc != 0) {
            /* Wake a host thread blocked in pbgz_reader_header/read or writer push. */
            if (s->bamDirect) {
                s->bamDirect->setError("pbgz engine failed");
            } else if (s->queue) {
                s->queue->closeInput();
            }
        }
    });
}

bool ensureStarted(pbgz_session *s)
{
    if (s == nullptr) {
        return false;
    }
    if (!s->initialized) {
        const int rc = s->writer ? s->compressor->init() : s->decompressor->init();
        if (rc != 0) {
            setError(s, "pbgz engine init failed");
            return false;
        }
        s->initialized = true;
    }
    if (!s->started) {
        startEngine(s);
        s->started = true;
    }
    return true;
}

/* Append bytes from the reader's output queue until at least `need` bytes are
   buffered. 1 = enough bytes, 0 = clean EOF, <0 = error. */
int fillBamBuffer(pbgz_session *s, size_t need)
{
    while (s->bamBuf.size() < need) {
        char buf[65536];
        const size_t n = s->queue->pop(buf, sizeof(buf));
        if (n == 0) {
            if (s->queue->isBoundary()) {
                s->queue->clearBoundary();
                continue;
            }
            if (s->queue->isEof()) {
                s->eof = true;
                if (s->engineResult.load() != 0) {
                    setError(s, "pbgz engine failed while reading");
                    return -1;
                }
                return 0;
            }
            if (s->queue->outputClosed()) {
                setError(s, "pbgz reader output was closed");
                return -1;
            }
            continue;
        }
        s->bamBuf.insert(s->bamBuf.end(), (const uint8_t *)buf,
                         (const uint8_t *)buf + n);
    }
    return 1;
}

/* Parse just enough of a BAM header to know its total byte length.
   Returns 1 complete, 0 need more (need set), -1 malformed. */
int parseBamHeaderLength(const uint8_t *p, size_t n, size_t &need)
{
    if (n < 4) {
        need = 4;
        return 0;
    }
    if (std::memcmp(p, "BAM\1", 4) != 0) {
        return -1;
    }
    if (n < 8) {
        need = 8;
        return 0;
    }
    uint32_t lText = 0;
    std::memcpy(&lText, p + 4, 4);
    if (lText > (1u << 28)) {
        return -1;
    }
    const size_t nrefAt = 8ull + (size_t)lText;
    if (n < nrefAt + 4) {
        need = nrefAt + 4;
        return 0;
    }
    uint32_t nRef = 0;
    std::memcpy(&nRef, p + nrefAt, 4);
    if (nRef > 1000000u) {
        return -1;
    }
    size_t pos = nrefAt + 4;
    for (uint32_t i = 0; i < nRef; ++i) {
        if (n < pos + 4) {
            need = pos + 4;
            return 0;
        }
        uint32_t lName = 0;
        std::memcpy(&lName, p + pos, 4);
        if (lName == 0 || lName > 4096u) {
            return -1;
        }
        pos += 4ull + (size_t)lName;
        if (n < pos + 4) {
            need = pos + 4;
            return 0;
        }
        pos += 4;
    }
    need = pos;
    return 1;
}

/* Consume a complete BAM header from the raw BAM stream into bamHeaderBytes. */
int consumeBamHeaderStream(pbgz_session *s)
{
    for (;;) {
        size_t need = 0;
        const int st = parseBamHeaderLength(s->bamBuf.data(), s->bamBuf.size(), need);
        if (st < 0) {
            setError(s, "invalid BAM header in pbgz stream");
            return -1;
        }
        if (st == 1) {
            s->bamHeaderBytes.assign(s->bamBuf.begin(), s->bamBuf.begin() + need);
            s->bamBuf.erase(s->bamBuf.begin(), s->bamBuf.begin() + need);
            s->bamHeaderParsed = true;
            s->bamHeaderCached = true;
            s->headerCached = true;
            return 1;
        }
        const int fill = fillBamBuffer(s, need);
        if (fill < 0) {
            return -1;
        }
        if (fill == 0) {
            setError(s, "truncated BAM header in pbgz stream");
            return -1;
        }
    }
}

/* Read one '\n'-terminated line from the reader's output queue.
   1 = got a line (without '\n'), 0 = EOF, <0 = error. */
int readQueueLine(pbgz_session *s, std::string &line)
{
    for (;;) {
        const size_t nl = s->lineBuf.find('\n');
        if (nl != std::string::npos) {
            line.assign(s->lineBuf, 0, nl);
            s->lineBuf.erase(0, nl + 1);
            if (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            return 1;
        }

        char buf[65536];
        const size_t n = s->queue->pop(buf, sizeof(buf));
        if (n == 0) {
            if (s->queue->isBoundary()) {
                s->queue->clearBoundary();
                continue;
            }
            if (s->queue->isEof()) {
                if (!s->lineBuf.empty()) {
                    line.swap(s->lineBuf);
                    s->lineBuf.clear();
                    return 1;
                }
                s->eof = true;
                if (s->engineResult.load() != 0) {
                    setError(s, "pbgz engine failed while reading");
                    return -1;
                }
                return 0;
            }
            if (s->queue->outputClosed()) {
                setError(s, "pbgz reader output was closed");
                return -1;
            }
            continue;
        }
        s->lineBuf.append(buf, n);
    }
}

bool selectOutputMode(pbgz_session *s, bool wantBam)
{
    if (s == nullptr || s->writer) {
        return false;
    }
    if (!s->started) {
        s->bamMode = wantBam;
        s->para.isDecToBam = wantBam;
        s->para.rawBamOutput = wantBam;
        if (s->decompressor) {
            s->decompressor->parameter.isDecToBam = wantBam;
            s->decompressor->parameter.rawBamOutput = wantBam;
        }
        return true;
    }
    return s->bamMode == wantBam;
}

/* Header-only read straight from block 0. Header blocks are independently
   compressed SAM text, so this needs neither the decompression pipeline nor a
   reference genome. The host stream position is restored before returning. */
bool readHeaderDirect(pbgz_session *s, std::string &headerText)
{
    if (s == nullptr || s->hostIo.read == nullptr || s->hostIo.seek == nullptr ||
        s->hostIo.tell == nullptr) {
        return false;
    }
    const int64_t saved = s->hostIo.tell(s->hostIo.ctx);
    if (saved < 0) {
        return false;
    }
    pbgz_io host = hostWithoutClose(s);
    IOReader *io = makeCallbackReader(host);
    if (io == nullptr) {
        return false;
    }
    bool ok = false;
    PbgzBlockReader *reader = new (std::nothrow) PbgzBlockReader(io);
    if (reader != nullptr && reader->init() == 0) {
        RoughIOBlock inBlock(1u << 20);
        RoughIOBlock outBlock(1u << 20);
        const int64_t n = reader->readBlock(&inBlock);
        if (n > 0 && inBlock.getMetaLen() > 0) {
            Json::Value meta;
            coder_json metaCoder;
            metaCoder.decoder(inBlock.getMetaBuffer(), (int32_t)inBlock.getMetaLen(), meta);
            if (meta.isMember("header")) {
                SamCodecActuator headerActuator(&inBlock, &outBlock, nullptr, nullptr);
                headerActuator.initMetaInfo();
                if (headerActuator.getHeadLineNumber() > 0 &&
                    headerActuator.decompressHeader(&outBlock) == 0 &&
                    outBlock.getDataLen() > 0) {
                    headerText.assign((const char *)outBlock.getBuffer(),
                                      (size_t)outBlock.getDataLen());
                    ok = true;
                }
            }
        }
    }
    delete reader;
    delete io;
    if (s->hostIo.seek(s->hostIo.ctx, saved, SEEK_SET) < 0) {
        return false;
    }
    return ok;
}

}  // namespace

extern "C" pbgz_session *pbgz_writer_open(const pbgz_io *io, const pbgz_options *opt)
{
    if (io == nullptr || io->write == nullptr) {
        return nullptr;
    }

    auto *s = new (std::nothrow) pbgz_session();
    if (s == nullptr) {
        return nullptr;
    }
    s->writer = true;
    fillParameter(s, opt);
    s->fastMode = (opt != nullptr && opt->mode == PBGZ_COMPRESS_MODE_FAST);
    s->embedRefRequested = (opt != nullptr && opt->embed_ref != 0);
    s->hostIo = *io;

    s->queue = std::make_unique<ByteQueue>(64u << 20);
    s->queueReader = new QueueIOReader(*s->queue);
    const pbgz_io host = hostWithoutClose(s);
    s->callbackWriter = static_cast<CallbackIOWriter *>(makeCallbackWriter(host));

    /* Reference packing picks header vs tail from outputFile; use STDOUT when the
       host stream cannot seek, otherwise the real name (also enables the index). */
    if (io->seek == nullptr || io->tell == nullptr || opt == nullptr || opt->filename == nullptr) {
        s->para.outputFile = STDOUT;
        s->para.isMakeIndex = false;
    }

    s->compressor = std::make_unique<CompressEngine>(s->para);
    s->compressor->setExternalIO(s->queueReader, s->callbackWriter);
    /* init/start are deferred so hts_set_threads/fai/level can still apply. */
    return s;
}

extern "C" pbgz_session *pbgz_reader_open(const pbgz_io *io, const pbgz_options *opt)
{
    if (io == nullptr || io->read == nullptr) {
        return nullptr;
    }

    auto *s = new (std::nothrow) pbgz_session();
    if (s == nullptr) {
        return nullptr;
    }
    s->writer = false;
    fillParameter(s, opt);
    s->embedRefRequested = (opt != nullptr && opt->embed_ref != 0);
    s->hostIo = *io;
    if (io->seek == nullptr || io->tell == nullptr) {
        s->para.inputFile = STDIN;
    }
    s->indexPath = (opt != nullptr && opt->index_path != nullptr)
                       ? opt->index_path
                       : (s->para.inputFile != STDIN
                              ? s->para.inputFile + ".pbgzi"
                              : std::string());

    s->queue = std::make_unique<ByteQueue>(64u << 20);
    s->queueWriter = new QueueIOWriter(*s->queue);
    const pbgz_io host = hostWithoutClose(s);
    s->callbackReader = static_cast<CallbackIOReader *>(makeCallbackReader(host));

    s->decompressor = std::make_unique<DecompressEngine>(s->para);
    s->decompressor->setExternalIO(s->callbackReader, s->queueWriter);
    /* init/start are deferred so hts_set_threads/fai can still apply. */
    return s;
}

static bool restartReader(pbgz_session *s, uint64_t offset, uint32_t blockId,
                          bool expectHeader)
{
    if (s == nullptr) {
        return false;
    }
    if (s->hostIo.seek == nullptr ||
        s->hostIo.seek(s->hostIo.ctx, 0, SEEK_CUR) < 0) {
        return false;
    }

    if (s->decompressor) {
        if (s->started) {
            s->decompressor->requestStop();
            char buf[65536];
            while (!s->engineDone.load() || !s->queue->isEof()) {
                const size_t n = s->queue->pop(buf, sizeof(buf));
                if (n == 0) {
                    if (s->queue->isBoundary()) {
                        s->queue->clearBoundary();
                        continue;
                    }
                    if (s->queue->isEof()) {
                        break;
                    }
                }
            }
            if (s->engineThread.joinable()) {
                s->engineThread.join();
            }
        }
        /* Destroy the old engine (and its QueueIOWriter) before replacing the
           queue it references. This also covers the header-only path where the
           engine was never started. */
        s->decompressor.reset();
    }

    s->engineDone.store(false);
    s->engineResult.store(0);
    s->eof = false;
    s->lineBuf.clear();
    s->pendingValid = false;
    s->dataRead = false;
    s->skipHeaderOnRead = true;
    s->bamBuf.clear();
    if (s->bamMode) {
        s->bamSkipHeaderOnRead = expectHeader && s->bamHeaderCached;
        if (!expectHeader) {
            s->bamHeaderParsed = true;
        }
    }

    s->queue = std::make_unique<ByteQueue>(64u << 20);
    s->queueWriter = new QueueIOWriter(*s->queue);
    const pbgz_io host = hostWithoutClose(s);
    s->callbackReader = static_cast<CallbackIOReader *>(makeCallbackReader(host));
    s->decompressor = std::make_unique<DecompressEngine>(s->para);
    s->decompressor->setSeekOffset(offset);
    s->decompressor->setSeekBlockId(blockId);
    s->decompressor->setExternalIO(s->callbackReader, s->queueWriter);
    s->initialized = false;
    s->started = false;
    if (s->hostIo.seek == nullptr || s->hostIo.seek(s->hostIo.ctx, 0, SEEK_SET) < 0) {
        setError(s, "pbgz reader seek requires a seekable stream");
        return false;
    }
    return ensureStarted(s);
}

static int copyHeaderText(pbgz_session *s, char **text, size_t *len)
{
    *text = nullptr;
    *len = 0;
    if (!s->headerText.empty()) {
        *text = static_cast<char *>(std::malloc(s->headerText.size() + 1));
        if (*text == nullptr) {
            return PBGZ_ERR_MEMORY;
        }
        std::memcpy(*text, s->headerText.data(), s->headerText.size());
        (*text)[s->headerText.size()] = '\0';
        *len = s->headerText.size();
    }
    return PBGZ_OK;
}

extern "C" int pbgz_reader_header(pbgz_session *s, char **text, size_t *len)
{
    if (s == nullptr || text == nullptr || len == nullptr || s->writer) {
        return PBGZ_ERR_ARG;
    }
    if (!selectOutputMode(s, false)) {
        return PBGZ_ERR_STATE;
    }
    *text = nullptr;
    *len = 0;
    if (s->headerCached) {
        return copyHeaderText(s, text, len);
    }
    if (!s->started) {
        std::string direct;
        if (readHeaderDirect(s, direct)) {
            if (!direct.empty() && direct.back() != '\n') {
                direct.push_back('\n');
            }
            s->headerText = std::move(direct);
            s->headerCached = true;
            s->headerDone = true;
            s->skipHeaderOnRead = true;
            s->pendingValid = false;
            return copyHeaderText(s, text, len);
        }
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }

    for (;;) {
        std::string line;
        const int rc = readQueueLine(s, line);
        if (rc < 0) {
            return PBGZ_ERR_IO;
        }
        if (rc == 0) {
            /* Header-only file: fall through so the cached header is returned. */
            break;
        }
        if (!line.empty() && line[0] == '@') {
            if (!s->headerText.empty()) {
                s->headerText.push_back('\n');
            }
            s->headerText += line;
            continue;
        }
        /* First data line: keep it for pbgz_reader_read(). */
        s->pendingValid = true;
        s->pendingLine.swap(line);
        break;
    }

    s->headerCached = true;
    s->headerDone = true;
    /* Later concatenated packages carry their own header block; never surface
       those lines as records. */
    s->skipHeaderOnRead = true;
    if (!s->headerText.empty()) {
        s->headerText.push_back('\n');
        *text = static_cast<char *>(std::malloc(s->headerText.size() + 1));
        if (*text == nullptr) {
            return PBGZ_ERR_MEMORY;
        }
        std::memcpy(*text, s->headerText.data(), s->headerText.size());
        (*text)[s->headerText.size()] = '\0';
        *len = s->headerText.size();
    }
    return PBGZ_OK;
}

extern "C" int pbgz_reader_read(pbgz_session *s, char **line, size_t *len)
{
    if (s == nullptr || line == nullptr || len == nullptr || s->writer) {
        return PBGZ_ERR_ARG;
    }
    if (!selectOutputMode(s, false)) {
        return PBGZ_ERR_STATE;
    }
    if (!s->started && !ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    *line = nullptr;
    *len = 0;
    if (s->eof) {
        return 0;
    }

    std::string record;
    for (;;) {
        if (s->pendingValid) {
            record.swap(s->pendingLine);
            s->pendingValid = false;
        } else {
            const int rc = readQueueLine(s, record);
            if (rc < 0) {
                return PBGZ_ERR_IO;
            }
            if (rc == 0) {
                return 0;
            }
        }
        if (s->skipHeaderOnRead && !record.empty() && record[0] == '@') {
            continue;
        }
        break;
    }

    char *out = static_cast<char *>(std::malloc(record.size() + 1));
    if (out == nullptr) {
        return PBGZ_ERR_MEMORY;
    }
    std::memcpy(out, record.data(), record.size());
    out[record.size()] = '\0';
    *line = out;
    *len = record.size();
    s->dataRead = true;
    return 1;
}

static int copyBamHeader(pbgz_session *s, void **hdr, size_t *len)
{
    *hdr = nullptr;
    *len = 0;
    if (s->bamHeaderBytes.empty()) {
        return PBGZ_ERR_FORMAT;
    }
    void *out = std::malloc(s->bamHeaderBytes.size());
    if (out == nullptr) {
        return PBGZ_ERR_MEMORY;
    }
    std::memcpy(out, s->bamHeaderBytes.data(), s->bamHeaderBytes.size());
    *hdr = out;
    *len = s->bamHeaderBytes.size();
    return PBGZ_OK;
}

extern "C" int pbgz_reader_bam_header(pbgz_session *s, void **hdr, size_t *len)
{
    if (s == nullptr || hdr == nullptr || len == nullptr || s->writer) {
        return PBGZ_ERR_ARG;
    }
    *hdr = nullptr;
    *len = 0;
    if (!selectOutputMode(s, true)) {
        return PBGZ_ERR_STATE;
    }
    if (s->bamHeaderCached) {
        return copyBamHeader(s, hdr, len);
    }
    if (!s->started) {
        std::string direct;
        if (readHeaderDirect(s, direct)) {
            std::vector<uint8_t> bamHeader;
            if (buildBamHeaderFromSamText((const uint8_t *)direct.data(), direct.size(),
                                          bamHeader) == 0 && !bamHeader.empty()) {
                s->bamHeaderBytes.swap(bamHeader);
                s->bamHeaderCached = true;
                s->headerCached = true;
                s->headerDone = true;
                /* bamHeaderParsed stays false: when records are requested the
                   engine starts from block 0 and its raw BAM header is skipped. */
                return copyBamHeader(s, hdr, len);
            }
        }
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    if (!s->bamHeaderCached) {
        if (s->bamSkipHeaderOnRead) {
            /* Restarted from block 0 after the header was already fetched: consume
               the stream copy so records line up. */
            if (consumeBamHeaderStream(s) <= 0) {
                return PBGZ_ERR_IO;
            }
            s->bamSkipHeaderOnRead = false;
        } else {
            const int rc = consumeBamHeaderStream(s);
            if (rc <= 0) {
                return PBGZ_ERR_IO;
            }
        }
    }
    return copyBamHeader(s, hdr, len);
}

extern "C" int pbgz_reader_read_bam(pbgz_session *s, void **record, size_t *len)
{
    if (s == nullptr || record == nullptr || len == nullptr || s->writer) {
        return PBGZ_ERR_ARG;
    }
    *record = nullptr;
    *len = 0;
    if (!selectOutputMode(s, true)) {
        return PBGZ_ERR_STATE;
    }
    if (!s->started && !ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    if (s->eof) {
        return 0;
    }
    if (!s->bamHeaderParsed || s->bamSkipHeaderOnRead) {
        const int rc = consumeBamHeaderStream(s);
        if (rc <= 0) {
            return rc == 0 ? 0 : PBGZ_ERR_IO;
        }
        s->bamSkipHeaderOnRead = false;
    }
    for (;;) {
        const int head = fillBamBuffer(s, 4);
        if (head < 0) {
            return PBGZ_ERR_IO;
        }
        if (head == 0) {
            if (!s->bamBuf.empty()) {
                setError(s, "truncated BAM record header in pbgz stream");
                return PBGZ_ERR_FORMAT;
            }
            return 0;
        }
        uint32_t size = 0;
        std::memcpy(&size, s->bamBuf.data(), 4);
        if (size == 0 || size > (1u << 30)) {
            setError(s, "invalid BAM record size in pbgz stream");
            return PBGZ_ERR_FORMAT;
        }
        const size_t total = 4ull + (size_t)size;
        const int body = fillBamBuffer(s, total);
        if (body < 0) {
            return PBGZ_ERR_IO;
        }
        if (body == 0) {
            setError(s, "truncated BAM record in pbgz stream");
            return PBGZ_ERR_FORMAT;
        }
        void *out = std::malloc(size);
        if (out == nullptr) {
            return PBGZ_ERR_MEMORY;
        }
        std::memcpy(out, s->bamBuf.data() + 4, size);
        s->bamBuf.erase(s->bamBuf.begin(), s->bamBuf.begin() + total);
        *record = out;
        *len = size;
        s->dataRead = true;
        return 1;
    }
}

extern "C" int pbgz_reader_seek(pbgz_session *s, int tid, int64_t beg, int64_t end)
{
    if (s == nullptr || s->writer || tid < 0 || beg < 0 || end < beg) {
        return PBGZ_ERR_ARG;
    }
    if (!s->headerCached) {
        return PBGZ_ERR_STATE;
    }
    if (s->indexPath.empty() || !PathUtil::fileExists(s->indexPath)) {
        return PBGZ_ERR_IO;
    }

    SamIndex index;
    std::string path = s->indexPath;
    index.loadFromFile(path);

    std::set<std::pair<uint32_t, int64_t>> blocks;
    index.getSamBlockByRef((uint16_t)tid, beg, end, blocks);
    uint64_t offset = 0;
    uint32_t blockId = 0;
    for (const auto &block : blocks) {
        if (block.second > 0 && (offset == 0 || (uint64_t)block.second < offset)) {
            offset = (uint64_t)block.second;
            blockId = block.first;
        }
    }
    if (offset == 0) {
        s->eof = true;
        return PBGZ_OK;
    }
    return restartReader(s, offset, blockId, false) ? PBGZ_OK : PBGZ_ERR_IO;
}

int pbgz_session_enable_bam_direct(pbgz_session *s)
{
    if (s == nullptr || !s->writer || s->started || s->initialized || s->bamDirect ||
        s->compressor == nullptr) {
        return PBGZ_ERR_STATE;
    }
    auto state = std::make_shared<StructuredBamDirectState>();
    StructuredBamBlockReader *reader = new (std::nothrow) StructuredBamBlockReader(state);
    if (reader == nullptr) {
        return PBGZ_ERR_MEMORY;
    }
    s->bamDirect = std::move(state);
    s->compressor->setExternalBlockReader(reader);
    s->para.srcFileType = (uint32_t)BAM;
    s->compressor->parameter.srcFileType = (uint32_t)BAM;
    return PBGZ_OK;
}

int pbgz_session_bam_direct_header(pbgz_session *s, const char *text, size_t len,
                                   int32_t ref_count)
{
    if (s == nullptr || !s->writer || !s->bamDirect || (text == nullptr && len != 0)) {
        return PBGZ_ERR_ARG;
    }
    if (s->started || s->headerDone) {
        return PBGZ_ERR_STATE;
    }
    s->bamDirect->setHeader(text, len, ref_count);
    s->para.srcFileType = (uint32_t)BAM;
    if (s->compressor != nullptr) {
        s->compressor->parameter.srcFileType = (uint32_t)BAM;
    }
    s->headerDone = true;
    return PBGZ_OK;
}

int pbgz_session_bam_direct_push(pbgz_session *s, BamColumns &&cols, uint64_t raw_len)
{
    if (s == nullptr || !s->writer || !s->bamDirect || cols.lSeq.empty()) {
        return PBGZ_ERR_ARG;
    }
    if (!s->headerDone) {
        return PBGZ_ERR_STATE;
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    if (s->engineDone.load() && s->engineResult.load() != 0) {
        return PBGZ_ERR_IO;
    }
    cols.columnsBuilt = true;
    cols.nRecords = (uint32_t)cols.lSeq.size();
    cols.recordStreamOffset = 0;
    auto shared = std::make_shared<BamColumns>(std::move(cols));
    StructuredBamDirectState::Block block;
    block.raw = false;
    block.cols = shared;
    block.rawLen = raw_len;
    if (!s->bamDirect->push(std::move(block))) {
        s->bamDirect->setError("pbgz structured BAM queue closed");
        setError(s, "pbgz structured BAM queue closed");
        return PBGZ_ERR_IO;
    }
    return PBGZ_OK;
}

int pbgz_session_bam_direct_push_raw(pbgz_session *s, const void *data, size_t len)
{
    if (s == nullptr || !s->writer || !s->bamDirect || data == nullptr || len == 0) {
        return PBGZ_ERR_ARG;
    }
    if (!s->headerDone) {
        return PBGZ_ERR_STATE;
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    if (s->engineDone.load() && s->engineResult.load() != 0) {
        return PBGZ_ERR_IO;
    }
    StructuredBamDirectState::Block block;
    block.raw = true;
    block.rawLen = len;
    block.rawData.assign((const uint8_t *)data, (const uint8_t *)data + len);
    if (!s->bamDirect->push(std::move(block))) {
        s->bamDirect->setError("pbgz structured BAM queue closed");
        setError(s, "pbgz structured BAM queue closed");
        return PBGZ_ERR_IO;
    }
    return PBGZ_OK;
}

uint32_t pbgz_bam_direct_reads_per_block(int level)
{
    const uint32_t reads = BlockFactory::samReadsPerBlockOfLevel(
        (uint8_t)((level >= 1 && level <= 9) ? level : 5));
    return reads > 0 ? reads : 10000u;
}

size_t pbgz_bam_direct_block_max_bases(uint32_t reads_per_block)
{
    return (size_t)reads_per_block * 500u;
}

extern "C" int pbgz_writer_bam_header(pbgz_session *s, const void *hdr, size_t len)
{
    if (s == nullptr || !s->writer || hdr == nullptr || len == 0) {
        return PBGZ_ERR_ARG;
    }
    /* The raw BAM record API is valid for both archive and fast writers. */
    s->para.srcFileType = (uint32_t)BAM;
    if (s->compressor && !s->started) {
        s->compressor->parameter.srcFileType = (uint32_t)BAM;
    }
    if (s->headerDone) {
        return PBGZ_ERR_STATE;
    }
    if (!s->queue->push(hdr, len)) {
        setError(s, "pbgz writer queue closed");
        return PBGZ_ERR_IO;
    }
    s->headerDone = true;
    return PBGZ_OK;
}

extern "C" int pbgz_writer_write_bam(pbgz_session *s, const void *record, size_t len)
{
    if (s == nullptr || !s->writer || record == nullptr || len == 0) {
        return PBGZ_ERR_ARG;
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    uint8_t sizeBuf[4];
    const uint32_t size = (uint32_t)len;
    sizeBuf[0] = (uint8_t)(size & 0xff);
    sizeBuf[1] = (uint8_t)((size >> 8) & 0xff);
    sizeBuf[2] = (uint8_t)((size >> 16) & 0xff);
    sizeBuf[3] = (uint8_t)((size >> 24) & 0xff);
    if (!s->queue->push(sizeBuf, sizeof(sizeBuf)) ||
        !s->queue->push(record, len)) {
        setError(s, "pbgz writer queue closed");
        return PBGZ_ERR_IO;
    }
    s->headerDone = true;
    return PBGZ_OK;
}

extern "C" int pbgz_writer_write_bam_batch(pbgz_session *s, const void *data, size_t len)
{
    if (s == nullptr || !s->writer || data == nullptr || len == 0) {
        return PBGZ_ERR_ARG;
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    if (!s->queue->push(data, len)) {
        setError(s, "pbgz writer queue closed");
        return PBGZ_ERR_IO;
    }
    s->headerDone = true;
    return PBGZ_OK;
}

extern "C" int pbgz_writer_header(pbgz_session *s, const char *text, size_t len)
{
    if (s == nullptr || !s->writer || (text == nullptr && len != 0)) {
        return PBGZ_ERR_ARG;
    }
    if (s->fastMode) {
        return PBGZ_ERR_STATE;
    }
    if (s->headerDone) {
        return PBGZ_ERR_STATE;
    }
    if (s->para.srcFileType == 0) {
        s->para.srcFileType = (uint32_t)SAM;
        if (s->compressor && !s->started) {
            s->compressor->parameter.srcFileType = (uint32_t)SAM;
        }
    }
    if (text != nullptr && len > 0) {
        std::string header(text, len);
        if (header.empty() || header.back() != '\n') {
            header.push_back('\n');
        }
        if (!s->queue->push(header.data(), header.size())) {
            setError(s, "pbgz writer queue closed");
            return PBGZ_ERR_IO;
        }
    }
    s->headerDone = true;
    return PBGZ_OK;
}

extern "C" int pbgz_writer_write(pbgz_session *s, const char *line, size_t len)
{
    if (s == nullptr || !s->writer || line == nullptr) {
        return PBGZ_ERR_ARG;
    }
    if (s->fastMode) {
        return PBGZ_ERR_STATE;
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    if (s->engineDone.load() && s->engineResult.load() != 0) {
        return PBGZ_ERR_IO;
    }
    std::string record(line, len);
    if (record.empty() || record.back() != '\n') {
        record.push_back('\n');
    }
    if (!s->queue->push(record.data(), record.size())) {
        setError(s, "pbgz writer queue closed");
        return PBGZ_ERR_IO;
    }
    s->headerDone = true;
    return PBGZ_OK;
}

extern "C" int pbgz_writer_flush(pbgz_session *s)
{
    if (s == nullptr || !s->writer) {
        return PBGZ_ERR_ARG;
    }
    if (!ensureStarted(s)) {
        return PBGZ_ERR_IO;
    }
    if (s->bamDirect) {
        return PBGZ_OK;
    }
    s->queueReader->requestBoundary();
    return PBGZ_OK;
}

extern "C" int pbgz_reader_close(pbgz_session *s)
{
    if (s == nullptr) {
        return PBGZ_ERR_ARG;
    }
    if (s->closed) {
        return PBGZ_OK;
    }
    s->closed = true;

    /* Drain pending output so the engine can finish (early close is intentionally
       allowed; the full-file drain will be replaced by cancellation in P0.2). */
    if (!s->writer && s->started) {
        s->decompressor->requestStop();
        char buf[65536];
        while (!s->engineDone.load() || !s->queue->isEof()) {
            const size_t n = s->queue->pop(buf, sizeof(buf));
            if (n == 0) {
                if (s->queue->isBoundary()) {
                    s->queue->clearBoundary();
                    continue;
                }
                if (s->queue->isEof()) {
                    break;
                }
            }
        }
    }
    if (s->engineThread.joinable()) {
        s->engineThread.join();
    }
    const int rc = s->engineResult.load();
    s->decompressor.reset();
    s->compressor.reset();
    closeHost(s);
    delete s;
    return rc == 0 ? PBGZ_OK : PBGZ_ERR_IO;
}

extern "C" int pbgz_session_set_threads(pbgz_session *s, int threads)
{
    if (s == nullptr || threads < 1) {
        return PBGZ_ERR_ARG;
    }
    if (s->started) {
        if (s->writer || s->dataRead || s->para.threadNum == (uint32_t)threads) {
            return (s->para.threadNum == (uint32_t)threads) ? PBGZ_OK : PBGZ_ERR_STATE;
        }
        /* htslib sets the thread pool after sam_hdr_read(), which has already
           started the reader at one worker.  For seekable inputs, restart the
           reader from the first block with the requested worker count; the
           header is cached and is skipped again on the next read. */
        if (s->hostIo.seek == nullptr ||
            s->hostIo.seek(s->hostIo.ctx, 0, SEEK_CUR) < 0) {
            return PBGZ_ERR_STATE;
        }
        s->para.threadNum = (uint32_t)threads;
        if (!restartReader(s, 0, 0, true)) {
            return PBGZ_ERR_IO;
        }
        return PBGZ_OK;
    }
    s->para.threadNum = (uint32_t)threads;
    if (s->compressor) {
        s->compressor->parameter.threadNum = (uint32_t)threads;
    }
    if (s->decompressor) {
        s->decompressor->parameter.threadNum = (uint32_t)threads;
    }
    return PBGZ_OK;
}

extern "C" int pbgz_session_set_level(pbgz_session *s, int level)
{
    if (s == nullptr || level < 1 || level > 9) {
        return PBGZ_ERR_ARG;
    }
    if (s->started) {
        return PBGZ_ERR_STATE;
    }
    s->para.compressLevel = (uint8_t)level;
    if (s->compressor) {
        s->compressor->parameter.compressLevel = (uint8_t)level;
    }
    return PBGZ_OK;
}

extern "C" int pbgz_session_set_reference(pbgz_session *s, const char *fasta,
                                          const char *ni)
{
    if (s == nullptr) {
        return PBGZ_ERR_ARG;
    }
    if (s->started) {
        return PBGZ_ERR_STATE;
    }
    const std::string ref = fasta != nullptr ? fasta : "";
    const std::string niPath = ni != nullptr ? ni : "";
    s->para.referenceGenic = ref;
    s->para.niIndexFile = niPath;
    s->para.isUnpackRef = !s->embedRefRequested || ref.empty();
    if (s->compressor) {
        s->compressor->parameter.referenceGenic = ref;
        s->compressor->parameter.niIndexFile = niPath;
        s->compressor->parameter.isUnpackRef = s->para.isUnpackRef;
    }
    if (s->decompressor) {
        s->decompressor->parameter.referenceGenic = ref;
        s->decompressor->parameter.niIndexFile = niPath;
    }
    return PBGZ_OK;
}

extern "C" int pbgz_session_set_required_fields(pbgz_session *s, uint32_t fields)
{
    if (s == nullptr || s->writer) {
        return PBGZ_ERR_ARG;
    }
    if (fields == 0 || (fields & ~PBGZ_FIELD_ALL) != 0) {
        return PBGZ_ERR_ARG;
    }
    if (s->started) {
        return PBGZ_ERR_STATE;
    }
    s->para.requiredFields = fields;
    if (s->decompressor) {
        s->decompressor->parameter.requiredFields = fields;
    }
    return PBGZ_OK;
}

extern "C" int pbgz_writer_set_index(pbgz_session *s, const char *index_path)
{
    if (s == nullptr || !s->writer || s->compressor == nullptr) {
        return PBGZ_ERR_ARG;
    }
    s->compressor->parameter.isMakeIndex = true;
    s->para.isMakeIndex = true;
    if (index_path != nullptr && *index_path != '\0') {
        s->compressor->parameter.indexFile = index_path;
        s->para.indexFile = index_path;
    }
    return PBGZ_OK;
}

extern "C" int pbgz_writer_close(pbgz_session *s)
{
    if (s == nullptr) {
        return PBGZ_ERR_ARG;
    }
    if (s->closed) {
        return PBGZ_OK;
    }
    s->closed = true;

    if (!ensureStarted(s)) {
        closeHost(s);
        delete s;
        return PBGZ_ERR_IO;
    }
    if (s->bamDirect) {
        s->bamDirect->closeInput();
    } else {
        s->queueReader->closeInput();
    }
    if (s->engineThread.joinable()) {
        s->engineThread.join();
    }
    const int rc = s->engineResult.load();
    s->compressor.reset();
    const int result = (rc == 0) ? PBGZ_OK : PBGZ_ERR_IO;
    closeHost(s);
    delete s;
    return result;
}

extern "C" const char *pbgz_last_error(pbgz_session *s)
{
    if (s == nullptr) {
        return "";
    }
    std::lock_guard<std::mutex> lock(s->errMutex);
    return s->error.c_str();
}

extern "C" void pbgz_free(void *ptr)
{
    std::free(ptr);
}

extern "C" int pbgz_index_build(const char *pbgz_file, const char *index_file, int threads)
{
    if (pbgz_file == nullptr || *pbgz_file == '\0') {
        return PBGZ_ERR_ARG;
    }

    PbgzParameter p;
    p.inputFile = pbgz_file;
    p.outputFile = (index_file != nullptr && *index_file != '\0')
                       ? index_file
                       : std::string(pbgz_file) + ".pbgzi";
    p.threadNum = threads > 0 ? (uint32_t)threads : 1;
    p.libraryMode = true;
    p.quiet = true;
    p.logLevel = 6;
    p.isMakeIndex = false;
    p.isRemoveOriginFile = false;

    IndexEngine engine(p);
    if (engine.init() != 0) {
        return PBGZ_ERR_IO;
    }
    return engine.start() == 0 ? PBGZ_OK : PBGZ_ERR_IO;
}

extern "C" int pbgz_index_read_stats(const char *index_file, uint64_t *mapped,
                                     uint64_t *unmapped, int nref,
                                     uint64_t *no_coord)
{
    if (index_file == nullptr) {
        return PBGZ_ERR_ARG;
    }
    const std::string statsFile = std::string(index_file) + ".stats";
    FILE *fp = std::fopen(statsFile.c_str(), "rb");
    if (fp == nullptr) {
        return PBGZ_ERR_IO;
    }
    char line[256];
    while (std::fgets(line, sizeof(line), fp) != nullptr) {
        unsigned int chr = 0;
        unsigned long long m = 0, u = 0, c = 0;
        if (line[0] == '*') {
            if (std::sscanf(line, "*\t%llu", &c) == 1 && no_coord != nullptr) {
                *no_coord = (uint64_t)c;
            }
        } else if (std::sscanf(line, "%u\t%llu\t%llu", &chr, &m, &u) == 3) {
            if ((int)chr < nref) {
                if (mapped != nullptr) mapped[chr] = (uint64_t)m;
                if (unmapped != nullptr) unmapped[chr] = (uint64_t)u;
            }
        }
    }
    std::fclose(fp);
    return PBGZ_OK;
}
