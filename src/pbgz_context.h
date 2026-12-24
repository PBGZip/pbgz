/*
 * pbgz_context.h - per-engine runtime state.
 *
 * The original CLI assumed one pbgz file per process, so chromosome tables,
 * the SAM index and block positions were global singletons. Embedding (multiple
 * input files in one samtools process) makes that unsafe. Each engine owns a
 * PbgzRuntimeContext and installs it as the thread-local current context on
 * every thread that touches the codecs.
 */
#pragma once

#include "pbgz_index.h"
#include "sam_info.h"

struct PbgzRuntimeContext {
    SamInfo samInfo;
    SamIndex samIndex;
    BlockPosition blockPositions;
};

namespace pbgz_ctx {

PbgzRuntimeContext &global();

/* Thread-local current context, or nullptr. */
PbgzRuntimeContext *current();

/* RAII install/restore for nested calls. */
class Scope {
public:
    explicit Scope(PbgzRuntimeContext *ctx);
    ~Scope();

    Scope(const Scope &) = delete;
    Scope &operator=(const Scope &) = delete;

private:
    PbgzRuntimeContext *previous_;
};

/* Convenience accessors used by the former singleton implementations. */
SamInfo &samInfo();
SamIndex &samIndex();
BlockPosition &blockPositions();

}  // namespace pbgz_ctx
