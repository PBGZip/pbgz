/*
 * pbgz_context.cpp - thread-local current runtime context.
 */
#include "pbgz_context.h"

namespace {

thread_local PbgzRuntimeContext *tlsContext = nullptr;

}  // namespace

namespace pbgz_ctx {

PbgzRuntimeContext &global()
{
    static PbgzRuntimeContext instance;
    return instance;
}

PbgzRuntimeContext *current()
{
    return tlsContext;
}

Scope::Scope(PbgzRuntimeContext *ctx) : previous_(tlsContext)
{
    tlsContext = ctx;
}

Scope::~Scope()
{
    tlsContext = previous_;
}

SamInfo &samInfo()
{
    return tlsContext != nullptr ? tlsContext->samInfo : global().samInfo;
}

SamIndex &samIndex()
{
    return tlsContext != nullptr ? tlsContext->samIndex : global().samIndex;
}

BlockPosition &blockPositions()
{
    return tlsContext != nullptr ? tlsContext->blockPositions : global().blockPositions;
}

}  // namespace pbgz_ctx
