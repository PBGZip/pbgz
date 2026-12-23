/*
 * actuator.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

#include <json/json.h>

#include "io_block.h"
#include "coder/coder_io.h"

#include <memory>

class PbgzEngine;

class Actuator {
public:
    virtual int32_t process() = 0;

    virtual int32_t initial() { return 0; }

    virtual int32_t cleanup() { return 0; }

    /*
     * First-block serialization flag: coder thread id==0 finishes block 0 (including
     * preAnalysis) before other threads are released. Defaults to true; SAM overrides
     * it via notifyFlag. See PbgzEngine::firstCoderNotify.
     */
    virtual bool getNotifyFlag() { return true; }

    Actuator(RoughIOBlock* inPtr, RoughIOBlock* outPtr, PbgzEngine* engine = nullptr): inBlockPtr(inPtr), outBlockPtr(outPtr), pbgzEngine(engine) {};

    virtual ~Actuator() {
        inBlockPtr = nullptr;
        outBlockPtr = nullptr;
    }

    /*
     * Sink for all coder_io out-of-range errors during this block's processing. The
     * engine queries it once after actuatorProc returns. Virtual so adapters forward
     * the query to the adaptee that actually opens coder_io.
     */
    virtual const coder_err_sink& ioError() const { return ioErrSink; }

protected:
    /* Sole entry point for constructing a coder_io; views carry the error sink.
       Direct make_shared<coder_io> is reserved for trial compression and unit tests. */
    std::shared_ptr<coder_io> makeCoderIo(const uint8_t* buff, int32_t len, const char* name) {
        return std::make_shared<coder_io>(buff, len, &ioErrSink, name);
    }

    RoughIOBlock* inBlockPtr;
    RoughIOBlock* outBlockPtr;
    PbgzEngine* pbgzEngine;
    coder_err_sink ioErrSink;
};
