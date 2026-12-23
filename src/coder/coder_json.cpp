/*
 * coder_json.cpp - Source file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#include "coder_json.h"
#include "coder.h"   /* coder_ns helpers (safe_alloc/safe_free/check_exit) used below */

coder_json::coder_json(int32_t level) : cLevel(level)
{
}

coder_json::~coder_json()
{
}

/* Compress JSON data, returns compressed length; a negative value means the out buffer is too small. */
int64_t coder_json::encoder(const Json::Value &in, uint8_t *out, const int64_t out_len)
{
    Json::StreamWriterBuilder builder;
    /* Write compact JSON: indentation only adds whitespace that zstd still pays for. */
    builder["indentation"] = "";
    if (in.empty())
        return 0;
    const std::string encjson = Json::writeString(builder, in);
    ZSTD_CCtx *const cctx = ZSTD_createCCtx();
    if (cctx ==  nullptr) {
        return -1;
    }
    
    check_exit(ZSTD_CCtx_setParameter(cctx, ZSTD_c_compressionLevel, cLevel), coder_ns::CODER_ERR_BAD_ARGS, "ZSTD_CCtx_setParameter cLevel failed!");
    check_exit(ZSTD_CCtx_setParameter(cctx, ZSTD_c_checksumFlag, 1), coder_ns::CODER_ERR_INNER, "ZSTD_CCtx_setParameter checksum flag failed!");

    ZSTD_EndDirective const mode = ZSTD_e_end;
    ZSTD_inBuffer input = {encjson.c_str(), encjson.length(), 0};
    ZSTD_outBuffer output = {out, (size_t)(out_len), 0};
    size_t const remaining = ZSTD_compressStream2(cctx, &output, &input, mode);
    if (remaining != 0)
    {
        ZSTD_freeCCtx(cctx);
        coder_exit(coder_ns::CODER_ERR_INNER, "ZSTD_compressStream2 error : out buffer lack of %ld bytes\n", remaining);
    }
    if (input.pos != input.size)
    {
        coder_exit(coder_ns::CODER_ERR_INNER, "ZSTD_compressStream2 error : input.pos %ld != input.size %ld\n", input.pos, input.size);
    }

    ZSTD_freeCCtx(cctx);
    return output.pos;
}

/* Compress JSON data, allocate space internally, compressed data is stored in out */
void coder_json::encoder(const Json::Value &in, std::string &out)
{
    out.clear();
    Json::StreamWriterBuilder builder;
    builder["indentation"] = "";
    if (in.empty())
        return;
    const std::string encjson = Json::writeString(builder, in);
    ZSTD_CCtx *const cctx = ZSTD_createCCtx();
    check_exit(cctx != NULL, coder_ns::CODER_ERR_INNER, "ZSTD_createCCtx() failed!");

    check_exit(ZSTD_CCtx_setParameter(cctx, ZSTD_c_compressionLevel, cLevel), coder_ns::CODER_ERR_INNER, "ZSTD_CCtx_setParameter cLevel failed!");
    check_exit(ZSTD_CCtx_setParameter(cctx, ZSTD_c_checksumFlag, 1), coder_ns::CODER_ERR_INNER, "ZSTD_CCtx_setParameter checksum flag failed!");

    ZSTD_EndDirective const mode = ZSTD_e_end;
    ZSTD_inBuffer input = {encjson.c_str(), encjson.length(), 0};
    uint8_t *buffOut;
    size_t const buffOutSize = ZSTD_DStreamOutSize();
    buffOut = static_cast<uint8_t*>(safe_alloc(buffOutSize));
    check_exit(buffOut, coder_ns::CODER_ERR_MEM_ALLOC_FAIL, "Memory alloc failed");

    int32_t finished;
    do
    {
        /* Compress into the output buffer, appending it to `out` so the buffer can be reused. */
        ZSTD_outBuffer output = {buffOut, buffOutSize, 0};
        size_t const remaining = ZSTD_compressStream2(cctx, &output, &input, mode);
        if (ZSTD_isError(remaining))
        {
            safe_free((void**)&buffOut);
            coder_exit(coder_ns::CODER_ERR_INNER, "ZSTD_compressStream2 error : %s \n", ZSTD_getErrorName(remaining));
        }
        out += std::string((char *)buffOut, output.pos);
        /* On the last chunk, finished when zstd consumed all input and finished the frame. */
        finished = (remaining == 0);
    } while (!finished);

    if (input.pos != input.size)
    {
        safe_free((void**)&buffOut);
        coder_exit(coder_ns::CODER_ERR_INNER, "ZSTD_compressStream2 error : input.pos %ld != input.size %ld\n", input.pos, input.size);
    }

    ZSTD_freeCCtx(cctx);
    safe_free((void**)&buffOut);
}

/* Decompress JSON format data */
void coder_json::decoder(const uint8_t *in, const int64_t in_len, Json::Value &out)
{
    JSONCPP_STRING err;
    Json::CharReaderBuilder builder;
    if (in_len <= 0)
        return;

    ZSTD_DCtx *const dctx = ZSTD_createDCtx();
    check_exit(dctx != NULL, coder_ns::CODER_ERR_INNER, "ZSTD_createDCtx() failed!");

    size_t lastRet = 0;
    std::string outdata = "";
    size_t const buffOutSize = ZSTD_DStreamOutSize();
    uint8_t *buffOut = static_cast<uint8_t*>(safe_alloc(buffOutSize));
    ZSTD_inBuffer input = {in, (size_t)in_len, 0};
    while (input.pos < input.size)
    {
        ZSTD_outBuffer output = {buffOut, buffOutSize, 0};
        size_t const ret = ZSTD_decompressStream(dctx, &output, &input);

        if (ZSTD_isError(ret))
        {
            safe_free((void**)&buffOut);
            coder_exit(coder_ns::CODER_ERR_INNER, "ZSTD_decompress error : %s ", ZSTD_getErrorName(ret));
        }

        outdata += std::string((char*)buffOut, output.pos);
        lastRet = ret;
    }

    if (lastRet != 0)
    {
        /* The last decompress did not end on a frame: the input was truncated. */
        ZSTD_freeDCtx(dctx);
        safe_free((void**)&buffOut);
        coder_exit(coder_ns::CODER_ERR_INNER, "EOF before end of stream: %zu\n", lastRet);
    }

    const std::unique_ptr<Json::CharReader> reader(builder.newCharReader());
    if (!reader->parse((char *)(outdata.c_str()), (char *)(outdata.c_str()) + outdata.size(), &out,
                       &err))
    {
        ZSTD_freeDCtx(dctx);
        safe_free((void**)&buffOut);
        check_exit(false, coder_ns::CODER_ERR_INNER, "json decoder failed");
    }

    ZSTD_freeDCtx(dctx);
    safe_free((void**)&buffOut);
}
