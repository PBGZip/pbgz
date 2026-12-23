/*
 * coder_json.h - Header file for pbgz project
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#ifndef _CODER_JSON_H_
#define _CODER_JSON_H_

#include <json/json.h>
#include <zstd.h>


/* JSON encoder using zstd streaming compression algorithm */
class coder_json
{
public:
    /* level [1, 7] */
    coder_json(int32_t level=6);
    virtual ~coder_json();

    /* Compress JSON data, returns compressed length; a negative value means the out buffer is too small. */
    virtual int64_t encoder(const Json::Value &in, uint8_t *out, const int64_t out_len);

    /* Compress JSON data, allocate space internally, compressed data stored in out */
    virtual void encoder(const Json::Value &in, std::string &out);

    /* Decompress JSON format data */
    virtual void decoder(const uint8_t *in, const int64_t in_len, Json::Value &out);

private:
    /* Corresponding compression level */
    int32_t cLevel;
};

#endif
