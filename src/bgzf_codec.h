/*
 * bgzf_codec.h - BGZF inflate/deflate backend selection
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#pragma once

/*
 * BGZF read (inflate) uses libdeflate, which benchmarks faster than ISA-L for
 * inflating 64 KiB BGZF members. BGZF write (deflate) uses Intel ISA-L's igzip
 * kernels on x86 (SSE4.2/AVX2) and AArch64 (NEON), where the bundled ISA-L
 * source contains igzip deflate implementations. Other architectures keep the
 * libdeflate deflate backend.
 */
#include <libdeflate.h>
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86) || \
    defined(__aarch64__) || defined(_M_ARM64)
#define PBGZ_BGZF_USE_ISAL 1
#include <isa-l/igzip_lib.h>
#include <isa-l/crc.h>
#else
#define PBGZ_BGZF_USE_ISAL 0
#endif
