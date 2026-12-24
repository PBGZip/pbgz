/*
 * fc.h - Frequency compression codec interface
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#ifndef _FC_H_
#define _FC_H_

int fcinit();
 int fc_encode(const unsigned char * input, unsigned char * output, int inputSize, int outputSize);
 int fc_decode(const unsigned char * input, unsigned char * output);

/* Four-symbol DNA profile (input bytes 0..3 after caller remapping). */
int fc_encode_dna(const unsigned char * input, unsigned char * output, int inputSize, int outputSize);
int fc_decode_dna(const unsigned char * input, unsigned char * output);
/* Legacy four-byte MTF header (archives written before packed headers). */
int fc_decode_dna_legacy(const unsigned char * input, unsigned char * output);

#endif