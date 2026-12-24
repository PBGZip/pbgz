/*
 * transform.h - BWT transform for frequency compression
 * Copyright (C) 2025 PBGZip
 *
 * SPDX-License-Identifier: LicenseRef-MITNC-1.0
 *
 * Licensed under the MIT + NO CLAUDE License (MITNC-1.0).
 * See the LICENSE file in the project root for the full license
 * text, including Section 2 (NO CLAUDE EXCLUSION).
 */

#ifndef _BWT_H_
#define _BWT_H_

int fc_transform(unsigned char * T, int n, unsigned char * num_indexes, int * indexes);
/* Primary-index-only BWT (no auxiliary index samples).  Decoding uses fc_untransform
   with num_indexes == 0, which is part of the existing stream format. */
int fc_transform_single(unsigned char * T, int n, int * index);
int fc_untransform(unsigned char * T, int n, int index, unsigned char num_indexes, int * indexes);
#endif