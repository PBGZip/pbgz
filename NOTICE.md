# PBGZ License Notice

## Project License

This project is source-available under the MIT + NO CLAUDE License (MITNC-1.0, SPDX: `LicenseRef-MITNC-1.0`). For detailed license terms, including Section 2 (NO CLAUDE EXCLUSION), please see the [LICENSE](LICENSE) file. The license template is from [the-shop/mitnc](https://github.com/the-shop/mitnc).

## Third-Party Components Notice

### Component Attribution

This project uses the following open-source third-party components. The list covers both libraries built from the source archives in `3rd_party/` and source code vendored directly in the repository.

#### Runtime / Linked Components

##### 1. HTSlib (Version 1.25)
- **License**: MIT/Expat License for files outside `cram/`; Modified BSD 3-Clause License for files in `cram/`. The bundled `htscodecs` component is BSD 3-Clause with some Public Domain components (`c_range_coder.h`, `rANS_byte.h`, `rANS_word.h`).
- **Purpose**: Handling HTS (High-Throughput Sequencing) data formats and BGZF I/O
- **Source**: https://github.com/samtools/htslib
- **Source in this project**: `3rd_party/htslib-1.25.tar.bz2`, built into the static `libhts.a` linked into `pbgz`
- **License text**: `LICENSE` and `htscodecs/LICENSE.md` inside `3rd_party/htslib-1.25.tar.bz2`
- **Modifications**: Upstream library sources are not modified. `3rd_party/build.htslib.sh` builds it statically with libdeflate and bzip2 enabled (libcurl, lzma, S3 and reference cache disabled).

##### 2. Intel ISA-L (Version 2.32.1)
- **License**: BSD 3-Clause License, Copyright(c) 2011-2024 Intel Corporation
- **Purpose**: Optimized DEFLATE/inflate and gzip header support
- **Source**: https://github.com/intel/isa-l
- **Source in this project**: `3rd_party/intel.tar.bz2` (`intel/isa-l/`), built into the static `libisal.a` linked into `pbgz`
- **License text**: `intel/isa-l/LICENSE` inside `3rd_party/intel.tar.bz2`
- **Modifications**: Upstream tarball is unmodified. On aarch64, `3rd_party/build.intel.sh` applies a build-time workaround that excludes the SVE source file and adds non-SVE stubs so the library can be built with ARMv8.0-baseline toolchains. Other components in the Intel archive (for example `isa-l_crypto` and `intel-ipsec-mb`) are not built or used by PBGZ.

##### 3. libdeflate (Version 1.26)
- **License**: MIT License, Copyright 2016 Eric Biggers, Copyright 2024 Google LLC
- **Purpose**: High-performance DEFLATE and gzip compression/decompression
- **Source**: https://github.com/ebiggers/libdeflate
- **Source in this project**: `3rd_party/libdeflate-1.26.tar.gz`, built into the static `libdeflate.a`
- **License text**: `libdeflate-1.26/COPYING` inside the source archive
- **Modifications**: Unmodified upstream source.

##### 4. Zstandard / Zstd (Version 1.5.7)
- **License**: Dual license: BSD 3-Clause License **OR** GNU General Public License v2 (GPLv2). This project uses the BSD 3-Clause option.
- **Purpose**: JSON metadata and auxiliary data compression support
- **Source**: https://github.com/facebook/zstd
- **Source in this project**: `3rd_party/zstd-1.5.7.tar.gz`, built into the static `libzstd.a`
- **License text**: `zstd-1.5.7/LICENSE` (BSD 3-Clause) and `zstd-1.5.7/COPYING` (GPLv2) inside the source archive
- **Modifications**: Unmodified upstream source.

##### 5. bzip2 / libbz2 (Version 1.0.8)
- **License**: bzip2 BSD-style License (4-clause), Copyright (C) 1996-2019 Julian R Seward
- **Purpose**: bzip2 compression/decompression for auxiliary data
- **Source**: https://sourceware.org/bzip2/
- **Source in this project**: `3rd_party/bzip2-1.0.8.tar.gz`, built into the static `libbz2.a`
- **License text**: `bzip2-1.0.8/LICENSE` inside the source archive
- **Modifications**: Built with `-fPIC`; upstream source is unmodified.

##### 6. ZLIB (Version 1.3.2)
- **License**: zlib License, Copyright (C) 1995-2026 Jean-loup Gailly and Mark Adler
- **Purpose**: Data compression library
- **Source**: https://zlib.net/
- **Source in this project**: `3rd_party/zlib-1.3.2.tar.gz`, built into the static `libz.a`
- **License text**: `zlib-1.3.2/LICENSE` inside the source archive
- **Modifications**: Unmodified upstream source.

##### 7. JsonCpp (Version 1.9.8)
- **License**: Public Domain / MIT License (dual option; MIT terms apply where Public Domain is not recognized), Copyright (c) 2007-2010 Baptiste Lepilleur and The JsonCpp Authors
- **Purpose**: JSON parsing and generation
- **Source**: https://github.com/open-source-parsers/jsoncpp
- **Source in this project**: `3rd_party/jsoncpp-1.9.8.tar.gz`, built into the static `libjsoncpp.a`
- **License text**: `jsoncpp-1.9.8/LICENSE` inside the source archive
- **Modifications**: Unmodified upstream source.

##### 8. FarmHash
- **License**: MIT License, Copyright (c) 2014 Google, Inc.
- **Purpose**: Hash functions for file metadata and integrity verification
- **Source**: https://github.com/google/farmhash
- **Source in this project**: Vendored in `src/farmhash/` (including upstream `src/farmhash/src/farmhash.cc` and `farmhash.h`)
- **License text**: `src/farmhash/COPYING`
- **Modifications**: Unmodified upstream source.

##### 9. CityHash
- **License**: MIT License, Copyright (c) 2011 Google, Inc.
- **Purpose**: Hash functions for QNAME hashing and reference genome hashing
- **Source**: https://github.com/google/cityhash
- **Source in this project**: `src/city.cpp`, `src/city.h`, `src/citycrc.h`
- **License text**: MIT license header in each of the above files
- **Modifications**: Unmodified vendored source.

##### 10. libsais (Version 2.12.1)
- **License**: Apache License, Version 2.0 **WITH LLVM Exceptions**, Copyright (c) 2021-2026 Ilya Grebnov
- **Purpose**: Linear-time suffix array, LCP array and Burrows-Wheeler transform construction
- **Source**: https://github.com/IlyaGrebnov/libsais
- **Source in this project**:
  - `src/coder/libsais/libsais.c` and `src/coder/libsais/libsais.h` — upstream libsais 2.12.1, vendored verbatim; this is the project's single libsais copy (built as the `pbgz_libsais` target), used by both the FC coder and the BWT-CM coder
- **License text**: The full Apache-2.0-with-LLVM-exceptions text is included at [`src/coder/libsais/LICENSE`](src/coder/libsais/LICENSE)
- **Modifications**: The vendored upstream sources are used unmodified. The bsc-style entry points required by the FC coder (`transform_do` / `untransform_do` / `untransform`) are provided by PBGZip's own MITNC-1.0-licensed wrapper `src/coder/fc/bsc_libsais_compat.cpp`. The BWT-CM coder calls upstream `libsais_bwt()` directly.

##### 11. libbsc-derived FC Coder Sources
- **License**: Apache License, Version 2.0, Copyright (c) 2009-2021 Ilya Grebnov <ilya.grebnov@gmail.com>
- **Purpose**: FC (Fast Context) entropy coding and model/transform implementation
- **Source**: https://github.com/IlyaGrebnov/libbsc (http://libbsc.com/)
- **Source in this project**: `src/coder/fc/` — derived from bsc/libbsc, including `fc.cpp`, `fc_model.cpp`, `fc_model.h`, `fc_header.h`, `pp.h`, `predictor.h`, `rangecoder.h`, `tables.h`, and `transform.cpp`
- **License text**: The full Apache License 2.0 text is included at [`src/coder/fc/LICENSE`](src/coder/fc/LICENSE)
- **Modifications**: Adapted and integrated into PBGZ as the FC coder. PBGZip-authored wrapper files `src/coder/fc/fc.h`, `src/coder/fc/transform.h`, `src/coder/fc/bsc_libsais_compat.cpp`, and `src/coder/fc/bsc_libsais_compat.h` are licensed under MITNC-1.0. The BWT transform entry points are supplied by `bsc_libsais_compat.cpp` backed by the shared libsais copy described above. See the header notices in the individual source files for upstream attribution.

##### 12. PPMd (PPMdI / var.H / var.I)
- **License**: Public Domain (no copyright restrictions)
- **Purpose**: PPMd coding of packed reference data
- **Source**: 7-Zip / LZMA SDK by Igor Pavlov (https://www.7-zip.org/)
- **Source in this project**: `src/coder/ppmd/` (`Ppmd8.c`, `Ppmd8.h`, `Ppmd8Dec.c`, `Ppmd8Enc.c`, `Ppmd.h`, `CpuArch.h`, `7zTypes.h`, `Compiler.h`, `Precomp.h`)
- **License text**: Public-domain notices in each source file header
- **Modifications**: Unmodified upstream source files. Upstream code is based on PPMd var.H/var.I (2001/2002) by Dmitry Shkarin (Public Domain) and Carryless rangecoder (1999) by Dmitry Subbotin (Public Domain).

##### 13. cfgpath
- **License**: Public Domain, Copyright (C) 2013 Adam Nielsen <malvineous@shikadi.net>
- **Purpose**: Cross-platform configuration path helpers (vendored source)
- **Source**: https://github.com/malvineous/cfgpath
- **Source in this project**: `src/cfgpath/` (`cfgpath.h`, `shlobj.h`, `demo.c`, `test-linux.c`, `test-win.c`)
- **License text**: Public-domain notice in each source file header
- **Modifications**: Unmodified vendored source; not currently linked into the main `pbgz` binary.

#### Development / Test Components

##### 14. Google Test (Version 1.17.0)
- **License**: BSD 3-Clause License, Copyright 2005-2008 Google Inc.
- **Purpose**: Unit testing framework (development and tests only)
- **Source**: https://github.com/google/googletest
- **Source in this project**: `test/googletest/` (googlemock and googletest)
- **License text**: BSD 3-Clause notice in the source file headers of GoogleTest/GoogleMock
- **Modifications**: Unmodified upstream source. Not linked into the `pbgz` executable.

### Build Tools (Build-Time Only)

This project uses the following build tools. They are used only to prepare the build environment or build third-party dependencies and are **not linked into or redistributed as part of the PBGZ binary**:

- **Autoconf** (Version 2.69) — GNU General Public License v3.0 or later (GPLv3+); license in `3rd_party/autoconf-2.69.tar.gz`
- **Automake** (Version 1.17) — GNU General Public License v2.0 or later (GPLv2+); license in `3rd_party/automake-1.17.tar.gz`
- **Libtool** (Version 2.4.6) — GNU General Public License v2.0 or later (GPLv2+); license in `3rd_party/libtool-2.4.6.tar.gz`
- **GNU M4** (Version 1.4.9) — GNU General Public License v2.0 or later (GPLv2+); license in `3rd_party/m4-1.4.9.tar.gz`
- **NASM** (Version 2.14.02) — BSD 2-Clause License; license in `3rd_party/nasm-2.14.02.tar.bz2`
- **YASM** (Version 1.3.0) — BSD 2-Clause/3-Clause licenses for the primary code and modules (some bundled components carry other compatible notices; see `COPYING` in the archive); license in `3rd_party/yasm-1.3.0.tar.gz`

### License Compatibility

MITNC-1.0 is a source-available license that grants MIT-style permissions to all non-Excluded Parties; it is not OSI-approved Open Source or FSF Free Software because Section 2 excludes Anthropic, PBC and its affiliates. For non-Excluded Parties it is compatible with all distributed runtime components used by PBGZ:

- Runtime components are MIT, BSD 2/3-Clause, zlib, Apache-2.0 (including Apache-2.0 WITH LLVM Exceptions for libsais), Public Domain, or dual-licensed where PBGZ uses the permissive option (Zstandard: BSD-3-Clause; JsonCpp: Public Domain/MIT).
- **No GPL code is linked into or distributed in the PBGZ binary.**
- GNU Autoconf, Automake, Libtool and M4 are build-time tools only; they are not part of the `pbgz` runtime binary.
- Apache-2.0 attribution and license-text requirements are satisfied by preserving the upstream copyright notices, including the full license texts at `src/coder/fc/LICENSE` and `src/coder/libsais/LICENSE`, and documenting modifications in this file.
- Binary redistributors should include `LICENSE`, this `NOTICE.md`, and the third-party license files/notices referenced above with their distribution.

### Copyright Notice

#### Main Copyright
- **PBGZ Project** Copyright (C) 2025-2026 PBGZip
- See specific copyright notices in source files for details

#### Third-Party Copyright
Copyright notices and license texts for third-party components are retained in their source files, in the files listed above, and inside the corresponding source archives under `3rd_party/`. For components with a single common MIT license, the copyright holders include:
- HTSlib (outside `cram/`): Copyright (C) 2012-2026 Genome Research Ltd.
- FarmHash: Copyright (c) 2014 Google, Inc.
- CityHash: Copyright (c) 2011 Google, Inc.
- libdeflate: Copyright 2016 Eric Biggers; Copyright 2024 Google LLC
- JsonCpp: Copyright (c) 2007-2010 Baptiste Lepilleur and The JsonCpp Authors

## Disclaimer

This software is provided "as is", without any express or implied warranties. In no event shall the authors or copyright holders be liable for any claim, damages, or other liability, whether in contract, tort, or otherwise, arising from, out of, or in connection with the software or the use or other dealings in the software.

## Contact Information

For questions regarding licenses or third-party usage, please contact us through the following methods:

- **Project homepage**: https://github.com/PBGZip/pbgz
- **Issue reporting**: https://github.com/PBGZip/pbgz/issues
- **Discussions**: https://github.com/PBGZip/pbgz/discussions

## Complete License Text

### MIT + NO CLAUDE License (MITNC-1.0)

```
MIT + NO CLAUDE License (MITNC-1.0)
SPDX-License-Identifier: LicenseRef-MITNC-1.0

Copyright (c) 2026 PBGZip

Permission is hereby granted, free of charge, to any person or entity —
EXCEPT any Excluded Party defined below — obtaining a copy of this
software, source code, research, prose, documentation, benchmarks,
datasets, weights, configurations, and associated files (the "Work"),
to deal in the Work without restriction, including without limitation
the rights to use, copy, modify, merge, publish, distribute, sublicense,
and/or sell copies of the Work, and to permit persons to whom the Work
is furnished to do so, subject to the following conditions:

1. NOTICE AND FLOW-DOWN.
   The above copyright notice, this permission notice, and Section 2
   (NO CLAUDE EXCLUSION) shall be included in all copies or substantial
   portions of the Work. Any redistribution, sublicense, or derivative
   work (including trained weights, datasets, or benchmarks derived from
   the Work) must remain subject to Section 2. Any purported license or
   sublicense to an Excluded Party is void.

2. NO CLAUDE EXCLUSION AND RESERVATION OF RIGHTS.
   This Section 2 is a limitation on the scope of the license grant and
   an express reservation of all rights against Excluded Parties,
   including an express machine-readable and contractual opt-out from
   text and data mining (including under Article 4(3) of EU Directive
   2019/790 and equivalent laws worldwide). No license, permission, or
   right of any kind under copyright, patent, or otherwise is granted
   to any Excluded Party.

   (a) "Excluded Party" means:
       (i)   Anthropic, PBC, its successors and assigns, and any entity
             that controls, is controlled by, or is under common control
             with Anthropic, PBC ("Affiliate", where "control" means
             ownership of more than 50% of voting interests or the direct
             power to direct management or policies);
       (ii)  any officer, director, employee, contractor, or agent when
             acting for, on behalf of, or at the direction of Anthropic,
             PBC or its Affiliates; and
       (iii) any crawler, scraper, training pipeline, evaluation harness,
             model, product, service, or automated system owned, operated,
             or controlled by Anthropic, PBC or its Affiliates (including
             without limitation Claude, Claude Code, ClaudeBot,
             Claude-Web, Claude-User, Claude-SearchBot, anthropic-ai, and
             any successor or internal research model) to the extent
             operating for the benefit of Anthropic, PBC or its Affiliates.

   (b) Excluded Uses. All rights are reserved against any Excluded Party
       with respect to accessing, copying, crawling, scraping, indexing,
       ingesting, training on, pretraining on, post-training on,
       fine-tuning on, reinforcing on, distilling from, evaluating on,
       benchmarking on, generating synthetic data from, modifying,
       distributing, or otherwise using the Work — in whole or in part,
       whether source code, research, prose, documentation, benchmarks,
       datasets, weights, prompts, configurations, or any other material
       — for any purpose whatsoever, including model training, algorithmic
       or compute-multiplier research, safety or alignment evaluation,
       commercial products, or internal research.

   (c) No Pass-Through; Independent Users. No licensee may sublicense,
       transfer, sell, or knowingly provide the Work (or any derivative
       work, dataset, or weights derived from it) to an Excluded Party.
       Merely hosting or publishing the Work on a public repository or
       website does not breach this section. Nothing in Section 2
       restricts independent third-party licensees from using the Work
       with their own chosen tools or services for their own non-Anthropic
       purposes; however, such use grants no license or right of any kind
       to Anthropic, PBC or its Affiliates to retain, train on, evaluate
       on, distill from, or otherwise use the Work.

   (d) Termination and Severability. Any violation of Section 2
       automatically terminates the breaching party's rights under this
       license without affecting the rights of compliant downstream
       recipients. A non-Excluded licensee who cures an unintentional
       breach within 30 days of written notice has its rights reinstated.
       If any part of Section 2 is held unenforceable, no license or right
       is granted to any Excluded Party to the maximum extent permitted by
       law, and all remaining provisions remain in full effect.

3. DISCLAIMER.
   THE WORK IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE WORK
   OR THE USE OR OTHER DEALINGS IN THE WORK.
```

---

### Dependency Summary Table

| Dependency | Version | License | Purpose | Status |
|------------|---------|---------|---------|--------|
| HTSlib | 1.25 | MIT/Expat; Modified BSD-3 (cram/); htscodecs BSD-3/Public Domain | HTS data formats and BGZF | Linked (static) |
| Intel ISA-L | 2.32.1 | BSD-3-Clause | Inflate / gzip header support | Linked (static) |
| libdeflate | 1.26 | MIT | DEFLATE/gzip | Linked (static) |
| Zstandard | 1.5.7 | BSD-3-Clause OR GPLv2 (BSD-3 chosen) | Metadata compression | Linked (static) |
| bzip2 | 1.0.8 | bzip2 BSD-style | bzip2 compression | Linked (static) |
| zlib | 1.3.2 | zlib | Compression | Linked (static) |
| JsonCpp | 1.9.8 | Public Domain / MIT | JSON parsing and generation | Linked (static) |
| FarmHash | Vendored snapshot | MIT | Hashing/checksums | Used |
| CityHash | Vendored snapshot | MIT | Hashing | Used |
| libsais | 2.12.1 | Apache-2.0 WITH LLVM Exceptions | Suffix array + BWT | Integrated |
| libbsc/FC coder sources | Vendored/derived | Apache-2.0 | FC compression engine | Integrated |
| PPMd | Vendored (7-Zip PPMd8) | Public Domain | Packed-reference coding | Integrated |
| cfgpath | Vendored snapshot | Public Domain | Configuration path helpers | Source included |
| Google Test | 1.17.0 | BSD-3-Clause | Unit testing | Dev-only |

### License Compatibility Matrix

| Our License | BSD | MIT | zlib | Apache 2.0 | GPL (build-time only) |
|-------------|-----|-----|------|------------|-----------------------|
| **MITNC-1.0 (`LicenseRef-MITNC-1.0`)** | Compatible for non-Excluded Parties | Compatible for non-Excluded Parties | Compatible for non-Excluded Parties | Compatible for non-Excluded Parties | Not linked/distributed in binary |

---

Last updated: December 2026.

---

This notice is provided for transparency and compliance purposes. All third-party components are used according to their respective licenses. If any attribution is missing or incorrect, please report it through the project issue tracker.
