# Changelog

This document records important changes to the PBGZ project.

## [2.3.0] - 2026-12-25

### Streaming and format
- New 2.3 stream format: decode-global metadata is written in the base metadata, blocks are sequential, and every package ends with a fixed 32-byte End Frame.
- True streaming stdin/stdout support for pbgz compression and decompression; file-output archives with a packed reference store it at the tail (and require seekable file input), while stdout/pipe archives pack it in the header.
- Updated samtools/htslib adapter to stream pbgz input/output directly without temporary staging files.
- `samtools quickcheck` now validates the new End Frame format only; legacy dynamic-meta archives are no longer accepted.
- Added lazy external-reference loading and partial-field BAM decoding for htslib readers.
- Added `samtools makeref` to build reusable `.ni` reference indexes from FASTA, matching `pbgz makeref`.
- Improved htslib/samtools writer performance by pre-training and publishing the QUAL prior before compression when the stream length is unknown, avoiding the mid-stream reader-thread training stall and early prior-less blocks.
- The htslib writer bridge now fills structured BAM column blocks directly from `bam1_t` records, removing the raw-BAM serialization/re-parse loop; malformed records fall back to the raw record stream.

## [2.2.0] - 2026-12-28

### Major Features
- Added comprehensive SAM and BAM compression support, including reference-based
  compression, structured column compression, BAM reading/writing, and the
  `-m archive|fast` compression mode (`archive` is the default highest-ratio
  path; `fast` uses the structured column path for BAM).
- Added SAM/BAM index creation through both `compress -i` and `pbgz index`
  (generates `.pbgzi` index files), plus region decompression with
  `decompress -p chr:start-end`.
- Added BAM output support for decompression (`decompress -b`).
- Added the `pbgz sort` subcommand for sorting SAM and BAM files; BAM input defaults to BAM output and `sort -b` writes BAM output for SAM input.
- Added the `pbgz makeref` subcommand for building reusable `.ni` reference
  indexes, and the `-N/--ni` option for explicitly reusing them during
  compression and decompression.
- Added `-v/--verbose` output for codec selection per field and compression
  speed, and `-s/--stat` statistics output.
- Added new codec selection and quality coding improvements (including the FCV2
  quality coder on supported paths) and improved compression efficiency for
  SAM/BAM files.
- Added ARM64 performance and build improvements, including optional
  profile-guided optimization (PGO) for ARM64 Linux with GCC.

### Index and parameter constraints
- `compress -i` now rejects FASTQ and other non-SAM/BAM inputs instead of only
  printing a warning and continuing. It exits with a non-zero status and prints
  `The -i (index) parameter is only valid for SAM/BAM files.` without creating
  an output archive or index.
- `pbgz index` now rejects FASTQ and other non-SAM/BAM PBGZ archives with a
  non-zero exit status and the message:
  `The index command is only valid for SAM/BAM pbgz files.`
- `decompress -p` now rejects non-SAM/BAM archives with a non-zero exit status
  and prints:
  `The -p (position) parameter is only valid for SAM/BAM files.`
  It produces no output file in that case.
- `decompress -p` requires the `.pbgzi` index alongside the archive and works for
  both SAM and BAM archives, including valid BAM header generation for region
  output.
- Updated `compress` and `decompress` FASTA/reference handling with explicit
  reference indexes: indexes are never created or picked up implicitly, and a
  mismatched or invalid `.ni` file warns and falls back to reading the FASTA.

### Performance and Memory Improvements
- Reimplemented `makeref` with a two-pass streaming algorithm that writes the
  `.ni` file directly instead of buffering the full squash in memory, greatly
  reducing peak memory usage on large references.
- Enabled reference metadata inspection without loading the entire `.ni`
  reference into memory; mapped reference blocks are loaded on demand.
- Demand reference loading now reserves a full-size squash buffer and fills
  4 MB blocks lazily on first use without eviction or mmap, so
  queryname-ordered/random-access SAM and BAM inputs read each reference block
  at most once while physical memory stays demand-loaded.
- Improved SAM/BAM chunking, column coding, and BAM structured-column/fallback
  handling.
- Fixed BAM archive SEQ and OPTION compression regressions:
  - aligned the SEQ layout and I/S split behavior with the SAM path;
  - restored FC/BWT coder selection and match-stream handling;
  - added per-tag value trials and RNEXT representation trials;
  - restored canonical BAM auxiliary tag types from canonical integer widths;
  - preserved compatibility with legacy varint `TAGS_SIDX` archives.

### Important Fixes
- Fixed `.pbgzi` index generation so `compress -i` and `pbgz index` produce
  identical indexes, with block-order streaming and deterministic sorting by
  block, chromosome, and reference position.
- Fixed `SamIndex::getSamBlockByRef()` out-of-bounds access when the lower bound
  equals `end()`, and added synchronization protection for index generation.
- Fixed region decompression and BAM/SAM index handling for auxiliary blocks and
  package-relative block offsets.
- Fixed decompression issues including buffer-size failures, QUAL frequency
  table integer overflow, and missing QUAL/quality bytes in BAM output.
- Fixed write-path error propagation so system call failures are reported
  instead of silently losing data.
- Fixed various SAM/BAM parsing, reference handling, and multi-threaded
  compression/decompression crash and corruption issues.
- Fixed release/debug hash consistency and several build warnings.

### Documentation and Compliance
- Updated README (English and Chinese), CONTRIBUTING, SECURITY, NOTICE, and
  CHANGELOG for the 2.2.0 CLI, index constraints, reference index workflow, and
  dependency versions.
- Completed third-party attribution and license details in NOTICE, including
  omitted components (Intel ISA-L, libbsc/FC coder sources, CityHash, PPMd,
  cfgpath) and corrected license information for HTSlib and other components.

### Reference Index Support and Packed-Reference Fixes
- Added CRAM-style reference index support for SAM/BAM compression and
  decompression: `.fai` indexes for FASTA references and `.fai` + `.gzi`
  (also accepting the `.gti` spelling) for BGZF-compressed FASTA references.
- Added the `-X/--index-dir` option to search a dedicated directory for
  reference indexes. Lookup prefers `ni`, then `fai`; BGZF references require
  both FAI and GZI and report an error when only one is present.
- `-N/--ni` now accepts either a native PBGZ `.ni` index or an FAI file. When
  `-N` is omitted, sibling lookup prefers `<reference>.ni`, then
  `<reference>.fai` (plus `.gzi` for BGZF).
- Added demand loading for FAI/GZI references: SAM/BAM decompression and `-n`
  compression read only the required reference ranges from plain or BGZF FASTA
  instead of loading the whole FASTA up front.
- Kept NI and FAI compressed archives byte-identical in both packed-reference
  and `-n` (unpacked-reference) modes, and ensured either archive can be
  decompressed with the other index type.
- Preserved reference bases used to regenerate derived `MD`/`NM` tags when
  packed-reference sanitization runs, fixing round-trip mismatches for records
  whose `MD`/`NM` tags are recomputed from the reference.
- Added FAI/GZI reference index unit tests and improved reference index
  diagnostics for missing or incomplete `FAI`/`GZI` pairs.

## [2.1.0] - 2026-01-26

### Major Features
- Support for secondary command functionality

### Important Fixes
- Fixed decompression failure issue in reference genome compression without packaging scenario
- Fixed abnormal exit issue after compression completion

## [2.0.0] - 2025-12-26

### Major Features
- Support for reference genome compression and decompression functionality
- Support for pipeline reading and writing functionality

### Architecture Refactoring
- Redesigned pbgz file format
- Optimized project structure, adjusted code to src directory

## [1.0.0] - 2025-09-26

### Major Features
- Initial version release
- Core compression engine based on FC high-efficiency compression algorithm
- Support for x86_64 and ARMv8 architectures
- Support for Linux and Mac OSX operating systems

### Core Advantages
- Extreme compression ratio: up to 8x that of gzip
- Extreme compression/decompression speed: up to 13x that of gzip
- Support for multi-species reference genomes
- Decompression does not require reference genome

---

*This document records important features and issue fixes of the project. For detailed changes, please refer to the git commit history.*
