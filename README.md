# PBGZ

[English](README.md) | [中文](README.zh-CN.md)

- Can be understood as: A highly competitive, high-speed, high-compression-ratio compression (Zip) tool for large-scale Genomic data or large general-purpose data, jointly launched by researchers from Phytium and BIG.
- Can also be understood as: A compression (Zip) tool supporting PB-level Genomic data or large general-purpose data.

# Advantages of PBGZ

- **Extreme compression ratio**: Up to 8 times that of gzip
- **Extreme compression/decompression speed**: Up to 13 times that of gzip  
- **Advanced algorithm**: Uses the FC high-efficiency compression algorithm from Phytium ResearchLab, which ranked 2nd in the balanced category of the 2021 Global Compression Championship
- **Multi-platform support**: Efficiently runs on Intel/AMD x86_64 and Phytium ARMv8 architecture CPUs; supports Linux (Kylin, Ubuntu, etc.) and macOS operating systems
- **Multiple data support**: Specifically optimized for FASTQ, SAM and BAM genomic data, and also supports compression of arbitrary binary files
- **Completely free and open**: Source-available under the MIT + NO CLAUDE License (MITNC-1.0), granting MIT-style permissions to everyone except Anthropic, PBC and its affiliates

![alt text](images/gdcc2021.png)


| Metric/Feature                          | Platform  | GZip (.gz)    | Enancio (.ora)                               | Ours                             |
|----------------------------------------|----------|---------------|-----------------------------------------------|---------------------------------|
| **Compression Ratio**                 | NovaSeq   | 17.01%        | 2.7%                                          | 2.4%                            |
|                                        | T7        | 35.51%        | ---                                           | 17.03%                          |
| **Compression Speed**                 | NovaSeq   | 19.54MB/s     | 240MB/s (Whitepaper)                          | **265.84MB/s**                   |
|                                        | T7        | 12.87MB/s     | ---                                           | **144MB/s**                     |
| **Release package doesn't need dictionary data** |           | Yes           | No, release package must be paired with 600MB dictionary | Yes (directly uses user's fasta) |
| **Supports multiple species reference genomes** |           | ---           | No, currently limited by 600MB dictionary data in release package, difficult to support multiple species genomic data | Yes, can widely support all species |
| **Supported architectures**           |           | x86_64, ARMv8 | x86_64                                        | x86_64, ARMv8                    |
| **Decompression doesn't need reference genome** |           | Yes           | No, must rely on release package's bin data   | Yes                              |
| **Supports MD5 verification**         |           | No            | Yes                                           | Yes                              |
| **Supports direct merging of multiple compressed packages** |         | Yes           | No                                            | Yes                             |

## Supported Data and Subcommands

- **Input data**: FASTQ (plain or `.gz`), SAM (plain or `.gz`), BAM (BGZF or `.bam.gz`), and arbitrary binary files. Reference genomes are FASTA or `.gz` FASTA files. Reference indexes can be PBGZ `.ni` files or CRAM-style `.fai` (plus `.gzi` for BGZF-compressed FASTA) indexes.
- **Subcommands**:
  - `compress` – compress a file into a PBGZ archive
  - `decompress` – restore the original file (including decompression to gzip or BAM)
  - `index` – create a `.pbgzi` alignment index for a SAM/BAM PBGZ archive
  - `stats` – show per-series or per-block compression statistics
  - `sort` – sort a SAM/BAM file
  - `makeref` – build a reusable `.ni` reference index from a FASTA file

> **Index restrictions:** The `-i (index)` option of `compress` and the `-p (position)` option of `decompress` are only valid for SAM/BAM files/archives. The `index` command is only valid for SAM/BAM PBGZ archives. Using them with FASTQ or other non-SAM/BAM data returns a non-zero exit code and an error message without creating an output file.

## Installation Instructions

### System Requirements

- **Operating System**: Linux (Ubuntu, Kylin, etc.), macOS
- **Architecture**: x86_64 (Intel/AMD), ARMv8 (Phytium, etc.)
- **Compiler**: GCC 7.0+ or Clang 8.0+
- **CMake**: Version 3.10 or higher
- **Memory**: Recommended 4GB+ memory for compilation

### Dependency Libraries

PBGZ uses the following third-party libraries. Full attribution, license terms and source locations are documented in [NOTICE.md](NOTICE.md).

Built from the source archives under `3rd_party/`:

- **Intel ISA-L** (2.32.1, BSD-3-Clause): ISA-L inflate support
- **libdeflate** (1.26, MIT): high-performance DEFLATE compression/decompression
- **HTSlib** (1.25, MIT/Expat; bundled `cram/` and `htscodecs` components use BSD-3-Clause/Public Domain): genomic data processing and BGZF support
- **JsonCpp** (1.9.8, Public Domain / MIT): JSON parsing and generation
- **Zstandard** (1.5.7, BSD-3-Clause OR GPLv2; this project uses the BSD-3-Clause option): Zstandard compression support
- **bzip2** (1.0.8, bzip2 BSD-style license): bzip2 compression support
- **zlib** (1.3.2, zlib license): zlib compression support

Vendored in the source tree:

- **FarmHash** and **CityHash** (MIT): hashing and checksum support
- **libsais** (2.12.1, Apache-2.0 WITH LLVM Exceptions): suffix array and BWT construction
- **libbsc-derived FC coder sources** (Apache-2.0): FC compression engine
- **PPMd** (Public Domain): PPMd coding for packed references
- **cfgpath** (Public Domain): configuration path helpers
- **GoogleTest** (1.17.0, BSD-3-Clause, test-only): unit testing framework

### Quick Installation

#### 1. Clone Repository

```bash
git clone https://github.com/PBGZip/pbgz.git
cd pbgz
```

#### 2. Build Third-Party Dependencies

```bash
# First build all third-party dependencies
cd 3rd_party
./build.all.gcc.sh
cd ..
```

#### 3. Compile Main Program

```bash
# Compile Release version (recommended for production environment)
./build-release.sh

# Or compile Debug version (for development and debugging)
./build-debug.sh

# Optional: build a release with debug symbols
./build-release-profile.sh
```

#### 4. Verify Installation

```bash
# Check dependencies
./scripts/check_dependencies.sh

# Run tests (after a debug build; replace the build directory name as needed)
./build-x86_64-gcc-debug/test/pbgz_test
```

#### Optional: PGO Build (ARM64 Linux + GCC)

```bash
# Prepare training workloads and reference indexes
./pgo_prepare.sh --out /path/to/pgo \
    --pair reads.sam /path/to/ref.fa \
    --pair reads.bam /path/to/ref.fa

# Build with profile-guided optimization
./build-release.sh --pgo --pgo-data=/path/to/pgo
```

### Precompiled Version

If you don't want to compile from source, you can use a precompiled version:

```bash
# Download precompiled version
wget https://github.com/PBGZip/pbgz/releases/latest/download/pbgz-linux-x86_64.tar.gz

# Extract
tar -xzf pbgz-linux-x86_64.tar.gz

# Add to PATH
export PATH=$PWD/pbgz/bin:$PATH
```

## Usage Guide

### samtools Support and Usage

A patched samtools/htslib (1.23.1, 1.24.1, or 1.25) can read and write `.pbgz` directly. BAM input/output uses native BAM records and structured BAM columns on both sides; samtools does not convert BAM through SAM text.

#### Build patched samtools

Prepare the matching samtools source tree (with `htslib/`; if htslib is distributed separately, set `HTSLIB_SRC`):

```bash
cd /path/to/samtools-adapter
./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.24.1
```

The script reads the version from `version.sh`, selects `integration/htslib-pbgz/patches/<version>/`, copies the source to `build-samtools-pbgz/`, applies the htslib/samtools patches, and builds pbgz `pbgz_core`/`pbgz_api`/`pbgz_hts` plus the patched binary:

```text
build-samtools-pbgz/samtools
```

Useful environment variables:

```bash
WORK=/tmp/samtools-pbgz JOBS=16 \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.24.1

# If ncurses is unavailable
CONFIGURE_ARGS="--without-curses" \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.25
```

Bundled libdeflate is used for BGZF output in both `pbgz decompress -b` and the built htslib (`--with-libdeflate`). BGZF contents are unchanged; output size may differ slightly from zlib.

The examples below assume:

```bash
SAMTOOLS=/path/to/samtools-adapter/build-samtools-pbgz/samtools
```

#### Quick start

```bash
# BAM -> pbgz
$SAMTOOLS view -O pbgz -o out.pbgz in.bam

# Read pbgz
$SAMTOOLS view out.pbgz

# Check integrity
$SAMTOOLS quickcheck out.pbgz

# Build index and query regions
$SAMTOOLS index out.pbgz
$SAMTOOLS view out.pbgz chr1:1000-2000

# Statistics
$SAMTOOLS flagstat out.pbgz
$SAMTOOLS idxstats out.pbgz
```

#### Writing pbgz

```bash
# Default archive mode: highest ratio; BAM uses structured BAM columns
$SAMTOOLS view -O pbgz -o out.pbgz in.bam

# Fast mode: faster profile; BAM still uses structured BAM columns
$SAMTOOLS view -O pbgz,mode=fast -o fast.pbgz in.bam

# Compression level (1-9); note that samtools view -l is library filtering
$SAMTOOLS view -O pbgz,level=9 -o best.pbgz in.bam

# Sort / merge
$SAMTOOLS sort -O pbgz -o sorted.pbgz in.bam
$SAMTOOLS index sorted.pbgz
$SAMTOOLS merge -O pbgz -o merged.pbgz a.bam b.bam
$SAMTOOLS merge -O pbgz -o merged.pbgz a.pbgz b.pbgz

# Threads, reference, and index during compression
$SAMTOOLS view -@ 8 -O pbgz -o out.pbgz in.bam
$SAMTOOLS view -@ 8 -T ref.fa -O pbgz -o out.pbgz in.bam
$SAMTOOLS view -T ref.fa out.pbgz
$SAMTOOLS makeref ref.fa -o ref.fa.ni -@ 8   # build reusable reference index
$SAMTOOLS view --write-index -O pbgz -o out.pbgz in.bam
```

`-T ref.fa` is required when the pbgz archive uses reference-coded data and does not embed the reference; a readable sibling `<ref>.ni` is reused automatically when present. `-@ N` works for both reading and writing; for seekable inputs the pbgz reader restarts with N workers after the header is read. Thread changes after records have been consumed return `PBGZ_ERR_STATE`; non-seekable stdin stays single-threaded.

#### Reading, indexing, and regions

```bash
$SAMTOOLS view out.pbgz                  # SAM text
$SAMTOOLS view -b -o out.bam out.pbgz    # BAM
$SAMTOOLS view -H out.pbgz               # header only
$SAMTOOLS view -c out.pbgz               # count
$SAMTOOLS view -q 30 -f 2 out.pbgz       # filters
$SAMTOOLS view -L regions.bed out.pbgz   # BED filter
$SAMTOOLS view -M out.pbgz chr1:1-1000 chr1:5000-6000
$SAMTOOLS view --region-file regions.txt out.pbgz

$SAMTOOLS index out.pbgz
# Creates out.pbgz.pbgzi and out.pbgz.pbgzi.stats
$SAMTOOLS idxstats out.pbgz
```

Region queries locate candidate blocks through `.pbgzi`, decode those blocks, and filter records inside them. Multi-region `-M` seeks to the lowest region and filters/deduplicates the rest. `idxstats` reads the `.pbgzi.stats` sidecar; older indexes without it fall back to scanning.

#### Compression statistics

`pbgz stats` reads container metadata (no record decoding) and reports sizes, ratios, and coders by data series/field; the patched samtools exposes the same view as `pbgz-size`:

```bash
pbgz stats file.pbgz
pbgz stats file.pbgz -v          # expand by coder
pbgz stats file.pbgz -B          # per-block view
pbgz stats file.pbgz -o stats.txt

$SAMTOOLS pbgz-size out.pbgz
$SAMTOOLS pbgz-size -v out.pbgz
$SAMTOOLS pbgz-size -B out.pbgz
$SAMTOOLS pbgz-size -o stats.txt out.pbgz
```

Default output columns are `Content_ID`, `Uncomp.size`, `Comp.size`, `Ratio`, `Method`, `Data_series`, and `SAM_FIELD`, followed by package/block/record/file-size totals. Statistics require a seekable pbgz file (stdin is not supported). `samtools cram-size` remains CRAM-only and tells pbgz users to use `samtools pbgz-size`.

#### Other commands, pipes, and interoperability

```bash
$SAMTOOLS flagstat out.pbgz
$SAMTOOLS stats out.pbgz
$SAMTOOLS depth out.pbgz
$SAMTOOLS coverage out.pbgz
$SAMTOOLS mpileup out.pbgz
$SAMTOOLS fastq -0 reads.fq out.pbgz
$SAMTOOLS fasta -0 reads.fa out.pbgz
$SAMTOOLS bedcov regions.bed out.pbgz

# reheader: record-level rewrite; new header must keep all old reference names
$SAMTOOLS reheader new.header.sam in.pbgz > out.pbgz
$SAMTOOLS reheader -T ref.fa new.header.sam in.pbgz > out.pbgz

# cat: native byte-level concatenation; input headers must match (ignoring @PG/@CO)
$SAMTOOLS cat -o combined.pbgz a.pbgz b.pbgz

# stdin input and stdout/pipe output are streamed directly
$SAMTOOLS view -c - < in.pbgz
$SAMTOOLS view -O pbgz -o - in.bam > out.pbgz

# pbgz CLI interoperability
pbgz decompress out.pbgz -o roundtrip.sam
pbgz decompress out.pbgz -b -o roundtrip.bam
pbgz compress in.bam -o cli.pbgz
$SAMTOOLS view cli.pbgz
```

Important limits:

- pbgz input from stdin and output to stdout/pipes are streamed directly; only file-output archives with an embedded tail reference require seekable file input (reading those from a pipe returns an error).
- Input from stdin and output to stdout/pipes are streamed directly without temporary files; archives written to a regular file with an embedded reference store that reference at the tail and require seekable file input for decompression.
- `samtools reheader -i` is not supported for pbgz. `samtools cat` requires matching headers; use `samtools merge` otherwise.
- `samtools index` requires coordinate-sorted input. New files end with a fixed 32-byte End Frame, which `samtools quickcheck` validates for completeness; old dynamic-meta archives are not supported by quickcheck.
- Region queries seek at block granularity and still decode/filter inside the selected block(s).
- The patched samtools build hard-depends on libpbgz (no `--disable-pbgz` option).
- External-reference archives no longer require `-T` for header/metadata or flag-only commands: `quickcheck`, `view -H`, `idxstats` (including its index sidecar), and `flagstat` work without the FASTA; full record output (`view`, `mpileup`, `fastq`, etc.) still requires `-T ref.fa` because SEQ must be decoded.
- `samtools makeref [options] ref.fa` builds a reusable PBGZ `.ni` reference index (default `ref.fa.ni`; options `-o`, `-@`/`-t`, `-f`), equivalent to `pbgz makeref`.

### Basic Usage

PBGZ uses a subcommand design with five main operations: compression, decompression, index creation, SAM/BAM sorting, and reference index creation.

```bash
# View help
pbgz help                    # Display general help
pbgz help compress           # Display compression command help
pbgz help decompress         # Display decompression command help
pbgz help index              # Display index command help
pbgz help stats              # Display stats command help
pbgz help sort               # Display sort command help
pbgz help makeref            # Display makeref command help

# View version
pbgz version
```

#### Compress Files

```bash
# Basic compression
pbgz compress input.fastq -o output.pbgz

# Use reference genome (recommended for better compression ratio)
pbgz compress input.fastq -o output.pbgz -r reference.fa

# Reference-based SAM/BAM compression with creation of a .pbgzi index
pbgz compress input.sam -o input.sam.pbgz -r reference.fa -i
pbgz compress input.bam -o input.bam.pbgz -r reference.fa -m fast

# Reuse a reference index built by `pbgz makeref` (must still pass -r)
pbgz compress input.sam -o input.sam.pbgz -r reference.fa --ni reference.fa.ni

# Specify output directory
pbgz compress input.fastq -O /output/directory/

# Specify thread count and compression level
pbgz compress input.fastq -o output.pbgz -t 8 -l 6
```

Compression modes: `-m archive` (default) keeps the highest compression ratio; `-m fast` uses a faster profile, which is quicker but slightly larger. BAM input is encoded with structured BAM columns in both modes (without converting to SAM).

#### Decompress Files

```bash
# Basic decompression
pbgz decompress input.pbgz

# Specify output filename
pbgz decompress input.pbgz -o output.fastq

# Decompress to gzip format
pbgz decompress input.pbgz -z

# Decompress a SAM archive to BAM
pbgz decompress input.sam.pbgz -b -o output.bam

# Extract a SAM/BAM region (requires a .pbgzi index next to the archive)
pbgz decompress input.sam.pbgz -p chr1:1000-2000 -o region.sam

# Use reference genome (if needed)
pbgz decompress input.pbgz -r reference.fa --ni reference.fa.ni
```

Region extraction with `-p` is only available for SAM/BAM archives and requires the `.pbgzi` index (created by `compress -i` or `pbgz index`). For non-SAM/BAM archives, `-p` returns a non-zero exit code with:

```text
The -p (position) parameter is only valid for SAM/BAM files.
```

#### Create SAM/BAM Index

```bash
# Creates input.sam.pbgz.pbgzi
pbgz index input.sam.pbgz

# Specify output directory or file
pbgz index input.bam.pbgz -O /output
pbgz index input.bam.pbgz -o /path/custom.pbgzi
```

`pbgz index` and `compress -i` generate the same `.pbgzi` index format. The `index` command fails for FASTQ or other non-SAM/BAM archives with:

```text
The index command is only valid for SAM/BAM pbgz files.
```

For FASTQ compression with `-i`, or non-SAM/BAM input to `compress -i`, the command fails with:

```text
The -i (index) parameter is only valid for SAM/BAM files.
```

#### Reference Index (`makeref`)

`pbgz makeref` builds a reusable `.ni` reference index from a FASTA/FASTA.gz file. PBGZ also reads CRAM-style FASTA indexes: `.fai` and, for BGZF-compressed FASTA, `.gzi` (the `.gti` spelling is also accepted). PBGZ never creates an index implicitly, and `-N` does not replace `-r`; `-r` always selects the reference in use.

Index resolution rules:

- **No `-N` / `-X`**: look for `<reference>.ni` beside the reference first; if absent, look for `<reference>.fai`. For BGZF FASTA, a matching `<reference>.gzi` (or `.gti`) is also required.
- **`-N <path>`**: if the path is a valid NI file, use NI; otherwise treat it as an FAI file. For a BGZF reference, the GZI index is looked for beside the FAI file; a missing GZI index is an error.
- **`-X <dir>`**: search the specified directory, preferring `<dir>/<reference>.ni`, then `<dir>/<reference>.fai`. For BGZF FASTA, FAI and GZI must both exist in that directory; if only one is present, the command fails.
- **Demand loading**: for BAM/SAM decompression and `-n` compression, FAI/GZI indexes reserve a full-size squash buffer and fill 4 MB reference blocks on first use instead of reading the whole FASTA up front; blocks are never evicted, so random access reads each block at most once. NI and FAI produce identical archive bytes for the same mode.

```bash
# Build and use the native PBGZ reference index
pbgz makeref reference.fa -o reference.fa.ni
pbgz compress input.sam -o input.sam.pbgz -r reference.fa -N reference.fa.ni
pbgz decompress input.sam.pbgz -r reference.fa -N reference.fa.ni -o output.sam

# Use CRAM-style FAI/GZI indexes (samtools faidx creates .fai; BGZF also gets .gzi)
samtools faidx reference.fa
pbgz compress input.bam -o input.bam.pbgz -r reference.fa -N reference.fa.fai -n -t 16

# Keep indexes in a separate directory
pbgz decompress input.bam.pbgz -r reference.fa -X /path/to/indexes -b -o output.bam -t 16
```

For a BGZF-compressed reference such as `reference.fa.gz`, `samtools faidx reference.fa.gz` creates `reference.fa.gz.fai` and `reference.fa.gz.gzi`.

`-r` always specifies the reference in use. A mismatched or invalid `.ni` file warns and falls back to reading the FASTA; an explicitly selected FAI/GZI pair is validated and a missing required GZI index is an error. `makeref` uses a two-pass streaming implementation so large references do not need to be held entirely in memory.

#### Sort SAM/BAM Files

```bash
# Sort a SAM file
pbgz sort input.sam -o sorted.sam

# Write to an output directory (produces input.sort.sam)
pbgz sort input.sam -O /output

# Sort a BAM file (BAM input keeps BAM output by default)
pbgz sort input.bam -o sorted.bam
pbgz sort input.bam -O /output        # produces input.sort.bam

# Sort a SAM file and write BAM output
pbgz sort input.sam -b -o sorted.bam
```

### Command Line Parameters

#### Compression Parameters (compress)
- `-o, --outfile`: Specify output filename (`-` means output to pipe)
- `-O, --outdir`: Specify output directory
- `-r, --reference`: Specify reference genome file (FASTA/FASTA.gz, recommended for genomic data compression)
- `-N, --ni`: Use a prebuilt NI or FAI reference index; `-r` is still required. If omitted, a sibling `<reference>.ni` is used when present, otherwise `<reference>.fai` (plus GZI for BGZF)
- `-X, --index-dir`: Directory searched for reference indexes when `-N` is omitted: prefer `<dir>/<reference>.ni`, then `<dir>/<reference>.fai` (and GZI for BGZF)
- `-n, --refunpack`: Do not embed the compressed reference in the archive; the reference is needed at decompression
- `-t, --threads`: Specify thread count (1-1024, default is number of CPU cores)
- `-l, --level`: Compression level (1-9, 1 is fastest, 9 is best compression ratio, default 5)
- `-m, --mode`: Compression mode: `archive` (default, highest ratio) or `fast` (faster profile; both encode BAM as structured columns)
- `-e, --remove`: Delete original file after successful compression
- `-f, --force`: Force overwrite output file
- `-i, --index`: Create a `.pbgzi` index during compression (SAM/BAM only)
- `-s, --stat`: Show statistics
- `-v, --verbose`: Show codec selection per field and compression speed
- `-g, --loglevel`: Log level 1-6 (debug=1 ... off=6)
- `-G, --logfile`: Specify log file

#### Decompression Parameters (decompress)
- `-o, --outfile`: Specify output filename (`-` means output to pipe)
- `-O, --outdir`: Specify output directory
- `-r, --reference`: Specify reference genome file (some compressed files require this)
- `-N, --ni`: Use a prebuilt NI or FAI reference index; `-r` is still required. If omitted, a sibling `<reference>.ni` is used when present, otherwise `<reference>.fai` (plus GZI for BGZF)
- `-X, --index-dir`: Directory searched for reference indexes when `-N` is omitted: prefer `<dir>/<reference>.ni`, then `<dir>/<reference>.fai` (and GZI for BGZF)
- `-p, --position`: Specify genomic region (`chr1:1000-2000`, `chr1:1000`, `chr1:1000-`, or `chr1`); returns records whose reference span overlaps the interval, requires `.pbgzi` index (SAM/BAM archives only)
- `-z, --gz`: Decompress to gzip format
- `-b, --bam`: Decompress SAM archive to BAM format
- `-e, --remove`: Delete original archive after successful decompression
- `-t, --threads`: Specify thread count
- `-f, --force`: Force overwrite output file
- `-v, --verbose`: Show codec selection and statistics
- `-g, --loglevel`, `-G, --logfile`: Logging options

#### Index Parameters (index)
- `-o, --outfile`: Specify index output filename
- `-O, --outdir`: Specify output directory
- `-f, --force`: Force overwrite output file
- `-t, --threads`: Specify thread count
- `-v, --verbose`, `-g, --loglevel`, `-G, --logfile`: Output and logging options

#### Sort Parameters (sort)
- `-o, --outfile`: Specify output filename
- `-O, --outdir`: Specify output directory
- `-z, --gz`: Write gzip-compressed text output
- `-b, --bam`: Write BAM output (default for BAM input)
- `-f, --force`: Force overwrite output file
- `-t, --threads`: Specify thread count
- `-v, --verbose`, `-g, --loglevel`, `-G, --logfile`: Output and logging options

#### Reference Index Parameters (makeref)
- `-o, --outfile`: Specify output `.ni` filename
- `-O, --outdir`: Specify output directory
- `-f, --force`: Force overwrite output file
- `-t, --threads`: Specify thread count
- `-g, --loglevel`, `-G, --logfile`: Logging options

### Environment Variables

- `PBGZ_PROF`: set to `1` (or `on`) to run with the built-in pipeline profiler. It times the phases of
  the read → parallel compress → write pipeline — the reader, worker and writer threads, and the
  per-column cost inside the SAM/BAM actuator — with only a couple of clock reads per block, and prints a
  table of total time, call count and share of wall time to **stderr** when the run ends. When the
  variable is unset the timers are not read at all, so an unprofiled run is unaffected. The categories
  are documented in `src/profile_stats.h`.

```bash
PBGZ_PROF=1 pbgz compress sample.bam -r hg38.fa -o sample.pbgz -t 16 -l 9
```

- `PBGZ_PGO` / `PBGZ_PGO_DATA`: equivalent to `build-release.sh --pgo` / `--pgo-data=DIR` for PGO builds.

### Usage Examples

#### Example 1: Compress FASTQ Files


```bash
# Compress genomic sequencing data
pbgz compress sample_NovaSeq.fastq -o sample_NovaSeq.pbgz -r hg38.fa -l 9 -t 16
```

#### Example 2: Decompression

```bash
# Decompress and verify
pbgz decompress sample_NovaSeq.pbgz -o sample_NovaSeq.fastq -t 16
```

#### Example 3: SAM/BAM Compression, Indexing and Region Extraction

```bash
# Compress SAM with reference and generate sample.sam.pbgz.pbgzi
pbgz compress sample.sam -o sample.sam.pbgz -r hg38.fa -i -t 16

# Build or rebuild the index separately (same .pbgzi format)
pbgz index sample.sam.pbgz

# Extract a region (writes BAM if -b is given, otherwise SAM)
pbgz decompress sample.sam.pbgz -p chr20:1000000-2000000 -o region.sam -t 16
```

#### Example 4: Reference Index

```bash
# Native PBGZ NI index
pbgz makeref hg38.fa -o hg38.fa.ni -t 16
pbgz compress sample.bam -o sample.bam.pbgz -r hg38.fa --ni hg38.fa.ni -t 16

# CRAM-style FAI (or FAI+GZI for BGZF) index
samtools faidx hg38.fa
pbgz compress sample.bam -o sample.bam.pbgz -r hg38.fa -N hg38.fa.fai -n -t 16
pbgz decompress sample.bam.pbgz -r hg38.fa -X /path/to/indexes -b -o sample.out.bam -t 16
```

### Performance Optimization Tips

#### Compression Optimization

1. **Use reference genome**: For genomic data, using a reference genome can significantly improve compression ratio
2. **Choose appropriate compression level**:
   - Level 1-3: Fast speed, general compression ratio
   - Level 4-6: Balance speed and compression ratio (recommended)
   - Level 7-9: Highest compression ratio, slower speed
3. **Multi-threading**: Set appropriate thread count based on number of CPU cores
4. **Reuse reference index**: Use `pbgz makeref` once to create a `.ni` file and pass it with `--ni`, or reuse a FAI/GZI index (`samtools faidx`) with `-N` or `-X`
5. **Choose compression mode**: Use the default `-m archive` for best ratio, or `-m fast` for quicker compression (BAM uses structured columns in both)

#### Decompression Optimization

1. **Multi-threaded decompression**: Using multiple threads can significantly improve decompression speed
2. **Verification options**: MD5 verification is recommended in production environments
3. **Memory usage**: The decompression process will use some memory, so sufficient system memory is recommended

### Troubleshooting

#### Common Issues

1. **Missing dependencies**
   ```bash
   # Check dependencies
   ./scripts/check_dependencies.sh

   # Rebuild dependencies
   cd 3rd_party && ./build.all.gcc.sh
   ```

2. **Runtime errors**
   ```bash
   # Check library file path
   export LD_LIBRARY_PATH=/path/to/pbgz/3rd_party/release/lib:$LD_LIBRARY_PATH

   # Use log mode to view error messages
   pbgz compress input.txt -o output.pbgz -g 2
   ```


#### Debug Mode

Enable verbose output for problem diagnosis:

```bash
pbgz compress input.fastq -o output.pbgz -g 1
```

### Advanced Features

#### Streaming Compression

PBGZ supports true streaming compression and decompression for pipeline operations. New archives keep all
decode-global metadata in the base metadata and finish with a fixed end frame; neither input nor output needs
temporary staging files.

Reference packing follows the output type:

- **Pipe output (`-o -`)**: the reference is packed in the header (prefix) without zeroing unused bases, and
  the resulting archive can be decompressed from a pipe (`stdin`).
- **Regular file output**: the reference is packed at the tail after all data blocks, and unused reference
  bases are zeroed before packing for better compression. These archives require seekable regular-file input
  for decompression; attempting to decompress them from a pipe returns an error.

QUAL-prior blocks are written in stream order.

```bash
# Compress from a pipeline and write to a file
cat large_file.fastq | pbgz compress -o compressed.pbgz

# Stream compressed data through a pipeline
cat large_file.fastq | pbgz compress -o - | pbgz decompress -o - | grep "sequence"

# Decompress an archive arriving on stdin (archive must be produced with -o - when it packs a reference)
cat compressed.pbgz | pbgz decompress -o restored.fastq
```

Archives written by the 2.1 FASTQ-only format remain readable; older 2.2 archives produced before this layout
change are not supported and should be recompressed.

## Contributing Guide

Contributions are welcome. Please see [CONTRIBUTING.md](CONTRIBUTING.md) for details.

## License

This project is source-available under the MIT + NO CLAUDE License (MITNC-1.0, SPDX: `LicenseRef-MITNC-1.0`). See the [LICENSE](LICENSE) file for full terms, including Section 2 (NO CLAUDE EXCLUSION). The license template is from [the-shop/mitnc](https://github.com/the-shop/mitnc).
Third-party component attribution and license information are listed in [NOTICE.md](NOTICE.md).

## Acknowledgments

- Intel ISA-L library for compression algorithm optimization
- HTSlib library for genomic data processing
- libsais, libbsc/FC coder sources, FarmHash, CityHash, libdeflate, Zstandard, bzip2, zlib, JsonCpp, PPMd and other third-party components listed in [NOTICE.md](NOTICE.md)
- FC algorithm, which ranked 2nd in the balanced category of the 2021 Global Compression Championship

## Contact Us

- Project homepage: https://github.com/PBGZip/pbgz
- Issue reporting: https://github.com/PBGZip/pbgz/issues
- Email: wenjinyang2729@phytium.com.cn
