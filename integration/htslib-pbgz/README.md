# PBGZ Integration Patches for htslib / samtools (1.23.1 / 1.24.1 / 1.25)

This directory connects `samtools-adapter`'s `pbgz_hts` bridge to htslib's format dispatch layer, so `samtools view/sort/flagstat/quickcheck/index` can read and write `.pbgz` directly.

See the main README for full usage instructions ([`README.md`](../../README.md); Chinese: [`README.zh-CN.md`](../../README.zh-CN.md)).

## Supported Versions and Patch Layout

`build-samtools-pbgz.sh` reads `version.sh` from the samtools source tree and selects the matching `patches/<version>/` directory:

```text
patches/1.23.1/htslib-pbgz.patch
patches/1.23.1/samtools-pbgz.patch
patches/1.24.1/htslib-pbgz.patch
patches/1.24.1/samtools-pbgz.patch
patches/1.25/htslib-pbgz.patch
patches/1.25/samtools-pbgz.patch
```

Supported versions:

```text
samtools 1.23.1
samtools 1.24.1
samtools 1.25
```

| File | Description |
|---|---|
| `patches/<version>/htslib-pbgz.patch` | htslib patch (`hts.h`/`sam.h`/`hts.c`/`sam.c`/Makefile/`hts_internal.h`) |
| `patches/<version>/samtools-pbgz.patch` | `sam_utils.c` suffix/index names, native concatenation in `bam_cat.c`, record-level rewrite in `bam_reheader.c`, index `idxstats` support in `bam_index.c`, new `samtools pbgz-size` in `pbgz_size.c`, and a pbgz redirect hint in `cram_size.c` |
| `pbgz_glue.c` | C glue layer inside htslib: `hFILE` callbacks + `sam_hdr_t`/`bam1_t` conversions (shared by all versions) |
| `pbgz_glue.h` | Glue layer declarations |

Patch paths are relative to the samtools source root (`patch -p1`). Patches for each version are generated against the corresponding source tree and are not intended to be portable across versions.

## Applying Patches Manually

Assume:

```bash
SAMTOOLS=/path/to/samtools-1.24.1
PBGZ=/home/huangmei/workspace/vscode/samtools-adapter
VERSION=1.24.1
```

```bash
cd "$SAMTOOLS"
patch -p1 < "$PBGZ/integration/htslib-pbgz/patches/$VERSION/htslib-pbgz.patch"
patch -p1 < "$PBGZ/integration/htslib-pbgz/patches/$VERSION/samtools-pbgz.patch"
cp "$PBGZ/integration/htslib-pbgz/pbgz_glue.c" htslib/
cp "$PBGZ/integration/htslib-pbgz/pbgz_glue.h" htslib/
```

## One-Command Build (Recommended)

Prepare the samtools source tree with its `htslib/` directory (or provide a matching `HTSLIB_SRC`). No prior `configure` is needed, and the original source tree is not modified:

```bash
cd /path/to/samtools-adapter
./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.24.1
```

The script will:

1. Read `version.sh` and select `patches/<version>`;
2. Build the `pbgz` / `pbgz_api` / `pbgz_hts` static libraries with CMake;
3. Copy the samtools source to `build-samtools-pbgz/` (override with `WORK=...`);
4. Run `./configure --with-htslib=htslib` in the new copy;
5. Apply the two patches for that version and copy `pbgz_glue.c/h`;
6. Reconfigure the bundled htslib with `--with-libdeflate`;
7. Build htslib and samtools, linking against the pbgz static libraries.

Output:

```text
build-samtools-pbgz/samtools
```

Available environment variables:

```bash
WORK=/tmp/samtools-pbgz JOBS=16 CONFIGURE_ARGS="--without-curses" \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.25

# When samtools and htslib are distributed separately:
HTSLIB_SRC=/path/to/htslib-1.25 \
  ./integration/htslib-pbgz/build-samtools-pbgz.sh /path/to/samtools-1.25
```

If the source tree does not contain `htslib/`, the script also looks for `htslib-<version>/` next to the samtools directory.

Dependencies: CMake, make, gcc/g++, patch; `rsync` is optional (falls back to `cp -a`); zlib, bzip2, lzma, curl, and OpenSSL development libraries; ncurses is optional.

## Manual Build

First build the pbgz libraries:

```bash
cd "$PBGZ"
cmake -S . -B build-lib-check -DCMAKE_BUILD_TYPE=Release
cmake --build build-lib-check --target pbgz pbgz_api pbgz_hts -j8
```

Then build htslib and samtools. The pbgz static libraries are C++, and `pbgz_core` and htslib reference each other's BGZF symbols, so linking requires `--start-group`:

```bash
cd "$SAMTOOLS"

make -C htslib lib-static -j8 \
  CPPFLAGS="-I$PBGZ/include -I$PBGZ/3rd_party/release/bzip2/include \
            -I$PBGZ/3rd_party/release/libdeflate/include"

make samtools -j8 \
  CPPFLAGS="-I$PBGZ/include -I$PBGZ/3rd_party/release/bzip2/include \
            -I$PBGZ/3rd_party/release/libdeflate/include" \
  HTSLIB_LIB="-Wl,--start-group htslib/libhts.a \
    $PBGZ/build-lib-check/src/libpbgz_hts.a \
    $PBGZ/build-lib-check/src/libpbgz_api.a \
    $PBGZ/build-lib-check/src/libpbgz_core.a \
    $PBGZ/build-lib-check/src/coder/libpbgz_coder.a \
    $PBGZ/build-lib-check/src/coder/ppmd/libpbgz_coder_ppmd.a \
    $PBGZ/build-lib-check/src/coder/fc/libpbgz_coder_fc.a \
    $PBGZ/build-lib-check/src/coder/libsais/libpbgz_libsais.a \
    -Wl,--end-group" \
  ALL_LIBS="$PBGZ/3rd_party/release/jsoncpp/lib/libjsoncpp.a \
    $PBGZ/3rd_party/release/zstd/lib/libzstd.a \
    $PBGZ/3rd_party/release/intel/isa-l/lib/libisal.a \
    $PBGZ/3rd_party/release/libdeflate/lib/libdeflate.a \
    $PBGZ/3rd_party/release/bzip2/lib/libbz2.a \
    $PBGZ/3rd_party/release/zlib/lib/libz.a \
    -lcurl -lcrypto -llzma -ldeflate -lstdc++"
```

## Verified Commands

```bash
# Read pbgz
samtools view out.pbgz
samtools flagstat out.pbgz
samtools quickcheck out.pbgz
samtools view -b out.pbgz -o out.bam

# Write pbgz
samtools view -O pbgz -o out.pbgz in.bam
samtools view -O pbgz,mode=fast -o fast.pbgz in.bam       # structured BAM columns
samtools sort -O pbgz -o sorted.pbgz in.bam
samtools view -@ 8 -1 -O pbgz -T ref.fa -o out.pbgz in.bam  # threads/level/reference

# Index + regions
samtools index out.pbgz            # creates out.pbgz.pbgzi + .pbgzi.stats
samtools idxstats out.pbgz         # reads .pbgzi.stats directly
samtools pbgz-size out.pbgz        # data-series compression stats (same as pbgz stats)
samtools makeref ref.fa            # creates ref.fa.ni (options: -o FILE, -@ N, -f)
samtools pbgz-size -B out.pbgz     # per-block view
samtools cat -o cat.pbgz a.pbgz b.pbgz  # requires matching headers
samtools reheader new.hdr.sam in.pbgz > out.pbgz  # record-level rewrite
samtools reheader -T ref.fa new.hdr.sam in.pbgz > out.pbgz
samtools view -O pbgz -o - in.bam > out.pbgz   # stdout/pipe output (streamed directly)
samtools view --write-index -O pbgz -o out.pbgz in.bam  # build index during compression
samtools view out.pbgz chr1:1000-2000

# pbgz CLI interoperability
pbgz decompress out.pbgz -b -o roundtrip.bam
samtools view $(pbgz compress x.bam -o cli.pbgz -r ref.fa)
```

## Current Limitations

- Both archive and `-O pbgz,mode=fast` are supported for reading and writing; BAM uses structured columns in both modes, and neither direction converts BAM to SAM text.
- `samtools cat` performs native byte-level concatenation of multiple pbgz inputs; all input headers must match (ignoring `@PG`/`@CO`, and `@SQ` order must match too), otherwise it errors and suggests `samtools merge`. The output header comes from the first file and no `@PG` line is added.
- `samtools reheader` uses **record-level re-encoding** for pbgz: output is archive mode, `-i` is unsupported, and the new header must contain all reference names from the old header (adding references is allowed). Use `-T ref.fa` when an external reference is required.
- Newly written pbgz files end with a fixed 32-byte End Frame, allowing `samtools quickcheck` to detect truncation. Older dynamic-meta archives are not accepted by quickcheck.
- Writing to stdout/pipes and reading from stdin are streamed directly without temporary files or seeking. File-output archives with an embedded reference store that reference at the tail and therefore require seekable file input for decompression.
- `-@` thread counts and `-T` reference paths are forwarded to pbgz options via deferred startup. Compression level uses `-O pbgz,level=N` (`samtools view -l` is library filtering, not compression level).
- `hts_set_thread_pool()` shared pools are mapped to pbgz internal thread counts (effective while the writer/reader has not started yet).
- `samtools view --write-index` is supported and generates `.pbgzi` on close.
- Single-region queries use **block-level seek** through `.pbgzi`; records are still filtered inside the block.
- `sam_itr_regions()` / `-M` multi-region iterators are supported: seek to the lowest `(tid,beg)` region, then filter/deduplicate subsequent regions.
- `samtools index` / `--write-index` write a `.pbgzi.stats` sidecar next to `.pbgzi` (mapped/unmapped counts per reference plus `*`), which `samtools idxstats` reads directly instead of scanning records. Older indexes without the sidecar fall back to scanning.
- `-T` is forwarded to pbgz reference loading (external reference, not embedded); a readable sibling `<reference>.ni` is reused automatically when present, and embedding/checksum behavior remains in the pbgz core.
- `samtools makeref [options] reference.fa` builds a reusable `.ni` reference index (default `reference.fa.ni`; options `-o FILE`, `-@`/`-t N`, `-f`), equivalent to `pbgz makeref`.
- pbgz input from stdin and output to stdout/pipes are streamed directly. Only file-output archives with an embedded tail reference require seekable file input; reading those from a pipe returns an error.
