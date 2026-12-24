#!/usr/bin/env bash
#
# Build a PBGZ-enabled samtools from a pristine samtools source tree.
#
# Supported samtools versions: 1.23.1, 1.24.1, 1.25.
# The matching patch directory is selected from the source tree's version.sh.
#
# Usage:
#   ./build-samtools-pbgz.sh /path/to/samtools-1.24.1
#
# The source tree should contain its bundled htslib/ directory. If it does not
# (some release tarballs ship samtools and htslib separately), point HTSLIB_SRC
# at the matching htslib source, or place htslib-<version>/ next to samtools/.
#
# Environment:
#   PBGZ_ROOT       samtools-adapter root (default: two levels above this script)
#   WORK            build directory (default: $PBGZ_ROOT/build-samtools-pbgz)
#   HTSLIB_SRC      matching htslib source tree (optional fallback)
#   JOBS            parallel make jobs (default: 8)
#   CONFIGURE_ARGS  extra arguments for ./configure (e.g. --without-curses)
#
set -euo pipefail

SAMTOOLS_SRC=${1:?usage: $0 /path/to/samtools-1.24.1}
THIS_DIR=$(cd "$(dirname "$0")" && pwd)
PBGZ_ROOT=${PBGZ_ROOT:-$(cd "$THIS_DIR/../.." && pwd)}
WORK=${WORK:-$PBGZ_ROOT/build-samtools-pbgz}

detect_samtools_version() {
  local src=$1 v=""
  if [ -f "$src/version.sh" ]; then
    v=$(sed -n 's/^[[:space:]]*VERSION=//p' "$src/version.sh" | head -n1 | tr -d '\r')
  fi
  if [ -z "$v" ] && [ -f "$src/version.sh" ]; then
    v=$(cd "$src" && bash version.sh 2>/dev/null | head -n1 | sed 's/-[0-9].*$//' | tr -d '\r')
  fi
  if [ -z "$v" ] && [ -f "$src/configure.ac" ]; then
    v=$(sed -n 's/.*AC_INIT(\[Samtools\], \[\([^]]*\)\].*/\1/p' "$src/configure.ac" | head -n1)
  fi
  printf '%s' "$v"
}

SAMTOOLS_VERSION=$(detect_samtools_version "$SAMTOOLS_SRC")
if [ -z "$SAMTOOLS_VERSION" ]; then
  echo "error: cannot determine samtools version from $SAMTOOLS_SRC/version.sh" >&2
  exit 1
fi
PATCH_DIR="$THIS_DIR/patches/$SAMTOOLS_VERSION"
if [ ! -d "$PATCH_DIR" ]; then
  echo "error: unsupported samtools version: $SAMTOOLS_VERSION" >&2
  echo "supported versions: $(find "$THIS_DIR/patches" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' 2>/dev/null | sort | tr '\n' ' ')" >&2
  exit 1
fi

echo "PBGZ root : $PBGZ_ROOT"
echo "samtools  : $SAMTOOLS_SRC"
echo "version   : $SAMTOOLS_VERSION"
echo "patches   : $PATCH_DIR"
echo "work dir  : $WORK"

# 1. Build/refresh the pbgz libraries used by htslib.
cmake -S "$PBGZ_ROOT" -B "$PBGZ_ROOT/build-lib-check" -DCMAKE_BUILD_TYPE=Release
cmake --build "$PBGZ_ROOT/build-lib-check" --target pbgz pbgz_api pbgz_hts -j"${JOBS:-8}"

# 2. Copy the pristine samtools source (without previous build artifacts or
#    configure results) into the work directory.
rm -rf "$WORK"
mkdir -p "$WORK"

RSYNC_EXCLUDES=(
  --exclude='*.o' --exclude='*.a'
  --exclude='samtools' --exclude='htsfile' --exclude='bgzip'
  --exclude='tabix' --exclude='annot-tsv'
  # Never reuse a configure result from the source checkout.
  --exclude='config.mk' --exclude='config.h'
  --exclude='htslib/config.mk' --exclude='htslib/config.h'
  --exclude='htslib/config_vars.h' --exclude='htslib/version.h'
)

if command -v rsync >/dev/null 2>&1; then
  rsync -a "${RSYNC_EXCLUDES[@]}" "$SAMTOOLS_SRC"/ "$WORK"/
else
  # Fallback for minimal environments without rsync.
  cp -a "$SAMTOOLS_SRC"/. "$WORK"/
  rm -f "$WORK"/config.mk "$WORK"/config.h \
        "$WORK"/htslib/config.mk "$WORK"/htslib/config.h \
        "$WORK"/htslib/config_vars.h "$WORK"/htslib/version.h \
        "$WORK"/samtools "$WORK"/htsfile "$WORK"/bgzip \
        "$WORK"/tabix "$WORK"/annot-tsv
  find "$WORK" -name '*.o' -delete
  find "$WORK" -name '*.a' -delete
fi

# 2b. Some release tarballs ship samtools and htslib separately. If the copied
#     tree has no htslib/, use HTSLIB_SRC or a sibling htslib-<version>.
if [ ! -d "$WORK/htslib" ]; then
  if [ -n "${HTSLIB_SRC:-}" ] && [ -d "${HTSLIB_SRC:-}" ]; then
    cp -a "$HTSLIB_SRC" "$WORK/htslib"
  else
    for cand in "$SAMTOOLS_SRC/../htslib-$SAMTOOLS_VERSION" "$SAMTOOLS_SRC/../htslib"; do
      if [ -d "$cand" ]; then
        cp -a "$cand" "$WORK/htslib"
        break
      fi
    done
  fi
fi
if [ ! -d "$WORK/htslib" ]; then
  echo "error: bundled htslib/ not found." >&2
  echo "       set HTSLIB_SRC to the matching htslib source, or place htslib-$SAMTOOLS_VERSION next to samtools." >&2
  exit 1
fi

# 3. Generate config.mk/config.h for the bundled htslib. This is required even
#    for a pristine download: the Makefile's built-in fallback assumes a
#    separate htslib-<version> directory.
cd "$WORK"
# shellcheck disable=SC2086
./configure --with-htslib=htslib ${CONFIGURE_ARGS:-}

# 3b. Reconfigure the bundled htslib with libdeflate for faster BGZF I/O.
#     The samtools configure above only passes its own options to htslib.
if [ -x htslib/configure ]; then
  ( cd htslib && ./configure --with-libdeflate \
      CPPFLAGS="-I$PBGZ_ROOT/3rd_party/release/bzip2/include \
                -I$PBGZ_ROOT/3rd_party/release/libdeflate/include" \
      LDFLAGS="-L$PBGZ_ROOT/3rd_party/release/bzip2/lib \
               -L$PBGZ_ROOT/3rd_party/release/libdeflate/lib" )
fi

# 4. Apply the pbgz patches selected for this samtools version.
patch -p1 < "$PATCH_DIR/htslib-pbgz.patch"
patch -p1 < "$PATCH_DIR/samtools-pbgz.patch"
cp "$THIS_DIR/pbgz_glue.c" "$THIS_DIR/pbgz_glue.h" htslib/

# 5. Build patched htslib and samtools. Some build hosts lack system -dev
#    packages (notably bzlib.h); use the bundled bzip2 headers in that case.
PBGZ_3RD_INCLUDES="-I$PBGZ_ROOT/3rd_party/release/bzip2/include -I$PBGZ_ROOT/3rd_party/release/libdeflate/include"

make -C htslib lib-static -j"${JOBS:-8}" \
  CPPFLAGS="-I$PBGZ_ROOT/include $PBGZ_3RD_INCLUDES"

make samtools -j"${JOBS:-8}" \
  CPPFLAGS="-I$PBGZ_ROOT/include $PBGZ_3RD_INCLUDES" \
  HTSLIB_LIB="-Wl,--start-group htslib/libhts.a \
    $PBGZ_ROOT/build-lib-check/src/libpbgz_hts.a \
    $PBGZ_ROOT/build-lib-check/src/libpbgz_api.a \
    $PBGZ_ROOT/build-lib-check/src/libpbgz_core.a \
    $PBGZ_ROOT/build-lib-check/src/coder/libpbgz_coder.a \
    $PBGZ_ROOT/build-lib-check/src/coder/ppmd/libpbgz_coder_ppmd.a \
    $PBGZ_ROOT/build-lib-check/src/coder/fc/libpbgz_coder_fc.a \
    $PBGZ_ROOT/build-lib-check/src/coder/libsais/libpbgz_libsais.a \
    -Wl,--end-group" \
  ALL_LIBS="$PBGZ_ROOT/3rd_party/release/jsoncpp/lib/libjsoncpp.a \
    $PBGZ_ROOT/3rd_party/release/zstd/lib/libzstd.a \
    $PBGZ_ROOT/3rd_party/release/intel/isa-l/lib/libisal.a \
    $PBGZ_ROOT/3rd_party/release/libdeflate/lib/libdeflate.a \
    $PBGZ_ROOT/3rd_party/release/bzip2/lib/libbz2.a \
    $PBGZ_ROOT/3rd_party/release/zlib/lib/libz.a \
    -lcurl -lcrypto -llzma -ldeflate -lstdc++"

echo
echo "Built: $WORK/samtools"
echo "Try:   $WORK/samtools view file.pbgz"
