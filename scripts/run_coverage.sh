#!/usr/bin/env bash
#
# Build and run the unit tests with gcov instrumentation, then report coverage.
#
# Usage:
#   scripts/run_coverage.sh [BASE_REF]
#
# BASE_REF defaults to HEAD, i.e. uncommitted changes are treated as "new".
# For a committed change set, pass the previous release/tag (e.g. HEAD~1).
#
# Environment:
#   BUILD_DIR      coverage build directory (default: build-cov)
#   JOBS           parallel build jobs (default: 8)
#   COVERAGE_MIN   minimum changed/new line coverage in percent (default: 80)
#
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BASE_REF=${1:-HEAD}
BUILD_DIR=${BUILD_DIR:-$ROOT/build-cov}
JOBS=${JOBS:-8}
COVERAGE_MIN=${COVERAGE_MIN:-80}
INFO_DIR=${INFO_DIR:-$BUILD_DIR/coverage}
RAW_INFO=$INFO_DIR/coverage.raw.info
SRC_INFO=$INFO_DIR/coverage.src.info

mkdir -p "$INFO_DIR"

echo "== configure coverage build =="
cmake -S "$ROOT" -B "$BUILD_DIR" \
    -DCMAKE_BUILD_TYPE=Debug \
    -DPBGZ_ENABLE_COVERAGE=ON >/dev/null

echo "== build unit tests =="
cmake --build "$BUILD_DIR" --target pbgz_test -j"$JOBS" >/dev/null

# Remove stale counters so a changed test binary cannot trigger gcov checksum errors.
find "$BUILD_DIR" -name '*.gcda' -delete

echo "== run unit tests =="
"$BUILD_DIR/test/pbgz_test" 2>&1 | tail -n 8

echo "== capture coverage =="
lcov --capture --directory "$BUILD_DIR" --output-file "$RAW_INFO" \
    --ignore-errors negative,mismatch,source,gcov --rc branch_coverage=0 \
    >/dev/null 2>&1
lcov --remove "$RAW_INFO" \
    '/usr/*' '*/3rd_party/*' '*/test/googletest/*' '*/test/testcase/*' \
    '*/test/pbgz_test_main.cpp' '*/build-cov/*' \
    --output-file "$SRC_INFO" --ignore-errors empty,unused --rc branch_coverage=0 \
    >/dev/null 2>&1

echo
echo "== whole src/ coverage =="
lcov --summary "$SRC_INFO" --rc branch_coverage=0 2>&1 | sed -n '/lines/p;/functions/p'

echo
echo "== changed/new line coverage (base: $BASE_REF) =="
python3 - "$ROOT" "$SRC_INFO" "$BASE_REF" "$COVERAGE_MIN" <<'PY'
import collections
import os
import re
import subprocess
import sys

root, info_path, base_ref, minimum = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
cov = collections.defaultdict(dict)
current = None
with open(info_path, encoding='utf-8', errors='replace') as handle:
    for line in handle:
        line = line.strip()
        if line.startswith('SF:'):
            current = line[3:]
        elif line.startswith('DA:') and current:
            number, count = line[3:].split(',', 1)
            cov[current][int(number)] = int(count)
        elif line == 'end_of_record':
            current = None

added = collections.defaultdict(set)
try:
    tracked = subprocess.check_output(
        ['git', '-C', root, 'diff', '--name-only', base_ref],
        text=True, stderr=subprocess.DEVNULL).splitlines()
except subprocess.CalledProcessError:
    tracked = []
for name in tracked:
    if not name.endswith(('.c', '.cc', '.cpp', '.h', '.hpp')):
        continue
    diff = subprocess.check_output(
        ['git', '-C', root, 'diff', '-U0', base_ref, '--', name], text=True)
    for match in re.finditer(r'^@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@', diff, re.M):
        start = int(match.group(1))
        count = int(match.group(2) or 1)
        added[name].update(range(start, start + count))

untracked = subprocess.check_output(
    ['git', '-C', root, 'ls-files', '--others', '--exclude-standard'],
    text=True).splitlines()
for name in untracked:
    if not name.endswith(('.c', '.cc', '.cpp', '.h', '.hpp')):
        continue
    path = os.path.join(root, name)
    if os.path.exists(path):
        with open(path, encoding='utf-8', errors='replace') as handle:
            added[name].update(range(1, sum(1 for _ in handle) + 1))

hit = total = 0
for name, lines in added.items():
    source = next((key for key in cov if key.endswith('/' + name)), None)
    if source is None:
        continue
    hit += sum(1 for line in lines if cov[source].get(line, 0) > 0)
    total += sum(1 for line in lines if line in cov[source])

if total == 0:
    print('No changed/new executable lines found for base', base_ref)
    sys.exit(0)

rate = hit * 100.0 / total
print('changed/new lines: %d/%d = %.2f%%' % (hit, total, rate))
if rate + 1e-9 < minimum:
    print('FAILED: changed/new coverage is below %.1f%%' % minimum)
    sys.exit(1)
print('OK: changed/new coverage meets the %.1f%% target' % minimum)
PY
