#!/usr/bin/env bash
# Build the user's original 2015 source archive under WSL/Linux.
# Requires g++, make, patch, libgmp-dev. Does not install system packages.
set -euo pipefail
archive=$(realpath "${1:?Usage: bash benchmarks/build_sdpa_gmp.sh archive.tar.gz}")
root=$(cd "$(dirname "$0")/.." && pwd)
out="$root/tmp/sdpa-gmp"
mkdir -p "$out"
# Old makefiles do not quote paths containing spaces. Build on the Linux disk.
build=$(mktemp -d /tmp/sdpagmp-build.XXXXXX)
tar -xzf "$archive" -C "$build"
cd "$build/sdpa-gmp-7.1.3"
cp sdpa_struct.h sdpa_struct.h.original
# This release ignores print-format lines in param.sdpa. Change OUTPUT ONLY;
# leave the optimization algorithm and arithmetic precision control untouched.
python3 - <<'PY'
from pathlib import Path
p = Path('sdpa_struct.h')
s = p.read_text()
old = '#define P_FORMAT "%+18.12Fe"'
assert s.count(old) == 1, 'Unexpected source version; inspect before patching'
p.write_text(s.replace(old, '#define P_FORMAT "%+.200Fe"'))
PY
diff -u sdpa_struct.h.original sdpa_struct.h > "$out/output-precision.patch" || test "$?" = 1
# The 2015 release uses bool++, which modern C++17 rejects.
./configure CXXFLAGS='-O2 -std=gnu++11' > "$out/configure.log" 2>&1
# spooles/build is inside the new mktemp directory; its makefile recreates it.
make -j2 > "$out/build.log" 2>&1
cp sdpa_gmp "$out/sdpa_gmp"
{
    date -u
    uname -a
    g++ --version
    dpkg-query -W libgmp-dev
    sha256sum "$archive" "$out/sdpa_gmp"
    printf 'Build directory retained: %s\n' "$build"
    printf 'Only source change: P_FORMAT now prints 200 digits after decimal.\n'
} > "$out/build-info.txt"
cat "$out/build-info.txt"
