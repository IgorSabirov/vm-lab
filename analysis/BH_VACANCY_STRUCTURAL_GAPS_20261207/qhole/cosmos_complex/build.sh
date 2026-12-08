#!/usr/bin/env bash
# Create fresh pinned upstream checkouts in the specified empty build directory.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
mkdir -p "${1:?supply a new build directory}"
cd "$1"
fetch() {
  local project=$1 revision=$2 target=$3
  git init -q "$target"
  git -C "$target" fetch -q --depth=1 "https://github.com/$project.git" "$revision"
  git -C "$target" checkout -q --detach FETCH_HEAD
  test "$(git -C "$target" rev-parse HEAD)" = "$revision"
}
fetch cmyoo/cosmos 79a9392505dff06700b7e95906e969e6add80d27 cosmos
git -C cosmos apply --check "$src/cosmos.patch"
git -C cosmos apply "$src/cosmos.patch"
cp "$src/q253_potential.hpp" "$src/q253_run.cpp" cosmos/source/
# Build both entry points on the same patched sources.
make -s -C cosmos/source -f makefile -j2 PROG=q253_run CFLAGS='-O2 -std=c++17 -fopenmp' q253_run
make -s -C cosmos/source -f makefile -j2 CFLAGS='-O2 -std=c++17 -fopenmp' cosmos
fetch GRTLCollaboration/ExoZvezda 6ef344caebe886642066765de59a84c8d1853512 exo
fetch GRTLCollaboration/GRChombo 37e659523830418b210acea1661dac0e00bb1b75 gr
fetch GRTLCollaboration/Chombo 8684f2e000106f1abadb72642e1d15351867f98f ch
includes=(-Iexo/Examples/BBSEqualMassFix -Iexo/Source/Matter -Iexo/Source/BosonStars)
while IFS= read -r dir; do includes+=("-I$dir"); done < <(find gr/Source ch/lib/src -type d | sort)
# Native donor matter kernels and SIMD lanes, no live AMR hierarchy required.
g++ -std=c++17 -O2 -msse4.2 -DCH_SPACEDIM=3 -DCH_LANG_CC -DCH_USE_DOUBLE_PRECISION \
  -DCH_NTIMER -DNDEBUG "${includes[@]}" -ffunction-sections -fdata-sections -Wl,--gc-sections \
  "$src/exo_check.cpp" ch/lib/src/BoxTools/IntVect.cpp -o exo_check
