#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
dest=$(realpath -m "$1")
target=$(realpath "$2")
mkdir "$dest"; cd "$dest"
python3.12 -m venv v
v/bin/python -m pip install -r "$src/versions.txt" > install.log 2>&1
curl -fsSL --retry 3 https://codeload.github.com/cgiovanetti/LINX/tar.gz/bfba07c77a5fcba1cc772d42f2d9e9be8a542df8 -o linx.tgz
echo 'e9d6fe35c4ccedca9cf76bca2d2a0c45d2036bd99e6bf6652591bc5800121b50  linx.tgz' | sha256sum -c -
tar -xzf linx.tgz
v/bin/python -B "$src/verify_linx.py" LINX-*
export PYTHONPATH="$dest/LINX-bfba07c77a5fcba1cc772d42f2d9e9be8a542df8" JAX_COMPILATION_CACHE_DIR="$dest/cache"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
v/bin/python -B -u "$src/at_minima.py" "$target" | tee "$target/direct_bbn.log"
