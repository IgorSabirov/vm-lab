#!/bin/sh
set -eu
dest="${1:?supply a NEW output directory}"
mkdir "$dest"
here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
python3 -B "$here/code/analyze.py" "$dest"
python3 -B "$here/code/test_matched.py" "$dest"
python3 -B "$here/code/b2_refine.py" "$dest"
