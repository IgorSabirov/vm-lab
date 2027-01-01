#!/bin/sh
set -eu
src=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
dst=${1:?Supply an unused output directory}
mkdir -- "$dst"
cp -R "$src"/*.py "$src"/*.cpp "$src"/freeze.sha256 "$src"/checks.sha256 "$src"/PREDICTION.md "$src"/CHECKS.md "$dst/"
mkdir "$dst/base"
cp "$src"/base/*.py "$src"/base/*.cpp "$src"/base/expected.csv "$dst/base/"
cd "$dst"
sha256sum -c freeze.sha256 checks.sha256
(cd base && python3 test.py reproduced >run.log && cmp reproduced/data.csv expected.csv)
python3 inputs.py series
python3 measure.py series results
python3 independent.py series results
python3 cone.py series results
python3 plot.py results
python3 verify.py results
rm series/drive series/plant
