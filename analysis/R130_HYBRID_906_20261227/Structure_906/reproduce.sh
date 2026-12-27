#!/bin/sh
# Python 3.10+, standard library. Run from the extracted directory.
set -eu
cd "$(dirname "$0")"
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
cp ./*.py "$stage/"
mkdir -p "$stage/memory" "$stage/control"
cp memory/*.py memory/single_starts.csv "$stage/memory/"
cp control/two.py "$stage/control/"
(
 cd "$stage"
 for name in witness three all B; do python3 -B trajectories.py "$name"; done
 python3 -B measure.py > measurements.json
 python3 -B recover.py measurements.json 46 > recovered.json
 python3 -B protocol.py > protocol.json
 (cd memory; python3 -B check_memory.py > memory.json; python3 -B colors.py > colors.json)
 (cd control; python3 -B two.py --reference ../Hybrid_906.py > two_summary.json)
 python3 -B discovery.py > discovery.json
 python3 -B indicator.py > indicator.json
 python3 -B witness.py > counters.json
 python3 -B compare.py > compare.json
)
for f in *.json 46.csv memory/*.json control/*.json control/two_certificates.csv; do
  cmp "$f" "$stage/$f"
done
echo "OK"
