#!/usr/bin/env bash
# Execute in a clean copy of Recovery_906 with only the inputs from recovery.keep.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir results inputs/ring/results

# Historical source.log and repeat.log include timings. Emit this run's times
# and diagnostics to the Actions log and use the new Hybrid count below.
(
  python3 -B inputs/Hybrid_906.py | tee "$work/hybrid.log"
  cd inputs/ring
  python3 -B run.py 256 "$work/blocks.json"
  python3 -B eval_ring.py "$work/blocks.json" results
  python3 -B global_test.py results
  python3 -B polynomial.py
) & ring=$!
(cd geometry && python3 -B proof.py > ../runs/geometry.log) & geometry=$!
(
  python3 -B code/twins.py results > runs/twins.log
  python3 -B code/crosscheck.py results > runs/cross.log
) & twins=$!
python3 -B invariants/certify.py > invariants/minors.json
(
  cd energy
  python3 -B register.py > register.txt
  python3 -B probe.py > probe.txt
  python3 -B exact.py
)
python3 -B code/find.py results
python3 -B code/start.py results
g++ -O3 -std=c++17 -fopenmp code/scan.cpp -o "$work/scan"
for law in G S; do
  "$work/scan" results/starts.txt "results/$law.csv" "$law"
done
wait "$twins"
python3 -B code/check.py results > runs/check.log
python3 -B code/render.py
node code/ui_test.js > runs/ui.log
wait "$geometry"
wait "$ring"

# Reconstruct the original comparison ledger from fresh measurements.
python3 -B - "$work/hybrid.log" <<'PY'
import csv, json, re, sys
from pathlib import Path

def rows(name):
    with open(name, newline='') as f:
        return list(csv.DictReader(f))

hybrid = re.search(r'длины 1\.\.4: (\d+) прошли', Path(sys.argv[1]).read_text())
cert = json.loads(Path('invariants/minors.json').read_text())['certificates']
with open('comparison.csv', 'w', newline='') as f:
    write = csv.writer(f, lineterminator='\n').writerow
    write('claim_id reference method expected observed tolerance unit status'.split())
    def check(i, source, method, expected, observed, unit):
        assert observed == expected, (i, expected, observed)
        write([f'R{i}', source, method, expected, observed, 0, unit, 'OK'])
    check(1, 'inputs/Hybrid_906.py', 'source full run', 69904, int(hybrid[1]), 'words')
    check(2, 'inputs/ring/results/all.csv', 'source full run and diff', 3078,
          len(rows('inputs/ring/results/all.csv')), 'rays')
    check(3, 'results/trajectories.csv', 'crosscheck.py', 9220,
          len(rows('results/trajectories.csv')), 'quadruples')
    check(4, 'results/preimages.csv', 'crosscheck.py', 88, len(rows('results/preimages.csv')), 'words')
    tested, = {int(r['tested']) for r in rows('results/small.csv')}
    check(5, 'results/small.csv', 'combinatorics per sign', 46332, tested, 'pairs')
    check(6, 'results/independent.csv', 'dense.py comparison', 2340,
          sum(int(r['checks']) for r in rows('results/independent.csv') if r['status'] == 'OK'), 'integer fields')
    check(7, 'results/permutations.csv', 'permutation count', 40320,
          sum(int(r['count']) for r in rows('results/permutations.csv')), 'maps')
    check(8, 'results/entropy.csv', 'block order multiplicity equality', 22,
          sum(int(r['equal']) for r in rows('results/entropy.csv')), 'orders')
    for size, label, expected in [(1, 'one site', 14), (2, 'two sites', 239)]:
        rank, = {r['rank'] for r in cert if r['range'] == size}
        check(8 + size, 'invariants/minors.json', 'maximum rank ' + label, expected, rank, 'rank')
    # exact.py asserts the first return of the complete state.
    check(11, 'energy/period.csv', 'exact return time verified', 18,
          max(int(r['k']) for r in rows('energy/period.csv')), 'ticks')
    check(12, 'results/reverse_check.csv', 'return of masks and tags', 16,
          sum(int(r['returned']) for r in rows('results/reverse_check.csv')), 'trajectories')
PY
python3 -B check_manifest.py verify .
