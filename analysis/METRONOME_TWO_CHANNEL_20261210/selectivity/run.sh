#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
mkdir -p data
for stem in engine/dynamics lift packet; do
  g++ -O3 -std=c++17 -fPIC -shared "$stem.cpp" -o "$stem.so"
done
g++ -O3 -std=c++17 -fPIC -shared -DPULSE_MASK=4 packet.cpp -o translation.so
python experiment_gate.py
python context_phase.py
python check_packet.py
python single_channel.py
python accuracy.py
python figure.py
