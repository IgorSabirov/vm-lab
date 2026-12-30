#!/bin/bash
set -eu
cd "$(dirname "$0")/.."
python3 -B inputs/Hybrid_906.py
bash inputs/ring/reproduce.sh
