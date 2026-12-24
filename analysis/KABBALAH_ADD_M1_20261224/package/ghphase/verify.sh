#!/bin/bash
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 phase_symbol_v1/check.py
bash M1_pair/reproduce.sh --check
