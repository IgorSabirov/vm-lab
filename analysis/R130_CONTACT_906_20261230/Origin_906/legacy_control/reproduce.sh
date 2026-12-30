#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c PLAN.sha256
python3 -B compute.py
python3 -B score.py
