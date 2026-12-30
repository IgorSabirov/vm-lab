#!/usr/bin/env bash
# All pilot runs are independent of the production trajectories.
set -euo pipefail
mkdir -p trials
python3 code/pilot.py .28 .22 .50 90600 > trials/log0.28
python3 code/pilot.py .20 .16 .65 90600 > trials/log0.2
python3 code/pilot.py .34 .28 .35 90600 > trials/log0.34
python3 code/pilot.py .26 .32 .50 90600 > trials/log0.26
python3 code/pilot.py .20 .11 .65 90601 > trials/logb0.20
python3 code/pilot.py .22 .18 .75 90601 > trials/logb0.22
python3 code/pilot.py .21 .24 .75 90601 > trials/logb0.21
python3 code/fracpilot.py 0.4 0.5 > trials/frac0.4
python3 code/fracpilot.py 0.6 0.7 > trials/frac0.6
python3 code/fracpilot.py 0.8 0.9 > trials/frac0.8
python3 code/pull.py 1 1.2 > trials/pull1
python3 code/pull.py 1.4 1.6 > trials/pull1.4
python3 code/pull.py 1.8 2.0 > trials/pull1.8
python3 code/pull.py 2.4 3.0 > trials/pull2.4
