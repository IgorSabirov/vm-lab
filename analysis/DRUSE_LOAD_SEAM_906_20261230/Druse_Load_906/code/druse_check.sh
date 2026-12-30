#!/bin/bash
set -eu
printf '%s\n' '3m011_p_090 frames' '3m011_m_090 normal' '3m111_m_090 normal' '3m011_p_000 normal' '3m011_p_h090 normal' '3m011_p_a142 normal' '3m011_p_a215 normal' '3m111_p_a215 normal' |xargs -P "${JOBS:-3}" -n2 python3 code/secondary.py
