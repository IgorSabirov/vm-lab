#!/usr/bin/env bash
set -euo pipefail
mode="${1:-analyze}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
if [[ -n "${VIRTUAL_ENV:-}" ]]; then
    export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:$(python3 -c 'import sysconfig;print(sysconfig.get_paths()["purelib"])')/lammps:${LD_LIBRARY_PATH:-}"
fi
mkdir -p logs data/{states,tables,echo,half,newbath}
case "$mode" in
    simulate)
        bash main.sh
        python3 code/nextgen.py
        python3 code/half.py >logs/half.log
        python3 code/pulsecheck.py >logs/pulse.log
        python3 code/reverse.py >logs/reverse.log
        python3 code/exact.py >logs/exact.log
        ;;
    analyze) ;;
    *) echo 'Use analyze or simulate'; exit 2 ;;
esac
python3 code/grains.py
python3 code/measure.py
python3 code/derive.py
python3 code/descent.py
python3 code/sites.py
python3 code/seam.py
python3 code/seam.py rot shuffle
python3 code/relief.py
python3 code/echo_read.py
python3 code/carrier.py
if [[ "$mode" == simulate ]]; then
    python3 code/newbath.py >logs/newbath.log
else
    PYTHONPATH="$PWD/code:${PYTHONPATH:-}" python3 - <<'PY'
from half import *
write('half.csv',[check(p.stem) for p in sorted(dest.glob('*.npz'))])
PY
    python3 code/newbath.py analyze
    python3 code/pulsecheck.py analyze
fi
python3 code/emerge.py
python3 code/frames.py
python3 code/points.py
python3 code/build.py
