#!/usr/bin/env bash
# Start in g3 and keep the sibling du directory.
set -eu -o pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 UCX_TLS=self HWLOC_COMPONENTS=-linux,stop HWLOC_SYNTHETIC="core:1 pu:1"
export PYTHONPATH="$PWD:$PWD/../du/code:${PYTHONPATH:-}"
if [[ -n "${VIRTUAL_ENV:-}" ]];then
 export LD_LIBRARY_PATH="$VIRTUAL_ENV/lib:$(python3 -c 'import sysconfig;print(sysconfig.get_paths()["purelib"])')/lammps:${LD_LIBRARY_PATH:-}"
fi
mode="${1:-verify}"
if [[ "$mode" == verify ]];then python3 verify.py;exit;fi
[[ "$mode" == analyze || "$mode" == simulate ]] || exit 2
mkdir -p cases growth data cold logs
python3 prep.py
(cd ancestor && python3 audit.py && python3 history.py)
if [[ "$mode" == simulate ]];then
 bash batch.sh >logs/break.log 2>&1
 (for i in 45 37 32 50 42 53;do for b in 1.35 1.85;do echo "$i $b raw 1";done;done
 for i in 45 37 32 50 42 53;do echo "$i 0.6 raw -1";done)|xargs -P 4 -n4 python3 fission.py >logs/break2.log 2>&1
 bash start.sh
 (for s in 1 -1;do for b in 0.6 1.1 1.6;do echo "42 $b sister $s";done;done)|xargs -P3 -n4 python3 fission.py >logs/sister.log 2>&1
 (for i in 53 45 37 32;do for a in 1.65 2.0;do for b in 0.2 0.7;do echo "$i 1 $a $b 0.23";done;done;done)|xargs -P3 -n5 python3 sharp.py >logs/sharp.log 2>&1
 bash extra.sh
 bash pure.sh
 python3 cold.py
 python3 third.py
 python3 sisters.py
 (for k in 0 1 2 3; do for t in raw-042-010-p raw-042-010-m raw-053-060-p raw-053-060-m raw-042-060-p raw-042-060-m;do echo "$t $k $k base";done;done
 for key in 10 11 12 13;do for t in sister-042-060-p sister-042-060-m raw-042-010-p raw-042-010-m;do echo "$t $key $key base";done;done
 for k in 0 1;do for s in p m;do echo "blank-$s $k $k base";done;done
 for s in p m;do for k in 0 2;do for mode in half weak warm mix;do echo "raw-042-010-$s ${mode}$k $k $mode";done;done;done)|xargs -P4 -n4 python3 third.py >logs/regrow.log 2>&1
 python3 timing.py raw-042-010-p 2
 python3 timing.py raw-042-010-m 2
 (cd rev && python3 protocol.py all --key 0 --folder packet && python3 controls_extract.py packet && python3 protocol.py all --key 2 --folder packet2 && python3 controls_extract.py packet2)
fi
python3 evaluation.py
python3 summarize.py
python3 paths.py
(
cd ancestor
python3 transmission.py
python3 persistence.py
python3 migration.py
if [[ "$mode" == simulate ]];then python3 fine.py; fi
python3 fine_eval.py
python3 slip.py
)
python3 verify.py
python3 report.py
