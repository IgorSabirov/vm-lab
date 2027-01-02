#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export JOBS=${JOBS:-3} REFINE_JOBS=${REFINE_JOBS:-2}
if [ -f SHA256SUMS.json ]; then python3 -B check_manifest.py verify .;fi
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
echo "536c1d41f6f57e3116914f0e7f88f404c25ac6bbdf9a677cf8baee34a7e663d7  Tail_906.zip" | sha256sum -c -
unzip -q Tail_906.zip -d "$dir"
tail="$dir/Tail_906"
if [ "${ORIGINAL:-0}" = 1 ]; then sh "$tail/run.sh"; else python3 -B "$tail/check.py"; fi
mkdir -p "$dir"/audit "$dir"/moments "$dir"/data
for sub in audit moments; do cp "$sub"/check.py "$dir/$sub"/;done
python3 -B "$dir/audit/check.py" "$tail"
python3 -B "$dir/moments/check.py" "$tail/Nu_906/transport"
for script in slice clock bands odd; do python3 -B "$script.py" "$tail" "$dir/data";done
for file in data/* audit/*.csv moments/*.csv;do cmp "$file" "$dir/$file";done
echo "All new CSV and NPZ files reproduced byte-for-byte."
