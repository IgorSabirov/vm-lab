#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c SHA256SUMS.txt
for d in Tau232 mirror/Lines666;do
    (cd "$d";python3 check_manifest.py verify .)
done
(cd xi/Xi_hole;sha256sum -c SHA256SUMS.txt --quiet)
cmp mirror/Mirror666.py mirror/Lines666/inputs/Mirror666.py
case "${1:---hashes}" in
  --hashes) echo 'PASS: hashes'; exit 0 ;;
  --all) ;;
  *) echo 'Use --all or --hashes' >&2;exit 2 ;;
esac
for d in Tau232 xi/{Xi_F,XiSnow,XiSeed,XiRead}; do
   echo "$d"
   bash "$d/reproduce.sh"
done
sha256sum --quiet -c SHA256SUMS.txt
python3 aggregate/check.py
echo 'PASS: all'
