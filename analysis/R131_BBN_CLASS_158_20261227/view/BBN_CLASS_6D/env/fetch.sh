#!/bin/bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$1"
cd "$1"
fetch() {
    if [[ ! -s "$1" ]]; then
       curl --fail --location --show-error --silent --retry 3 --output "$1.part" "$2"
       mv "$1.part" "$1"
    fi
}
fetch planck.zip https://codeload.github.com/heatherprince/planck-lite-py/zip/2c0d0f67e59ce781654cf62dd7fb10757b0e60be
fetch act.zip https://codeload.github.com/ACTCollaboration/pyactlike/zip/1cac8c5d047bc2cad991890f2ebf1d8e3fb483b3
fetch lowe.zip https://github.com/CobayaSampler/planck_native_data/releases/download/v1/planck_2018_lowE.zip
sha256sum -c "$HERE/archives.sha256"
for file in planck.zip act.zip lowe.zip; do unzip -oq "$file"; done
sha256sum -c "$HERE/data.sha256"
