#!/usr/bin/env python3
"""Reassemble the original R131 packages. Requires only Python 3.8+."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
from urllib.request import urlopen
import zipfile

HERE = Path(__file__).resolve().parent
BASE = "https://raw.githubusercontent.com/IgorSabirov/vm-lab"
ROOT = "analysis/R131_BBN_CLASS_158_20261227"
REF = "research/r131-bbn-class-158-refit-20261227"
INDEX = "8319071d69e0322ae3d921d54b6b779d5926a79141bd83d3502a3dfda461ff99"


def check(data, sha, label, size=None):
    if (size is not None and size != len(data)) or hashlib.sha256(data).hexdigest() != sha:
        raise ValueError("Size or SHA-256 mismatch for " + label)
    return data


def read(name, args):
    src = HERE / name
    if src.is_file():
        return src.read_bytes()
    if not args.fetch:
        raise FileNotFoundError(f"Missing {src}. Use --fetch to download absent files.")
    with urlopen(f"{BASE}/{args.ref}/{ROOT}/{name}", timeout=120) as response:
        return response.read()


def unpack(path):
    prefix = path.stem + "/"
    with zipfile.ZipFile(path) as z:
        data = z.read(prefix + "SHA256SUMS.json")
        check(data, z.read("MANIFEST.sha256").decode().split()[0], prefix + "SHA256SUMS.json")
        files = json.loads(data)["files"]
        expected = {prefix + name for name in files} | {prefix + "SHA256SUMS.json", "MANIFEST.sha256"}
        if sorted(z.namelist()) != sorted(expected):
            raise ValueError("Unexpected ZIP members in " + path.name)
        for name, meta in files.items():
            rel = PurePosixPath(name)
            if rel.is_absolute() or ".." in rel.parts or "\\" in name or ":" in name:
                raise ValueError("Unsafe path " + name)
            check(z.read(prefix + name), meta["sha256"], name, meta["size"])
        # Each ZIP has its own top-level MANIFEST.sha256. Keep the originals in the ZIPs.
        z.extractall(path.parent, members=sorted(expected - {"MANIFEST.sha256"}))
        print(f"{path.name} verified, {len(files)} files checked and extracted plus SHA256SUMS.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="new directory for ZIP files and extracted packages")
    parser.add_argument("--fetch", action="store_true", help="download missing parts from GitHub")
    parser.add_argument("--ref", default=REF, help="Git commit or branch for --fetch")
    args = parser.parse_args()
    manifest = json.loads(check(read("archives.json", args), INDEX, "archives.json"))
    args.destination.mkdir(parents=True, exist_ok=False)
    for item in manifest["archives"]:
        dest = args.destination / item["name"]
        sha = hashlib.sha256()
        with dest.open("xb") as target:
            for part in item["parts"]:
                name = part["path"]
                data = check(read(name, args), part["sha256"], name, part["size"])
                target.write(data)
                sha.update(data)
        if dest.stat().st_size != item["size"] or sha.hexdigest() != item["sha256"]:
            raise ValueError("Archive mismatch for " + dest.name)
        print(sha.hexdigest(), dest.name)
        unpack(dest)


if __name__ == "__main__":
    main()
