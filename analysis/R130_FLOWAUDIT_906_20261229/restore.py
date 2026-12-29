#!/usr/bin/env python3
"""Recover the audit package without writing over existing local changes."""
import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE / "FlowAudit_906"
ARCHIVE = HERE / "FlowAudit_906.zip"
TABLE = "FlowAudit_906/review/split_release/data/timestamps.csv"
PACKED = HERE / "archive/timestamps.csv.gz"
ZIP_SHA = "5ea8bb1e02cf8d96a4df4942b1ac58919c472214672a81737e81fef76ac832b1"
CSV_SHA = "4867ba59a767b38099d0cb74ace01850f7f1ec1d32837e40b87714f27e40e14b"
GZ_SHA = "3b8a6ca84b90e5505cd41815006ec4400e3b5aa08f5c61c39ba36d2017a1029b"


def digest(stream):
    h = sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        h.update(block)
    return h.hexdigest()


def check(path, expected):
    if path.is_symlink() or not path.is_file():
        raise SystemExit(f"Expected a regular file: {path}")
    with path.open("rb") as src:
        if digest(src) != expected:
            raise SystemExit(f"SHA-256 mismatch: {path}")


def install(src, dst, expected):
    if dst.exists() or dst.is_symlink():
        check(dst, expected)
    else:
        dst.hardlink_to(src)  # Atomic, fails if another process created dst.
    print(f"{expected}  {dst.relative_to(HERE)}", flush=True)


def join_parts(combined):
    with combined.open("wb") as out:
        for i in range(1, 5):
            part = HERE / "archive" / f"{ARCHIVE.name}.part{i:02d}"
            with part.open("rb") as src:
                shutil.copyfileobj(src, out)
    check(combined, ZIP_SHA)


def verify_zip(combined, csv):
    with ZipFile(combined) as z:
        names = z.namelist()
        if len(names) != 242 or len(set(names)) != 242 or TABLE not in names:
            raise SystemExit("Unexpected ZIP inventory")
        for name in names:
            with z.open(name) as src:
                check(csv if name == TABLE else HERE / name, digest(src))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table-only", action="store_true",
                        help="restore only timestamps.csv from the standalone gzip")
    args = parser.parse_args()
    with TemporaryDirectory(dir=HERE) as tmp:
        csv = Path(tmp) / "timestamps.csv"
        if args.table_only:
            check(PACKED, GZ_SHA)
            with gzip.open(PACKED, "rb") as source, csv.open("wb") as out:
                shutil.copyfileobj(source, out)
        else:
            combined = Path(tmp) / ARCHIVE.name
            join_parts(combined)
            with ZipFile(combined) as z, z.open(TABLE) as src, csv.open("wb") as out:
                shutil.copyfileobj(src, out)
            verify_zip(combined, csv)
            if PACKED.exists():
                check(PACKED, GZ_SHA)
                with gzip.open(PACKED, "rb") as src:
                    check(csv, digest(src))
            install(combined, ARCHIVE, ZIP_SHA)
        check(csv, CSV_SHA)
        install(csv, HERE / TABLE, CSV_SHA)
    if args.table_only:
        return
    for folder in (ROOT, ROOT / "review", ROOT / "review/split_release"):
        subprocess.run([sys.executable, "-B", str(ROOT / "check_manifest.py"),
                        "verify", str(folder)], check=True)
    print("OK: 242 files verified against the ZIP and three inventories")


if __name__ == "__main__":
    main()
