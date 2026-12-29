#!/usr/bin/env python3
"""Recover the original audit ZIP and timestamps, checking every file."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE / "FlowAudit_906"
ARCHIVE = HERE / "FlowAudit_906.zip"
TABLE = "FlowAudit_906/review/split_release/data/timestamps.csv"
ZIP_SHA = "5ea8bb1e02cf8d96a4df4942b1ac58919c472214672a81737e81fef76ac832b1"
CSV_SHA = "4867ba59a767b38099d0cb74ace01850f7f1ec1d32837e40b87714f27e40e14b"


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
    check(src, expected)
    if dst.exists() or dst.is_symlink():
        check(dst, expected)  # Never overwrite a local change.
    else:
        dst.hardlink_to(src)
    print(f"{expected}  {dst.relative_to(HERE)}", flush=True)


def main():
    with TemporaryDirectory(dir=HERE) as tmp:
        combined = Path(tmp) / ARCHIVE.name
        with combined.open("wb") as out:
            for i in range(1, 5):
                part = HERE / "archive" / f"{ARCHIVE.name}.part{i:02d}"
                with part.open("rb") as src:
                    shutil.copyfileobj(src, out)
        check(combined, ZIP_SHA)
        csv = Path(tmp) / "timestamps.csv"
        with ZipFile(combined) as z:
            names = z.namelist()
            if len(names) != 242 or len(set(names)) != 242:
                raise SystemExit("Unexpected ZIP inventory")
            with z.open(TABLE) as src, csv.open("wb") as out:
                shutil.copyfileobj(src, out)
            for name in names:
                if name != TABLE:
                    with z.open(name) as src:
                        check(HERE / name, digest(src))
        install(combined, ARCHIVE, ZIP_SHA)
        install(csv, HERE / TABLE, CSV_SHA)
    for folder in (ROOT, ROOT / "review", ROOT / "review/split_release"):
        subprocess.run([sys.executable, "-B", str(ROOT / "check_manifest.py"),
                        "verify", str(folder)], check=True)
    print("OK: 242 files verified against the ZIP and three inventories")


if __name__ == "__main__":
    main()
