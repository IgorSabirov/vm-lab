#!/usr/bin/env python3
"""Recreate one 906 archive from its checked-in tree and original ZIP timestamps."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent


def main():
    meta = json.loads((ROOT / "zip_times.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", choices=sorted(meta["packages"]))
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    source = ROOT / args.package
    spec = meta["packages"][args.package]
    manifest = "SHA256SUMS.json"
    files = json.loads((source / manifest).read_text(encoding="utf-8"))["files"]
    # Time entries follow bytewise lexical order of relative POSIX filenames.
    names = sorted([manifest, *files])
    if len(names) != len(spec["mm_ss"]):
        raise SystemExit("Inventory and timestamp counts differ")
    output = BytesIO()
    with ZipFile(output, "w") as archive:
        for name, stamp in zip(names, spec["mm_ss"]):
            path = source / name
            if not path.resolve().is_relative_to(source) or path.is_symlink():
                raise SystemExit(f"Invalid input path: {name}")
            payload = path.read_bytes()
            if name != manifest and sha256(payload).hexdigest() != files[name]["sha256"]:
                raise SystemExit(f"Input differs from manifest: {name}")
            when = (*meta["date_hour"], *map(int, stamp.split(":")))
            entry = ZipInfo(f"{args.package}/{name}", when)
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, payload, compress_type=ZIP_DEFLATED, compresslevel=9)
    data = output.getvalue()
    digest = sha256(data).hexdigest()
    if digest != spec["sha256"]:
        raise SystemExit(f"Archive mismatch for {args.package}: {digest}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_bytes(data)
    print(f"{digest}  {args.out}")


if __name__ == "__main__":
    main()
