#!/usr/bin/env python3
"""Recreate a package ZIP from the regenerated files and original ZIP metadata."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import zlib


def require(condition, message):
    if not condition:
        raise ValueError(message)


def repack(folder, destination):
    name = folder.name
    catalog = json.loads(Path(__file__).with_name("zip906.json").read_text())
    spec = catalog["packages"][name]
    manifest = "SHA256SUMS.json"
    data = (folder / manifest).read_bytes()
    require(sha256(data).hexdigest() == spec["manifest_sha256"], "Unexpected manifest")
    expected = json.loads(data)["files"]
    expected[manifest] = {"sha256": spec["manifest_sha256"], "size": len(data)}
    files = sorted(expected)
    paths = list(folder.rglob("*"))
    require(all(not p.is_symlink() and (p.is_dir() or p.is_file()) for p in paths),
            "Package contains a symlink or special file")
    require(sorted(p.relative_to(folder).as_posix() for p in paths if p.is_file()) == files,
            "Package file list differs from original")
    require(not destination.resolve().is_relative_to(folder.resolve()), "Use an external ZIP directory")
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / (name + ".zip")
    with ZipFile(target, "x") as output:
        for key, time in zip(files, spec["times_hhmmss"], strict=True):
            hms = [int(time[i:i+2]) for i in (0, 2, 4)]
            entry = ZipInfo(name + "/" + key, tuple(catalog["date"] + hms))
            entry.create_system = 3
            entry.external_attr = (0o100755 if key in spec["executable"] else 0o100644) << 16
            output.writestr(entry, (folder / key).read_bytes(), compress_type=ZIP_DEFLATED,
                            compresslevel=spec["deflate_level"])

    with ZipFile(target) as output:
        require(output.namelist() == [name + "/" + key for key in files], "ZIP member list differs")
        for key in files:
            data = output.read(name + "/" + key)
            require(data == (folder / key).read_bytes(), "ZIP readback failed: " + key)
            require(len(data) == expected[key]["size"] and
                    sha256(data).hexdigest() == expected[key]["sha256"], "Payload mismatch: " + key)
    digest = sha256(target.read_bytes()).hexdigest()
    exact = digest == spec["zip_sha256"]
    print(f"{target.name}: {len(files)} files verified, zlib {zlib.ZLIB_RUNTIME_VERSION}")
    print(f"SHA-256 {digest}, original {spec['zip_sha256']}, byte-identical ZIP: {exact}")
    if not exact:
        print("Container differs. Every unpacked file matches the original SHA-256.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python3 repack906.py PACKAGE_DIRECTORY OUTPUT_DIRECTORY")
    repack(Path(sys.argv[1]), Path(sys.argv[2]))
