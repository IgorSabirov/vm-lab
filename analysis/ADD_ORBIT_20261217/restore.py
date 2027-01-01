#!/usr/bin/env python3
"""Restore the original 184-file ADD_orbit experiment to a new directory."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

BASE = Path(__file__).resolve().parent
MANIFEST = "SHA256SUMS.json"
MANIFEST_SHA = "4bb5786318cf94573d3572c8a1be755b18664563abeebbb4be4984f788c395e5"
ARCHIVE_SHA = "870178b9b5e70871aa34b499c83cbd259794d4015f8a6c3128576de4ebbdae42"


def checked(data, digest, path):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return data


def restore(destination):
    dest = destination.resolve()
    if dest == BASE or BASE in dest.parents or dest.exists():
        raise ValueError("Select a new destination outside the source directory.")
    raw = checked((BASE / MANIFEST).read_bytes(), MANIFEST_SHA, MANIFEST)
    inventory = json.loads(raw)["files"]
    parts = (BASE / "parts.sha256").read_text(encoding="ascii").splitlines()
    chunks = []
    for index, row in enumerate(parts):
        digest, name = row.split()
        if name != f"packed/records.tar.xz.{index:03d}":
            raise ValueError(f"Unexpected part {name}")
        chunks.append(checked((BASE / name).read_bytes(), digest, name))
    archive = checked(b"".join(chunks), ARCHIVE_SHA, "records.tar.xz")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as scratch:
        root = Path(scratch) / "ADD_orbit"
        root.mkdir()
        (root / MANIFEST).write_bytes(raw)
        restored = set()

        def save(name, data):
            if name not in inventory or name in restored or Path(name).is_absolute() or ".." in Path(name).parts:
                raise ValueError(f"Unexpected path {name}")
            item = inventory[name]
            if len(data) != item["size"]:
                raise ValueError(f"Unexpected size for {name}")
            target = root / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(checked(data, item["sha256"], name))
            if name.endswith(".sh") or name == "check_manifest.py":
                target.chmod(0o755)
            restored.add(name)

        with tarfile.open(fileobj=io.BytesIO(archive), mode="r|xz") as stream:
            for member in stream:
                if not member.isfile() or member.name not in inventory:
                    raise ValueError(f"Unexpected member {member.name}")
                save(member.name, stream.extractfile(member).read())
        count = len(restored)
        for name in sorted(set(inventory) - restored):
            save(name, (BASE / name).read_bytes())
        subprocess.run([sys.executable, "-B", "check_manifest.py", "verify", "."], cwd=root, check=True)
        root.rename(dest)
    print(f"Restored {len(restored)+1} files, including {count} packed files, to {dest}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    restore(parser.parse_args().destination)
