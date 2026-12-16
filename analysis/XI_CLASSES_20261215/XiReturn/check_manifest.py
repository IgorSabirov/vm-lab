#!/usr/bin/env python3
"""Create or verify a complete SHA-256 inventory of a scientific audit."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import sys


MANIFEST = "SHA256SUMS.json"


def fail_walk(error):
    raise error


def fingerprint(path):
    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            size += len(block)
            digest.update(block)
    return {"size": size, "sha256": digest.hexdigest()}


def inventory(root):
    files = {}
    for directory, dirs, names in os.walk(root, onerror=fail_walk):
        for name in dirs + names:
            path = Path(directory) / name
            mode = path.lstat().st_mode
            if stat.S_ISDIR(mode):
                continue
            if not stat.S_ISREG(mode):
                raise ValueError(f"Expected a regular file or directory: {path}")
            key = path.relative_to(root).as_posix()
            if key != MANIFEST:
                files[key] = fingerprint(path)
    return files


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate manifest key: {key!r}")
        result[key] = value
    return result


def load_inventory(path):
    document = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
    if not isinstance(document, dict) or document.get("format") != "audit-sha256-v1":
        raise ValueError("Unsupported manifest format")
    expected = document.get("files")
    if not isinstance(expected, dict) or not expected:
        raise ValueError("Missing or empty file inventory")
    for key, item in expected.items():
        if (not isinstance(item, dict) or type(item.get("size")) is not int
                or item["size"] < 0 or not isinstance(item.get("sha256"), str)
                or not re.fullmatch(r"[0-9a-f]{64}", item["sha256"])):
            raise ValueError(f"Invalid file entry: {key!r}")
    return expected


def run(action, root):
    if not root.is_dir():
        raise ValueError(f"Missing package directory: {root}")
    path = root / MANIFEST
    if path.exists() and not stat.S_ISREG(path.lstat().st_mode):
        raise ValueError(f"Invalid manifest file: {path}")
    actual = inventory(root)
    if action == "create":
        if not actual:
            raise ValueError("Cannot seal an empty package")
        data = {"format": "audit-sha256-v1", "files": actual}
        payload = json.dumps(data, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
        # Exclusive creation preserves the previous audit if called again.
        with path.open("x", encoding="utf-8", newline="\n") as output:
            output.write(payload)
    else:
        expected = load_inventory(path)
        differences = []
        for key in sorted(expected.keys() | actual.keys()):
            if key not in actual:
                differences.append(("missing", key))
            elif key not in expected:
                differences.append(("extra", key))
            elif actual[key] != expected[key]:
                differences.append(("changed", key))
        if differences:
            for status, key in differences:
                print(status, repr(key), file=sys.stderr)
            return 1
    print(f"{action}: {len(actual)} files; {MANIFEST} SHA-256 {fingerprint(path)['sha256']}")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("create", "verify"))
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        return run(args.action, args.directory)
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

