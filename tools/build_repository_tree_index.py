#!/usr/bin/env python3
"""Build a deterministic Git-tree inventory for one pinned commit.

The output is a path/SHA manifest, not a semantic interpretation of file contents.
Only Python's standard library and git are required.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from collections import Counter
from pathlib import Path


def git_text(root: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(root), *args],
        check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    ).stdout.decode("ascii").strip()


def fnv1a_utf16(path: str) -> int:
    """FNV-1a over UTF-16 code units; matches the published shard partition."""
    data = path.encode("utf-16-le")
    h = 0x811C9DC5
    for i in range(0, len(data), 2):
        unit = data[i] | (data[i + 1] << 8)
        h ^= unit
        h = (h * 0x01000193) & 0xFFFFFFFF
    return h


def git_blob_sha1(data: bytes) -> str:
    header = b"blob " + str(len(data)).encode("ascii") + b"\0"
    return hashlib.sha1(header + data).hexdigest()


def load_tree(root: Path, commit: str):
    raw = subprocess.run(
        ["git", "-C", str(root), "ls-tree", "-r", "-t", "-l", "-z", commit],
        check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    ).stdout
    entries = []
    for record in raw.split(b"\0"):
        if not record:
            continue
        meta, path_raw = record.split(b"\t", 1)
        mode, kind, sha, size = meta.decode("ascii").split()
        path = path_raw.decode("utf-8", "surrogateescape")
        nbytes = None if size == "-" else int(size)
        entries.append([path, kind, mode, sha, nbytes])
    return entries


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--commit", default="HEAD")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--shards", type=int, default=32)
    args = ap.parse_args()
    if args.shards < 1:
        ap.error("--shards must be positive")

    root = args.root.resolve()
    commit = git_text(root, "rev-parse", args.commit)
    tree_sha = git_text(root, "rev-parse", f"{commit}^{{tree}}")
    entries = load_tree(root, commit)
    buckets = [[] for _ in range(args.shards)]
    roots = Counter()
    extensions = Counter()
    blobs = directories = 0

    for row in entries:
        path, kind, mode, sha, size = row
        buckets[fnv1a_utf16(path) % args.shards].append(row)
        root_name = path.split("/", 1)[0]
        if kind == "blob":
            blobs += 1
            roots[root_name] += 1
            name = path.rsplit("/", 1)[-1]
            ext = Path(name).suffix.lower() or "[none]"
            extensions[ext] += 1
        elif kind == "tree":
            directories += 1

    args.out_dir.mkdir(parents=True, exist_ok=True)
    shard_meta = []
    for i, rows in enumerate(buckets):
        name = f"tree-{i:02d}.jsonl"
        data = b"".join(
            json.dumps(row, ensure_ascii=False, separators=(",", ":")).encode("utf-8") + b"\n"
            for row in rows
        )
        (args.out_dir / name).write_bytes(data)
        shard_meta.append({
            "file": name, "records": len(rows), "bytes": len(data),
            "git_blob_sha1": git_blob_sha1(data),
        })

    index = {
        "schema": "git-tree-inventory-v1",
        "repository_commit": commit,
        "tree_sha": tree_sha,
        "git_ls_tree_options": ["-r", "-t", "-l", "-z"],
        "partition": "FNV-1a 32-bit over UTF-16 code units, modulo shard count",
        "record_shape": ["path", "type", "mode", "git_object_sha1", "size_bytes_or_null"],
        "counts": {
            "tree_entries": len(entries), "blobs": blobs, "directories": directories,
            "shards": args.shards,
        },
        "blob_counts_by_root": dict(sorted(roots.items())),
        "blob_counts_by_extension": dict(sorted(extensions.items())),
        "shards": shard_meta,
        "semantic_scope": "Path/object inventory only; no claim that each blob was semantically reviewed.",
    }
    (args.out_dir / "INDEX.json").write_text(
        json.dumps(index, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(index["counts"], ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
