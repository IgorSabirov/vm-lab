#!/usr/bin/env python3
"""Publish the pinned author source and this run's evidence without deleting files."""
from __future__ import annotations

import base64
import json
import os
from pathlib import Path
import subprocess
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = "analysis/CCC_TL_EXTENSION_20261205"
BRANCH = "research/ccc-tl-extension-20261205"


def api(repo: str, token: str, path: str, data=None, method=None):
    raw = None if data is None else json.dumps(data, ensure_ascii=False).encode("utf-8")
    request = Request(
        "https://api.github.com/repos/" + repo + "/" + path,
        data=raw,
        method=method,
        headers={
            "Authorization": "Bearer " + token,
            "Accept": "application/vnd.github+json",
            "Content-Type": "application/json",
            "User-Agent": "vm-lab-ccc-sparc-publisher",
        },
    )
    with urlopen(request, timeout=120) as response:
        return json.load(response)


def main():
    repo = os.environ.get("GITHUB_REPOSITORY")
    if repo != "IgorSabirov/vm-lab":
        raise AssertionError(f"Unexpected GitHub repository: {repo}")
    token = os.environ["GITHUB_TOKEN"]
    run_id = os.environ["GITHUB_RUN_ID"]
    source_commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()

    current = api(
        repo, token, "git/ref/heads/" + BRANCH
    )["object"]["sha"]
    if current != source_commit:
        raise RuntimeError(
            "The branch advanced while the run was executing. Evidence remains "
            "in the Actions artifact; refusing to force-push or overwrite."
        )

    vendor = ROOT / PACKAGE / "vendor" / "CCC_SPARC"
    run_dir = ROOT / PACKAGE / "runs" / run_id
    latest = ROOT / PACKAGE / "LATEST.json"
    if not vendor.is_dir():
        raise FileNotFoundError("Pinned donor source checkout is absent")
    if not run_dir.is_dir():
        raise FileNotFoundError("Run evidence directory is absent")
    if not latest.is_file():
        raise FileNotFoundError("LATEST.json was not produced")

    candidates = {}
    for path in vendor.rglob("*"):
        if not path.is_file():
            continue
        relative = path.relative_to(vendor)
        if ".git" in relative.parts or "__pycache__" in relative.parts or path.suffix == ".pyc":
            continue
        candidates[str(path.relative_to(ROOT))] = path

    for path in run_dir.rglob("*"):
        if path.is_file() and "__pycache__" not in path.parts and path.suffix != ".pyc":
            candidates[str(path.relative_to(ROOT))] = path
    candidates[str(latest.relative_to(ROOT))] = latest

    if not candidates:
        raise RuntimeError("No source or run evidence files to publish")

    base_tree = api(
        repo, token, "git/commits/" + source_commit
    )["tree"]["sha"]
    tree_entries = []
    for relative_path, local_path in sorted(candidates.items()):
        raw = local_path.read_bytes()
        try:
            payload = {
                "content": raw.decode("utf-8"),
                "encoding": "utf-8",
            }
        except UnicodeDecodeError:
            payload = {
                "content": base64.b64encode(raw).decode("ascii"),
                "encoding": "base64",
            }
        blob = api(repo, token, "git/blobs", payload, "POST")["sha"]
        tree_entries.append({
            "path": relative_path,
            "mode": "100644",
            "type": "blob",
            "sha": blob,
        })

    tree = api(
        repo, token, "git/trees",
        {"base_tree": base_tree, "tree": tree_entries},
        "POST",
    )["sha"]
    commit = api(
        repo, token, "git/commits",
        {
            "message": "Preserve CCC_SPARC author source and run " + run_id,
            "tree": tree,
            "parents": [source_commit],
        },
        "POST",
    )["sha"]
    api(
        repo, token, "git/refs/heads/" + BRANCH,
        {"sha": commit, "force": False},
        "PATCH",
    )
    print(json.dumps({
        "source_commit": source_commit,
        "published_commit": commit,
        "published_file_count": len(tree_entries),
        "deleted_files": 0,
        "donor_commit": "0a1b208227def246b43c691569adb2ae88b44231",
        "run_id": run_id,
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
