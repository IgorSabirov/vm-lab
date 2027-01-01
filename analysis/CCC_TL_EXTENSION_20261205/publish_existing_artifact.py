#!/usr/bin/env python3
"""Publish an already completed CCC-SPARC run artifact; does not rerun science."""
from __future__ import annotations

import base64
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import tempfile
import zipfile
from urllib.request import Request, urlopen

REPO = "IgorSabirov/vm-lab"
BRANCH = "research/ccc-tl-extension-20261205"
PACKAGE = "analysis/CCC_TL_EXTENSION_20261205"


def api(path: str, token: str):
    request = Request(
        "https://api.github.com/repos/" + REPO + "/" + path,
        headers={
            "Authorization": "Bearer " + token,
            "Accept": "application/vnd.github+json",
            "User-Agent": "vm-lab-ccc-sparc-artifact-publisher",
        },
    )
    with urlopen(request, timeout=120) as response:
        return json.load(response)


def download_artifact(artifact_id: int, token: str) -> bytes:
    url = (
        "https://api.github.com/repos/" + REPO
        + f"/actions/artifacts/{artifact_id}/zip"
    )
    request = Request(
        url,
        headers={
            "Authorization": "Bearer " + token,
            "Accept": "application/vnd.github+json",
            "User-Agent": "vm-lab-ccc-sparc-artifact-publisher",
        },
    )
    with urlopen(request, timeout=300) as response:
        return response.read()


def extract_selected(zip_bytes: bytes, run_id: str, destination: Path):
    selected = {}
    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as archive:
        for info in archive.infolist():
            if info.is_dir():
                continue
            parts = PurePosixPath(info.filename).parts
            if ".git" in parts or "__pycache__" in parts or info.filename.endswith(".pyc"):
                continue

            vendor_index = None
            for index in range(len(parts) - 1):
                if parts[index:index + 2] == ("vendor", "CCC_SPARC"):
                    vendor_index = index
                    break
            if vendor_index is not None:
                relative = PurePosixPath(*parts[vendor_index + 2:])
                if not relative.parts:
                    continue
                target = destination / PACKAGE / "vendor" / "CCC_SPARC" / Path(*relative.parts)
            else:
                run_index = None
                for index in range(len(parts) - 1):
                    if parts[index] == "runs" and parts[index + 1] == run_id:
                        run_index = index
                        break
                if run_index is not None:
                    relative = PurePosixPath(*parts[run_index + 2:])
                    if not relative.parts:
                        continue
                    target = destination / PACKAGE / "runs" / run_id / Path(*relative.parts)
                elif parts[-1] == "LATEST.json":
                    target = destination / PACKAGE / "LATEST.json"
                else:
                    continue

            target.parent.mkdir(parents=True, exist_ok=True)
            raw = archive.read(info)
            target.write_bytes(raw)
            selected[str(target.relative_to(destination))] = target

    if not any("/vendor/CCC_SPARC/regen_all.py" in key for key in selected):
        raise FileNotFoundError("Artifact does not contain the author's regen_all.py")
    if not any(key.endswith(f"/runs/{run_id}/run_receipt.json") for key in selected):
        raise FileNotFoundError("Artifact does not contain the run receipt")
    return selected


def blob(repo_token: str, raw: bytes):
    try:
        payload = {"content": raw.decode("utf-8"), "encoding": "utf-8"}
    except UnicodeDecodeError:
        payload = {"content": base64.b64encode(raw).decode("ascii"), "encoding": "base64"}
    body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
    request = Request(
        "https://api.github.com/repos/" + REPO + "/git/blobs",
        data=body,
        method="POST",
        headers={
            "Authorization": "Bearer " + repo_token,
            "Accept": "application/vnd.github+json",
            "Content-Type": "application/json",
            "User-Agent": "vm-lab-ccc-sparc-artifact-publisher",
        },
    )
    with urlopen(request, timeout=120) as response:
        return json.load(response)["sha"]


def post_json(path: str, token: str, payload: dict, method="POST"):
    request = Request(
        "https://api.github.com/repos/" + REPO + "/" + path,
        data=json.dumps(payload, ensure_ascii=False).encode("utf-8"),
        method=method,
        headers={
            "Authorization": "Bearer " + token,
            "Accept": "application/vnd.github+json",
            "Content-Type": "application/json",
            "User-Agent": "vm-lab-ccc-sparc-artifact-publisher",
        },
    )
    with urlopen(request, timeout=120) as response:
        return json.load(response)


def main():
    token = os.environ["GITHUB_TOKEN"]
    run_id = os.environ["CCC_SPARC_RUN_ID"]
    requested_source = os.environ["CCC_SPARC_SOURCE_COMMIT"]

    request_path = Path(PACKAGE) / "PUBLISH_REQUEST.json"
    request_data = json.loads(request_path.read_text())
    if str(request_data["run_id"]) != run_id:
        raise AssertionError("PUBLISH_REQUEST run_id does not match workflow environment")
    if request_data["source_commit"] != requested_source:
        raise AssertionError("PUBLISH_REQUEST source commit mismatch")

    run_data = api(f"actions/runs/{run_id}", token)
    if run_data["repository"]["full_name"] != REPO:
        raise AssertionError("Artifact run belongs to a different repository")
    if run_data["head_sha"] != requested_source:
        raise AssertionError("Requested source SHA differs from the Actions run SHA")
    if run_data["path"] != ".github/workflows/ccc-sparc-reproduction.yml":
        raise AssertionError("Actions run is not the CCC-SPARC workflow")
    if run_data["status"] != "completed":
        raise AssertionError("The scientific run is not completed yet")

    artifact_payload = api(f"actions/runs/{run_id}/artifacts?per_page=100", token)
    wanted_name = "ccc-sparc-reproduction-" + str(run_id)
    matches = [
        item for item in artifact_payload.get("artifacts", [])
        if item.get("name") == wanted_name and not item.get("expired")
    ]
    if len(matches) != 1:
        raise AssertionError(
            f"Expected one available artifact named {wanted_name}, found {len(matches)}"
        )
    artifact = matches[0]
    zip_bytes = download_artifact(int(artifact["id"]), token)

    with tempfile.TemporaryDirectory(prefix="ccc-sparc-publish-") as temp:
        root = Path(temp)
        selected = extract_selected(zip_bytes, run_id, root)

        receipt_path = root / PACKAGE / "runs" / run_id / "run_receipt.json"
        receipt = json.loads(receipt_path.read_text())
        if receipt.get("donor_commit_expected") != "0a1b208227def246b43c691569adb2ae88b44231":
            raise AssertionError("Run receipt donor identity is not pinned CCC_SPARC")
        if receipt.get("source_commit") not in (None, requested_source):
            raise AssertionError("Run receipt repository source identity mismatch")

        manifest_path = root / PACKAGE / "runs" / run_id / "source_manifest.json"
        source_manifest = json.loads(manifest_path.read_text())
        vendor_root = root / PACKAGE / "vendor" / "CCC_SPARC"
        for row in source_manifest["files"]:
            source_file = vendor_root / row["path"]
            if not source_file.is_file():
                raise FileNotFoundError("Missing donor file in artifact: " + row["path"])
            import hashlib
            actual = hashlib.sha256(source_file.read_bytes()).hexdigest()
            if actual != row["sha256"]:
                raise AssertionError("Donor file hash mismatch: " + row["path"])

        outputs_dir = root / PACKAGE / "runs" / run_id / "outputs"
        if receipt.get("execution_status") == "COMPLETED":
            for name, item in receipt.get("outputs", {}).items():
                output = outputs_dir / name
                if not output.is_file() or output.stat().st_size != item["bytes"]:
                    raise AssertionError("Missing or wrong-sized author output: " + name)
                if hashlib.sha256(output.read_bytes()).hexdigest() != item["sha256"]:
                    raise AssertionError("Author output SHA mismatch: " + name)

        publish_receipt = {
            "schema": "ccc-sparc-artifact-publication-v1",
            "actions_run_id": run_id,
            "actions_run_url": run_data["html_url"],
            "actions_run_source_commit": requested_source,
            "artifact_id": artifact["id"],
            "artifact_name": artifact["name"],
            "artifact_digest": artifact.get("digest"),
            "donor_commit": source_manifest["commit"],
            "execution_status": receipt.get("execution_status"),
            "coverage_status": receipt.get("coverage_status"),
            "scientific_acceptance": "OWNER_ONLY",
            "deleted_files": 0,
        }
        pub_path = root / PACKAGE / "runs" / run_id / "publish_receipt.json"
        pub_path.write_text(json.dumps(publish_receipt, ensure_ascii=False, indent=2) + "\n")
        selected[str(pub_path.relative_to(root))] = pub_path

        candidates = sorted(selected.items())
        branch_ref = api("git/ref/heads/" + BRANCH, token)["object"]["sha"]
        if branch_ref != os.environ["GITHUB_SHA"]:
            raise RuntimeError(
                "Branch advanced while publishing. No force-push was attempted."
            )
        base_tree = api("git/commits/" + branch_ref, token)["tree"]["sha"]
        tree_entries = []
        for relative, local_path in candidates:
            tree_entries.append({
                "path": relative,
                "mode": "100644",
                "type": "blob",
                "sha": blob(token, local_path.read_bytes()),
            })

        tree = post_json("git/trees", token, {
            "base_tree": base_tree,
            "tree": tree_entries,
        })["sha"]
        commit = post_json("git/commits", token, {
            "message": "Publish CCC-SPARC author run " + run_id + " from preserved Actions artifact",
            "tree": tree,
            "parents": [branch_ref],
        })["sha"]
        post_json("git/refs/heads/" + BRANCH, token, {
            "sha": commit,
            "force": False,
        }, method="PATCH")

        print(json.dumps({
            "published_commit": commit,
            "published_files": len(tree_entries),
            "artifact_id": artifact["id"],
            "run_id": run_id,
            "execution_status": receipt.get("execution_status"),
            "coverage_status": receipt.get("coverage_status"),
            "deleted_files": 0,
        }, ensure_ascii=False))


if __name__ == "__main__":
    main()
