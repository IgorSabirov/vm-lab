"""Compare every member of all three Actions ZIPs with the frozen reference and Git."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

root = Path(__file__).resolve().parent
specs = json.loads((root / "zip906.json").read_text())["packages"]


def check(ok, where):
    if not ok:
        raise ValueError(f"Unexpected file or content: {where}")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(name, spec, directory, restore):
    dest = root / name
    file = directory / (name + ".zip")
    manifest = "SHA256SUMS.json"
    raw = (dest / manifest).read_bytes()
    check(sha(raw) == spec["manifest_sha256"], name)
    expected = json.loads(raw)["files"]
    expected[manifest] = dict(sha256=sha(raw), size=len(raw))
    digest = sha(file.read_bytes())
    print(name, len(expected), "files, ZIP SHA-256", digest, "original:", digest == spec["zip_sha256"])
    with ZipFile(file) as z:
        check(z.namelist() == [name + "/" + key for key in sorted(expected)], file)
        for key, ref in expected.items():
            target = dest / key
            check(target.resolve().is_relative_to(dest.resolve()) and not target.is_symlink(), target)
            member = name + "/" + key
            check(z.getinfo(member).file_size == ref["size"], member)
            data = z.read(member)
            check(sha(data) == ref["sha256"], member)
            if restore and not target.exists():
                target.parent.mkdir(parents=True, exist_ok=True)
                with target.open("xb") as stream:
                    stream.write(data)
                if key in spec["executable"]:
                    target.chmod(0o755)
            check(target.read_bytes() == data, target)
    actual = {p.relative_to(dest).as_posix() for p in dest.rglob("*") if p.is_file()}
    check(actual == set(expected), actual ^ set(expected))
    return len(actual)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, default=root / "archive")
    parser.add_argument("--restore", action="store_true", help="only supply missing files from verified members")
    args = parser.parse_args()
    count = sum(verify(k, v, args.archives, args.restore) for k, v in specs.items())
    check(count == 285, count)
    print("OK: 285 files, including 3 original manifests, with identical contents.")
