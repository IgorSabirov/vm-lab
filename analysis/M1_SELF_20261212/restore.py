"""Восстановить исходный пакет M1 в новом каталоге и сверить с замороженной описью."""
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

BASE = Path(__file__).resolve().parent
MANIFEST = "7028f3360beb76dfb2e49d458030b65694f979336181a53bc96db6b144e288ef"
ARCHIVE = "b4db1bf6842a98b3613a1dce90dc8dbb06a71b27ae77a89139052b52d10c6cb3"

def check(data, expected, name):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch: {name}")

def main(folder):
    original = BASE / "M1_SELF"
    packed = BASE / "payload"
    raw = (original / "SHA256SUMS.json").read_bytes()
    check(raw, MANIFEST, "SHA256SUMS.json")
    manifest = json.loads(raw)["files"]
    chunks = []
    lines = (packed / "SHA256SUMS").read_text().splitlines()
    for index, line in enumerate(lines, start=1):
        digest, name = line.split()
        if name != f"M1_SELF_data.zip.{index:03d}":
            raise ValueError(name)
        data = (packed / name).read_bytes()
        check(data, digest, name)
        chunks.append(data)
    payload = b"".join(chunks)
    check(payload, ARCHIVE, "M1_SELF_data.zip")
    files = {}
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        for name, info in manifest.items():
            data = (original / name).read_bytes() if (original / name).is_file() else z.read("M1_SELF/" + name)
            check(data, info["sha256"], name)
            files[name] = data
    folder.mkdir(parents=True, exist_ok=False)
    files["SHA256SUMS.json"] = raw
    for name, data in files.items():
        path = folder / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    print(f"{len(manifest)} files verified plus original manifest in {folder}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("python3 restore.py NEW_DIRECTORY")
    main(Path(sys.argv[1]))
