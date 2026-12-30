"""Verify the publication offline. Python 3.10+ and standard library only."""
from pathlib import Path
import argparse
import io
import csv
import hashlib
import json
import math
import zipfile

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "Layers_906"
PACKAGES = {
    "Four_906": BASE / "echo" / "base",
    "Echo_906": BASE / "echo",
    "Layers_906": BASE,
}

def require(value, reason):
    if not value:
        raise ValueError(reason)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def read(path):
    with (BASE / path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assemble", action="store_true", help="also reconstruct archive/Layers_906.zip without overwriting a file")
    args = parser.parse_args()
    sums = {p: h for h, p in (line.split() for line in (ROOT / "SHA256SUMS").read_text().splitlines())}
    require(set(sums) == {"archive/" + k + ".zip" for k in PACKAGES}, "Archive list")
    for name, folder in PACKAGES.items():
        location = "archive/" + name + ".zip"
        archive = ROOT / location
        if name == "Layers_906":
            chunks = [ROOT / (location + f".part{i:02d}") for i in range(4)]
            data = b"".join(p.read_bytes() for p in chunks)
            require(sha(data) == sums[location], location)
            if archive.exists():
                require(archive.read_bytes() == data, "Existing local ZIP differs")
            elif args.assemble:
                with archive.open("xb") as out:
                    out.write(data)
            archive = io.BytesIO(data)
        else:
            require(sha(archive.read_bytes()) == sums[location], location)
        files = {p.relative_to(folder).as_posix(): p for p in folder.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
        entries = json.loads((folder / "SHA256SUMS.json").read_text())["files"]
        require(set(files) == set(entries) | {"SHA256SUMS.json"}, name)
        with zipfile.ZipFile(archive) as z:
            items = [f for f in z.infolist() if not f.is_dir()]
            require(len(items) == len(files), name)
            require({f.filename for f in items} == {name + "/" + fn for fn in files}, name)
            for fn, local in files.items():
                raw = local.read_bytes()
                require(z.read(name + "/" + fn) == raw, fn)
                if fn in entries:
                    require(sha(raw) == entries[fn]["sha256"], fn)
        print(name, len(files), "files OK")
    repeat = read("repeat.csv")
    require(len({r["relative_path"] for r in repeat}) == len(repeat) == 111, "repeat coverage")
    for r in repeat:
        path = BASE / r["relative_path"]
        require(sha(path.read_bytes()) == r["reference_sha256"] == r["repeat_sha256"], path)
    runs = read("results/extend_runs.csv")
    for r in read("results/extend_summary.csv"):
        if r["case"] != "color":
            continue
        selection = {u["name"]: u for u in runs if u["q"] == "3200" and all(u[k] == r[k] for k in ["word", "sign", "n"])}
        for k, target in [("D5", "D"), ("Yp", "Y"), ("Li10", "Li")]:
            value = 1e6 * math.log(float(selection["real_minus"][k]) / float(selection["MH"][k]))
            require(abs(value - float(r[target])) < 1e-6, (r, k))
    print("111 repeat records and color contrasts OK")

if __name__ == "__main__":
    main()
