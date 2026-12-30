"""Check the eight frozen inventories, evidence links and typed file transfers."""
from collections import Counter
from pathlib import Path
import argparse
import csv
import hashlib
import json
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def read(path):
    return json.loads(path.read_bytes())


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def flat(path):
    return {n: h for h, n in (line.split() for line in path.read_text().splitlines())}


def relative(name):
    p = Path(name)
    check(not p.is_absolute() and ".." not in p.parts and name == p.as_posix(), name)
    return p


def validate(full, compact):
    inventory = read(HERE / "inventory.json")["objects"]
    lineage = read(HERE / "lineage.json")
    claims = read(HERE / "claims.json")
    report = read(HERE / "verification/actions.json")
    check(digest(HERE / "inventory.json") == report["source_inventory_sha256"], "inventory digest")
    sources = lineage["sources"]
    sizes = dict(Lead=166, Trace=109, Origin=181, Passage=96,
                 Load=405, Stop=167, Seam=25, Reach=67)
    check(sizes.keys() == inventory.keys(), "study set")
    check(sizes == report["source_counts"], "original file counts")
    check(sorted(k for r in report["replays"] for k in r["studies"]) == sorted(sizes), "job coverage")
    check(sum(row[1] for obj in inventory.values() for row in obj["members"]) == report["unpacked_bytes"], "bytes")
    records, roots, storage = {}, {}, Counter()
    for item in lineage["base_files"]:
        path = ROOT / relative(item["path"])
        data = path.read_bytes()
        blob = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
        check(blob == item["blob"] and digest(path) == item["sha256"], path)
    check(len({x["path"] for x in lineage["base_files"]}) == 21, "base paths")
    for k, obj in inventory.items():
        root = ROOT / relative(obj["root"])
        roots[k] = root
        manifest = root / "SHA256SUMS.json"
        if k == "Reach":
            manifest = root.parent / "reach_source.json"
        if obj["workflow"] == "druse":
            a = read(root.parent / "archives.json")[k.lower()]
            manifest = root / a["manifest"] if k != "Seam" else root.parent / "Seam.sha256"
            check(a["source_zip_sha256"] == sources[k]["sha256"], k)
            check(digest(manifest) == a["manifest_sha256"], k)
            listed = flat(manifest)
            if k != "Seam":
                listed[manifest.name] = digest(manifest)
            check(set(a["tracked"]) == {r[0] for r in obj["members"] if r[3] == "git"}, k)
        else:
            listed = {n: v["sha256"] for n, v in read(manifest)["files"].items()}
            listed["SHA256SUMS.json"] = digest(manifest)
        if obj["workflow"] == "contact":
            a = read(root.parent / "expected.json")["papers"][root.name]
            check(a["archive"] == sources[k]["sha256"] and digest(manifest) == a["manifest"], k)
            check(set(a["build"]) == {r[0] for r in obj["members"] if r[3] == "action"}, k)
        rows = obj["members"]
        check(len(rows) == len(listed) == sizes[k], k)
        check(listed == {r[0]: r[2] for r in rows}, k + " manifest")
        records[k] = listed
        for rel, size, h, mode in rows:
            path = root / relative(rel)
            storage[mode] += 1
            if mode == "manifest":
                path = manifest
            if mode == "parent":
                path = ROOT / "analysis/R131_TAIL_906_20261230/archive/Tail_906.zip"
                check(sources["Tail"]["sha256"] == h, rel)
            if mode != "action":
                check(path.stat().st_size == size and digest(path) == h, path)
            if not compact:
                published = root / relative(rel)
                check(published.is_file() and not published.is_symlink(), published)
                check(published.stat().st_size == size and digest(published) == h, published)
            if full:
                complete = full / root.name / relative(rel)
                check(complete.stat().st_size == size and digest(complete) == h, complete)
    check(storage == Counter(git=529, manifest=1, parent=1, action=685), storage)
    parents = {Path(x["path"]).parent.name: x["sha256"] for x in lineage["base_files"]
               if x["path"].endswith("/run.npz")}
    memory_inputs = roots["Lead"] / "lag/inputs/sources.csv"
    with memory_inputs.open() as f:
        memory = {"sweep/" + r["source"]: r["sha256"] for r in csv.DictReader(f)}
    g4 = flat(roots["Load"] / "G4.sha256")
    starts = flat(roots["Stop"] / "sources.sha256")
    seam = flat(roots["Seam"] / "sources.sha256")
    four = ROOT / "analysis/R131_LAYERS_906_20261230/archive/Four_906.zip"
    check(digest(four) == sources["Four"]["sha256"], four)
    edges = set()
    for src, dst, old, new, op, h in lineage["transfers"]:
        pair = (src, dst, old, new)
        check(pair not in edges, pair)
        edges.add(pair)
        check(src in sources and dst in roots, pair)
        target = records[dst][new]
        if src in records:
            check(records[src][old] == h, pair)
        if src == "Four":
            with zipfile.ZipFile(four) as z:
                check(hashlib.sha256(z.read("Four_906/" + old)).hexdigest() == h, pair)
        if src == "Cycles":
            check(parents[Path(old).parent.name] == h, pair)
        if dst == "Seam":
            check(seam[new] == h, pair)
        if op == "copy":
            check(target == h, pair)
        elif op == "input_list":
            check(src == "Memory" and dst == "Lead" and memory[old] == h, pair)
        elif op == "11_arrays":
            check(g4["../Druse_Cycles_906/" + old] == h, pair)
            check(new == "starts/" + Path(old).parent.name + ".npz", pair)
        elif op == "fx_fv":
            check(starts["../Druse_Load_906/" + old] == h, pair)
            check(new == "input/" + Path(old).name, pair)
        else:
            raise ValueError(op)
    check(len(edges) == 191, "transfer count")
    check(len(claims) == len({c["id"] for c in claims}) == 58, "claim IDs")
    for c in claims:
        check(c["report"] in records[c["object"]] and c["claim"] and c["limit"] and c["loc"], c["id"])
    print(f"{len(roots)} studies, {len(claims)} claims, {len(edges)} transfers")
    print("SHA-256 inventory", dict(storage))
    if not compact:
        print("In-place reference files verified:", sum(sizes.values()))
    if full:
        print("Complete unpacked files byte-identical:", sum(sizes.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", type=Path, help="Directory containing all eight unpacked original packages")
    parser.add_argument("--compact", action="store_true", help="Check only the initial staging set and original manifests")
    args = parser.parse_args()
    validate(args.full, args.compact)
