"""Offline lineage and evidence checks. Run with python3 -B check_lineage.py."""
import csv
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
UPSTREAM = "R130_KISS_SIGNAL_906_20261230"
S, N, V, B = ("Signal_906", "Native_906", "Vacuum_906", "Beats_906")
HASH = {
    S: "6e28789d7c67579fc6f0980fed525fd8b735da7af993682fbacd859ba143d6d0",
    N: "5b03cf05c59be0889199db3f69cacf02ff0a277add89add08107ffe9b46565c3",
    V: "f6da0bbce004cbc6e473dfdb2f18a1c25f8c7520cb7c73e568720d3c444e86fa",
    B: "b62433b7eaefc5a32831de01a55b50a1fde335f48fc4b46aba14bf17dd9b8468",
}


def read(package, name):
    with (ROOT / package / name).open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def integers(row, keys):
    return tuple(int(row[k]) for k in keys.split())


def indexed(package, name, keys):
    result = {}
    for row in read(package, name):
        k = integers(row, keys)
        assert k not in result, (name, k)
        result[k] = row
    return result


def lineage(upstream, archives):
    if not (upstream / S).is_dir():
        raise SystemExit(f"Required sibling missing: ../{UPSTREAM}/{S}")
    copies = 0
    for name, parent in [(N, S), (V, N), (B, V)]:
        folder = ROOT / name
        source = (upstream if parent == S else ROOT) / parent
        manifest = json.loads((folder / "SHA256SUMS.json").read_bytes())["files"]
        paths = set(manifest) | {"SHA256SUMS.json"}
        actual = {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}
        assert paths == actual, (name, paths ^ actual)
        archive = archives / (name + ".zip")
        assert sha256(archive.read_bytes()).hexdigest() == HASH[name], name
        with ZipFile(archive) as z:
            entries = [p.filename for p in z.infolist() if not p.is_dir()]
            assert len(entries) == len(paths) and set(entries) == {name + "/" + p for p in paths}
            for path in paths:
                data = (folder / path).read_bytes()
                assert z.read(name + "/" + path) == data, (name, path)
                if path in manifest:
                    assert len(data) == manifest[path]["size"], path
                    assert sha256(data).hexdigest() == manifest[path]["sha256"], path
        meta = json.loads((folder / "sources.json").read_bytes())
        assert meta.get("parent_sha256", meta.get("sha256")) == HASH[parent]
        if name == N:
            assert sha256((upstream / "archive" / (S + ".zip")).read_bytes()).hexdigest() == HASH[S]
            inputs = meta["source_members"]
            digests = meta["inputs"]
            assert inputs["tests/prior_totals.csv"] == "scan/totals.csv"
        else:
            inputs = {k: v["member"].removeprefix(parent + "/") for k, v in meta["files"].items()}
            digests = {k: v["sha256"] for k, v in meta["files"].items()}
        if name == B:
            for f in ["names.csv", "runs.csv"]:
                inputs["rhythm_cross/input/" + f] = "data/" + f
        for path, origin in inputs.items():
            data = (folder / path).read_bytes()
            assert data == (source / origin).read_bytes(), (name, path, parent, origin)
            if path in digests:
                assert sha256(data).hexdigest() == digests[path], path
            copies += 1
        print(name, len(paths), "files verified,", len(inputs), "copies from", parent)
    assert copies == 18


def native():
    prior = indexed(N, "tests/prior_totals.csv", "d sign")
    census = indexed(N, "results/census.csv", "d sign")
    assert prior.keys() == census.keys() == {(d, s) for d in range(2, 9) for s in (-1, 1)}
    small = defaultdict(Counter)
    for row in read(N, "control/runs.csv"):
        d, s, t, events = integers(row, "d sign exit extra_splits")
        small[d, s].update(inputs=1, exits=int(t != 0), events=events)
    totals = defaultdict(Counter)
    for (d, s), row in census.items():
        x = prior[d, s]
        orbits, words, exits, delayed, events = integers(row, "orbits inputs exits delayed events")
        assert (orbits, words, exits, exits) == integers(x, "classes words exit conflict")
        assert words == 7**d and delayed == exits - int(x["warning"])
        assert words - exits == int(x["both"]) == 2*4**d + 2*3**d - 4*2**d + 1
        counts = Counter(inputs=words, exits=exits, events=events)
        if d <= 4:
            assert small[d, s] == counts
        totals[s].update(counts)
    assert totals[1] == totals[-1] == Counter(inputs=6725593, exits=6533192, events=10442582)
    summary = indexed(N, "results/summary.csv", "sign colour")
    assert len(summary) == 4
    for s in (-1, 1):
        for c in (1, 2):
            assert integers(summary[s, c], "gate_delay events") == (3 if s == 1 else 4, 5221291)
    print("Native OK per direction", dict(totals[1]))


def vacuum():
    runs = indexed(V, "data/runs.csv", "n sign")
    cross = indexed(V, "vacuum_cross.csv", "n sign")
    assert len(runs) == 280 and set(cross) == {(n, s) for n in range(1, 129) for s in (-1, 1)}
    steps = Counter()
    for x in read(V, "data/frames.csv"):
        n, s, t, length, changed = integers(x, "n sign t length names_changed")
        steps[n, s] += 1
        assert length == changed == n and t == s*steps[n, s]
        assert not any(integers(x, "occupied_A occupied_B splits merges I_changed phase_misses asymmetries inverse_errors"))
    assert steps.keys() == runs.keys() and sum(steps.values()) == 33168
    for (n, s), x in runs.items():
        assert steps[n, s] == int(x["steps"]) == (2*n if n <= 128 else 6)
        assert int(x["period_mod_rotation"]) == 2
        assert int(x["site_steps"]) == int(x["names_changed"]) == n*steps[n, s]
        assert not any(integers(x, "occupied_A occupied_B splits merges I_changes phase_misses asymmetries inverse_errors"))
        if n <= 128:
            y = cross[n, s]
            assert int(x["period_list"]) == 2*n
            assert integers(y, "steps period_mod_rotation period_list") == (2*n, 2, 2*n)
            assert not any(integers(y, "ошибки tape_errors algebra_errors mask_errors"))
    print("Vacuum OK 280 runs, 33168 frames, 256 complete period checks")


def beats():
    slices = indexed(B, "rhythm_cross/comparison.csv", "n")
    assert len(slices) == 128
    for n in range(1, 129):
        x = slices[n,]
        assert integers(x, "slots slice_pairs raw_equal even_shift odd_shift") == (2*n, 4*n*n, 2*n, 2*n*n, 2*n*n)
        assert not any(integers(x, "nonuniform_list nonuniform_fixed"))
    sharp = indexed(B, "data/sharp.csv", "n sign")
    seen, hits, kinds = set(), defaultdict(list), Counter()
    for x in read(B, "data/sectors.csv"):
        key = n, d, a, b = integers(x, "n d A B")
        assert 1 <= n <= 128 and 0 <= d < n and 0 <= a <= 3 and 0 <= b <= 3
        assert (a and b) or (a+b and d == 0)
        assert key not in seen
        seen.add(key)
        kinds[x["type"]] += 1
        for s, suffix in [(1, "p"), (-1, "m")]:
            t = int(x["first_" + suffix])
            assert (t != 0) == (a == b)
            if t:
                assert 1 <= t <= n+1
                hits[n, s].append((t, d, a))
    assert len(seen) == 75072 and kinds == Counter(single=768, distinct=49536, escape=12415, cycle=12353)
    assert hits.keys() == sharp.keys() and len(hits) == 256
    for (n, s), events in hits.items():
        colour = 3 if s == 1 else 1
        assert len(events) == 3*n and [e for e in events if e[0] == n+1] == [(n+1, 0, colour)]
        assert integers(sharp[n, s], "equal_inputs max_time d colour achievers formula_errors") == (3*n, n+1, 0, colour, 1, 0)
    print("Beats OK 2829056 phase pairs, 150144 directed cases, 49536 with an event")


def main(upstream=ROOT.parent / UPSTREAM, archives=ROOT / "archive"):
    if not __debug__:
        raise SystemExit("Run without -O")
    lineage(upstream, archives)
    native()
    vacuum()
    beats()


if __name__ == "__main__":
    main()
