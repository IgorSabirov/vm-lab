"""Reconcile the four experiments from stored evidence. Python 3.10+, no network."""
import csv
import gzip
import itertools
import json
import math
import sys
from collections import Counter, defaultdict
from hashlib import sha1, sha256
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
K, M, R, S = ("Kiss_906", "Model_906", "Rhythm_906", "Signal_906")
ALPHABET = "679BDEF"


def rows(relative):
    with (HERE / relative).open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source))


def obj(path):
    return json.loads((HERE / path).read_text(encoding="utf-8"))


def digest(path):
    return sha256((HERE / path).read_bytes()).hexdigest()


def check_files():
    meta = obj("lineage.json")
    for name, files, outputs in [(K, 53, 23), (M, 80, 43), (R, 48, 20), (S, 54, 22)]:
        arc = "archive/" + name + ".zip"
        assert meta["archives"][name]["sha256"] == digest(arc)
        manifest = obj(name + "/SHA256SUMS.json")["files"]
        expected = {name + "/" + p for p in [*manifest, "SHA256SUMS.json"]}
        assert len(expected) == files
        found = {p.relative_to(HERE).as_posix() for p in (HERE / name).rglob("*") if p.is_file()}
        assert found == expected, found ^ expected
        with ZipFile(HERE / arc) as z:
            actual = [p.filename for p in z.infolist() if not p.is_dir()]
            assert len(actual) == files and set(actual) == expected
            for path in expected:
                assert z.read(path) == (HERE / path).read_bytes(), path
        for path, entry in manifest.items():
            p = name + "/" + path
            assert digest(p) == entry["sha256"] and (HERE / p).stat().st_size == entry["size"], p
        comparisons = rows(name + "/runs/comparison.csv")
        assert len(comparisons) == outputs
        for x in comparisons:
            assert x.get("equal", x.get("byte_identical")) == "1"
            assert x["expected_sha256"] == x.get("observed_sha256", x.get("actual_sha256"))
            assert digest(name + "/" + x["file"]) == x["expected_sha256"]
        print(name, files, "files,", outputs, "output digests OK")

    fresh = rows("verification/verified_outputs.csv")
    assert len(fresh) == len({(x["package"], x["path"]) for x in fresh}) == 108
    for x in fresh:
        assert x["archived"] == x["fresh"] == digest(x["package"] + "/" + x["path"])
        assert x["identical"] == "1"
    for edge in meta["results"]:
        assert all((HERE / edge[k]).is_file() for k in ["source", "target"])
    for link in meta["external"]:
        if "target" not in link:
            # The two upstream ZIPs remain in their own releases.
            assert link["path"].endswith(".zip")
            assert link["sha256"] == next(a["sha256"] for a in obj(K + "/sources.json")
                                           if a["archive"] == Path(link["path"]).name)
            continue
        data = (HERE / link["target"]).read_bytes()
        assert sha1(b"blob %d\0" % len(data) + data).hexdigest() == link["blob"]
        assert sha256(data).hexdigest() == link["sha256"]
    for link in meta["copies"]:
        assert digest(link["source"]) == digest(link["target"]) == link["sha256"]
    for package, record in [(M, "sources"), (R, "source"), (S, "sources")]:
        origin = obj(package + "/runs/" + record + ".json")
        assert digest("archive/" + origin["input"]) == origin["sha256"]
        for key, h in origin.get("files", origin.get("source")).items():
            parent = Path(origin["input"]).stem
            assert digest(key if key.startswith(parent + "/") else parent + "/" + key) == h
    for item in obj(K + "/sources.json"):
        for edge in item["files"]:
            assert digest(K + "/" + edge["used"]) == edge["sha256"]
            assert any(t["path"].endswith("/" + edge["input"]) and t["sha256"] == edge["sha256"]
                       for t in meta["external"])
    print("Provenance OK,", len(meta["external"]), "GitHub anchors,", len(meta["copies"]), "internal copies")


def stable(d):
    return 2 * 4**d + 2 * 3**d - 4 * 2**d + 1


def quiet(d):
    # tr(W^d) = 1 + u_d, eigenvalues on the symmetric subspace solve x²-6x+1=0.
    a, b = 2, 6
    for _ in range(d):
        a, b = b, 6*b - a
    return 1 + a


def pair(c):
    m = int(c, 16)
    return ((m & 1) + ((m >> 1) & 2), ((m >> 1) & 1) + ((m >> 2) & 2))


def check_small():
    test = [x for x in rows(K + "/runs/data/three_step.csv") if x["law"] == "G"]
    assert len(test) == 729
    hits = {x["word"] for x in test if x["first_tagged_le3"] == "3"}
    assert hits == {"09" + z + "6" for z in ALPHABET}, hits
    contacts = [x for x in rows(K + "/runs/data/classification.csv") if x["word"][2] == "F"]
    assert len(contacts) == 162 and {x["word"] for x in contacts if x["kind"] == "cycle"} == {"09F6"}
    centers = {(x["w"], int(x["t"])): x for x in rows(M + "/data/central.csv")}
    extended = [x for x in rows(M + "/data/extended81.csv") if x["t"] == "-23"]
    assert len(extended) == 81 and sum(int(x["match"]) for x in extended) == 50
    assert centers["69",-23]["actual4"] == centers["DE",-23]["initial4"] == "3223"
    assert centers["69",-46]["actual4"] == "1221" and centers["DE",-23]["actual4"] == "1331"
    traces = {(x["centres"],int(x["t"])): x for x in rows(M + "/data/traces.csv")}
    for x,y,t,following in [("7B","DE",-22,-23),("7B","FF",18,19)]:
        assert traces[x,t]["colours"] == traces[y,t]["colours"]
        assert traces[x,t]["positions"] != traces[y,t]["positions"]
        assert traces[x,following]["colours"] != traces[y,following]["colours"]
    rhythm = rows(R + "/data/rhythm49.csv")
    domain = {"".join(x) for x in itertools.product(ALPHABET, repeat=2)}
    assert len(rhythm) == 98
    for sign in (-1, 1):
        group = [x for x in rhythm if int(x["sign"]) == sign]
        assert {x["w"] for x in group} == domain
        assert Counter(x["excess"] for x in group) == {"0": 35, "1": 12, "2": 2}
        assert sum(int(x["first"]) for x in group) == (49 if sign < 0 else 35)
        for x in group:
            w = x["w"]
            for t in [23, 46]:
                c = centers[w, sign*t]
                assert (c["initial4"], c["actual4"]) == (x["original"], x["at" + str(t)])
            a, b = zip(*map(pair, w))
            good = not (set(a) & set(b) & {1, 2})
            assert good == bool(int(x["member"])) == (int(x["excess"]) == 0)
            assert good == bool(int(x["first"]) and int(x["second"]))
    assert [int(x["both"]) for x in rows(R + "/data/threshold.csv")[:4]] == [531441, 289, 49, 35]
    for x in rows(R + "/data/radius.csv"):
        assert int(x["last_visible_at_radius"]) == 3 * int(x["d"]) // 2
    for x in rows(K + "/loop/blocks.csv"):
        assert int(x["stable"]) == stable(int(x["blocks"]))
    certificates = {(x["word"], x["sign"]): x for x in rows(R + "/periods/certificates.csv")}
    legacy = rows(S + "/data/legacy.csv")
    assert len(legacy) == len(certificates) == 6
    proven = set()
    for x in legacy:
        y = certificates[x["word"], x["s"]]
        for p, q in [("g", "growth"), ("blocks", "blocks"), ("a", "duration"), ("b", "slope"), ("kappa", "kappa")]:
            assert x[p] == y[q], (p, x, y)
        z = x["word"][2::4]
        proven.update([z, z[::-1]])
    left = {x["w"] for x in rhythm if x["member"] == "0"}
    assert len(proven) == 10 and left - proven == {"6B", "B6", "79", "97"}
    assert sum(int(x["blocks"]) for x in legacy) == len(rows(S + "/growth/steps.csv")) == 14655
    windows = rows(S + "/local/windows.csv")
    assert len(windows) == 2 * 3**6
    for x in windows:
        a,b,u,v,r,p = map(int, x["abuvrp"])
        split = (a == b and a in (1,3)) if x["sign"] == "-1" else (
            r == p == 2 and a == b and (a == 3 or (a == 2 and u != 2 and v != 2)))
        assert split == bool(int(x["split"]))
    print("Kiss → Model → Rhythm → Signal OK. 98 directed starts, 1458 windows, 6 certificates.")


def check_counting_argument():
    # Use only the seven allowed input masks, no trajectories or outcome columns.
    colors = range(1,4)
    W = [[3-len({u,v} & {1,2}) for v in colors] for u in colors]
    power = [[int(i==j) for j in colors] for i in colors]
    for d in range(1,65):
        power = [[sum(a*b for a,b in zip(row,col)) for col in zip(*W)] for row in power]
        assert sum(power[i][i] for i in range(3)) == quiet(d)
        if d >= 3:
            a,b = zip(*map(pair,"7B"+"F"*(d-2)))
            assert a[1] == b[0] == 1
            assert not any(a[i-1] == b[i] != 3 for i in range(d))
    for d in range(2,7):
        count = Counter()
        for w in itertools.product(ALPHABET,repeat=d):
            a,b = zip(*map(pair,w))
            count[0] += not (set(a) & set(b) & {1,2})
            for sign in (-1,1):
                count[sign] += not any(a[(i+sign)%d] == b[i] != 3 for i in range(d))
        assert count[0] == stable(d) and count[-1] == count[1] == quiet(d)
    print("Transfer matrix and direct counts of input colours OK")


def check_census():
    totals = {(int(x["d"]), int(x["sign"])): x for x in rows(S + "/scan/totals.csv")}
    old = rows(R + "/transfer/extended.csv")
    assert len(old) == 28 and len(totals) == 14
    modes = rows(S + "/data/performance.csv")
    for (d, s), t in totals.items():
        group = [x for x in old if int(x["d"]) == d and int(x["sign"]) == s]
        assert len(group) == 2
        for field, col in [("classes","classes"), ("words","words"), ("first_hit","phase23"), ("both_hits","both")]:
            assert sum(int(x[field]) for x in group) == int(t[col])
        assert sum(7**math.gcd(k,d) for k in range(d)) == d * int(t["classes"])
        assert int(t["words"]) == 7**d
        assert int(t["both"]) == 7**d - int(t["exit"]) == stable(d)
        assert 7**d - int(t["warning"]) == quiet(d)
    for s in (-1, 1):
        for d in [*range(2,9), "all"]:
            sizes = range(2,9) if d == "all" else [d]
            for predictor, f in [("R",stable), ("H0",quiet)]:
                selected = [x for x in modes if (x["sign"],x["d"],x["predictor"],x["positive"]) ==
                            (str(s),str(d),predictor,"no_exit")]
                x, = selected
                n, q, r = (sum(fn(i) for i in sizes) for fn in (lambda i: 7**i, f, stable))
                assert [int(x[k]) for k in ["n","predicted","TP","FP","FN","TN"]] == [n,q,r,q-r,0,n-q]
                assert float(x["false_discovery"]) == (q-r)/q and float(x["FPR"]) == (q-r)/(n-r)
        assert sum(int(totals[d,s]["phase46"]) for d in range(2,9)) == (199742 if s < 0 else 192420)
    print("All 14 size/direction strata reconciled. 192401 stable, 1607521 quiet, 1415120 later exits per sign.")


def check_orbits():
    counts = defaultdict(Counter)
    misses = defaultdict(Counter)
    with gzip.open(HERE / S / "scan/orbits.csv.gz", "rt", encoding="ascii", newline="") as f:
        table = csv.reader(f)
        assert next(table) == "z weight sign R_conflict H excess exit phase23 phase46 second23 first_miss".split()
        for line in table:
            w = line[0]
            weight,s,conflict,h,excess,exit_t,p,q,r,miss = map(int,line[1:])
            d = len(w)
            assert 2 <= d <= 8 and s in [-1,1] and weight == (w+w).index(w,1)
            assert conflict == int(bool(exit_t)) and h == excess
            assert bool(p and q) == bool(p and r) == (not conflict)
            assert bool(miss) == bool(conflict and p)
            if miss:
                misses[d,s][s*miss] += weight
            c = counts[d,s]
            for name, count in zip(("classes","words","exit","warning","phase23","phase46","both"),
                                   (1,weight,weight*conflict,weight*(h>0),weight*p,weight*q,weight*p*r)):
                c[name] += count
    for x in rows(S + "/scan/totals.csv"):
        c = counts[int(x["d"]), int(x["sign"])]
        assert len(c) == 7 and all(c[k] == int(x[k]) for k in c)
    for x in rows(S + "/data/first.csv"):
        if x["d"] == "all":
            c = sum((misses[i,int(x["sign"])] for i in range(2,9)),Counter())
        else:
            c = misses[int(x["d"]), int(x["sign"])]
        assert sum(c.values()) == int(x["eligible"])
        assert c == Counter({k:int(x["t"+str(k)]) for k in range(24,28)})
    print("Reweighted", sum(c["classes"] for c in counts.values()), "signed orbit rows OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require assertions. Remove -O.")
    if sys.argv[1:] not in ([], ["--orbits"]):
        raise SystemExit("Usage: python3 -B check_lineage.py [--orbits]")
    check_files()
    check_small()
    check_counting_argument()
    check_census()
    if "--orbits" in sys.argv:
        check_orbits()
