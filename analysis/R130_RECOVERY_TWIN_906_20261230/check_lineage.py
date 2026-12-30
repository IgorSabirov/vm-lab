"""Check the counts in LINEAGE.md without importing any of the three solvers."""
import csv
import hashlib
import json
import re
from collections import Counter
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")


def check_sources():
    links = json.loads((ROOT / "lineage.json").read_text())["links"]
    assert len(links) == 76 and len({x["target"] for x in links}) == 50
    assert sum("blob" in item for item in links) == 35
    for item in links:
        buf = (ROOT / item["target"]).read_bytes()
        if "blob" in item:
            header = f"blob {len(buf)}".encode("ascii") + bytes(1)
            assert hashlib.sha1(header + buf).hexdigest() == item["blob"], item
        else:
            assert hashlib.sha256(buf).hexdigest() == item["sha256"], item
    print("76 references for 50 distinct local files match the recorded digests.")


def rows(rel):
    with (ROOT / rel).open(newline="") as f:
        return list(csv.DictReader(f))


def masks_after_shift(a, b):
    x = (a & 1) + 2 * ((a >> 2) & 1)
    y = ((b >> 1) & 1) + 2 * ((b >> 3) & 1)
    rule = (0, 2, 3, 1) if x and y else (0, 2, 1, 3)
    port = (0, 1, 4, 5)
    return format(port[rule[x]] + 2 * port[rule[y]], "X")


# Q with clockwise readout of B, followed by the contact or single colour map.
Q_L = {(a, b): masks_after_shift(int(a, 16), int(b, 16))
       for a, b in product("0123456789ABCDEF", repeat=2)}
I = {"12": "3", "84": "C", "3": "12", "C": "84"}
replace = re.compile("12|84|3|C")


def step(word):
    # The two merging patterns cannot overlap. Keep the seam outside them.
    if word[-1] + word[0] in ("12", "84"):
        word = word[-1] + word[:-1]
    z = replace.sub(lambda m: I[m.group()], word)
    return "".join(Q_L[pair] for pair in zip(z[1:] + z[0], z))


def sites(w):
    return "".join("1" if w[i - 1] == w[(i + 1) % len(w)] == "0" else "0"
                   for i in range(len(w)))


def marked(w, subset):
    z = list("".join("409010042450" if c == "0" else "409010042410" for c in w))
    for i, hit in enumerate(subset):
        if hit == "1":
            j = 12 * i + 8
            for offset, c in enumerate("C" + z[j + 2] + "010"):
                z[(j + offset) % len(z)] = c
    return "".join(z)


def profile(word):
    n = len(word)
    return [sorted(Counter((word + word)[j:j + k] for j in range(n)).values())
            for k in range(1, n + 1)]


def check_twin():
    controls = rows("Twin_906/results/controls.csv")
    seen, natural, outcomes = set(), Counter(), Counter()
    for row in controls:
        w, subset = row["layout"], row["subset"]
        assert (w, subset) not in seen
        seen.add((w, subset))
        r = subset.count("1")
        f = sum(a == b == "1" for a, b in zip(w, subset))
        assert (r, f) == (int(row["strikes"]), int(row["failures"]))
        assert (subset == sites(w)) == (row["natural"] == "1")
        if subset == sites(w):
            natural[r, f] += 1
        z = marked(w, subset)
        for t in range(9):
            assert len(z) == int(row[f"L{t}"]), (w, subset, t)
            if t < 8:
                z = step(z)
        assert int(row["L3"]) == 72 + 2*r - f and len(z) == 48 - f
        outcomes["empty" if not r else "fail" if f else "return"] += 1
    words = [format(i, "06b") for i in range(64)]
    assert seen == set(product(words, repeat=2))
    assert outcomes == {"empty": 64, "return": 665, "fail": 3367}
    assert (natural[1, 0], natural[1, 1]) == (6, 18)
    assert natural == {(int(r["strikes"]), int(r["failures"])): int(r["inputs"])
                       for r in rows("Twin_906/results/control_counts.csv")}
    candidates = []
    for n in range(3, 7):
        selected = ["".join(w) for w in product("01", repeat=n) if sites(w) == "1" + "0"*(n - 1)]
        print(n, selected)
        candidates.extend((x, y) for x, y in product(selected, repeat=2)
                          if x[0] == "0" and y[0] == "1" and x.count("0") == y.count("0")
                          and profile(x) == profile(y))
    assert candidates == [(r["binary_X"], r["binary_Y"]) for r in rows("Twin_906/results/layouts.csv")]
    assert candidates == [("001110", "100110"), ("001110", "101100")]
    data = rows("Twin_906/results/series.csv")
    by_t = {int(r["t"]): r for r in data}
    assert len(data) == 2049 and sorted(by_t) == list(range(-1024, 1025))
    assert all(int(by_t[t]["GX"]) == (t >= 5) for t in range(1025))
    assert all(by_t[t][key] == "1" for t in range(5, 1025)
               for key in ("labelsX", "TE_X", "bitsX"))
    assert (by_t[9]["n31"], by_t[9]["n31X"]) == ("6", "5")
    assert sum(int(r["GX"]) for r in data) == 1020 and all(r["GY"] == "0" for r in data)
    mixtures = rows("Twin_906/results/mixtures.csv")
    assert len(mixtures) == 4 and len({tuple(tuple(q) for q in profile(r["original"])) for r in mixtures}) == 1
    for column in ("original", "kicked"):
        words = [r[column] for r in mixtures]
        assert len({min(w[j:] + w[:j] for j in range(len(w))) for w in words}) == 4
        for i, w in enumerate(words):
            assert len(w) == 144
            assert [sum(bool(int(c, 16) & mask) for c in w) for mask in (5, 10)] == [72, 24]
            for _ in range(8):
                w = step(w)
            assert len(w) == (95 if i >= 2 and column == "kicked" else 96)
    original, image = (rows("Twin_906/mirror/" + f + "radii.csv") for f in ("", "reflected_"))
    assert len(original) == len(image) == 20
    for a, b in zip(original, image):
        assert (a["h13"], a["h31"]) == (b["h31"], b["h13"])
    print("36,864 recomputed lengths and 20 mirror rows OK.", outcomes, natural)


def check_ancestors():
    perm = rows("Recovery_906/results/permutations.csv")
    assert sum(int(r["count"]) for r in perm) == 40320
    assert {(r["in_family_A"], r["in_family_B"]): int(r["count"])
            for r in perm if r["damaged"] == "1"} == {("0", "0"): 40269, ("1", "0"): 1,
                                                       ("0", "1"): 1, ("1", "1"): 1}
    traces = rows("Recovery_906/results/trajectories.csv")
    assert len(traces) == 9220
    forward = {(r["law"], int(r["t"])): r for r in traces if r["sign"] == "1"}
    assert all(forward["G", t]["geomA"] == "1" for t in range(1, 4097))
    assert [forward["S", t]["geomA"] for t in range(7)] == list("0111110")
    pulses = rows("Opinion_906/results/anon.csv")
    for sign, first, maximum in (("1", "first_plus", 11), ("-1", "first_minus", 8)):
        trials = [r for r in pulses if r["wait_sign"] == sign]
        assert len(trials) == len({(r["X"], r["Y"]) for r in trials}) == 72
        assert all(int(r[first]) > 0 for r in trials)
        assert max(int(r["delay"]) + int(r[first]) for r in trials) == maximum
    assert (ROOT / "Opinion_906/census/periodic.csv").read_bytes() == (
        ROOT / "Opinion_906/raw/audit/periodic.csv").read_bytes()
    print("Recovery permutation counts, trajectories and Opinion delays OK.")


if __name__ == "__main__":
    check_sources()
    check_ancestors()
    check_twin()
