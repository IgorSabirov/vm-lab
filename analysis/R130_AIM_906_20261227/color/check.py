"""Exact checks for COLOR_SU3.md. Run python3 -B color/check.py without -O."""
import csv
import json
from itertools import permutations, product
from pathlib import Path

import Color_Bit_906 as cb

if not __debug__:
    raise RuntimeError("Assertions are required")
AIM = Path(__file__).resolve().parents[1] / "Aim_906"
INPUT = AIM / "Triple_906/base/inputs"


def rows(path):
    with path.open(encoding="utf8", newline="") as fp:
        return list(csv.DictReader(fp))


def classify():
    # Count permutations independently of the fixed-pi run in Color_Bit_906.
    idx = range(3)
    weight = (1, 1, 2)
    nonzero, zero, keep = [], [], []
    for v in product((-1, 0, 1), repeat=9):
        h = [v[k:k+3] for k in range(0, 9, 3)]
        if h != list(zip(*h)) or any(1 in r and -1 in r for r in h):
            continue  # symmetric, so the row test covers columns as well
        for pi in permutations(idx):
            if all(h[i][pi[j]] == -h[j][pi[i]] for i, j in product(idx, repeat=2)):
                (nonzero if any(v) else zero).append((h, pi))
                if any(v) and all(weight[i] == weight[pi[i]] for i in idx):
                    keep.append((h, pi))
    assert (len(nonzero), len(zero), len(keep)) == (6, 6, 2)
    (h, pi), = [p for p in keep if p[0][0][0] == 1]
    assert pi == (1, 0, 2)
    assert [p for p in permutations(idx) if all(p[pi[i]] == pi[p[i]] for i in idx)] == [
        (0, 1, 2), (1, 0, 2)]
    print("All pi: nonzero=6 zero=6 nonzero weight-preserving=2")
    return h, pi


def algebra(h, pi):
    C = (1, 2, 3)
    g = {(a, b): h[a-1][pi[b-1]] for a, b in product(C, repeat=2)}
    assert {p: v for p, v in g.items() if v} == {(1, 2): 1, (2, 1): -1}
    w = {c: h[c-1][c-1] % 3 for c in C}
    assert list(w.values()) == [1, 2, 0] and sum(w.values()) % 3 == 0
    # Exponents of D are exact mod 3. The vacuum is outside the three types.
    proj = {c: 1 - h[c-1][c-1] ** 2 for c in C}
    assert proj == {1: 0, 2: 0, 3: 1}
    # q = sqrt(3) lambda_8. Use only integers, including for the Cartan Gram matrix.
    diag = [h[i][i] for i in range(3)]
    q = [3*x*x-2 for x in diag]
    assert q == [1, 1, -2] == [1-3*proj[c] for c in C]
    assert sum(q) == sum(diag) == sum(a*b for a, b in zip(diag, q)) == 0
    assert sum(x*x for x in diag) == 2 and sum(x*x for x in q) == 6
    assert all(x % 3 == 1 for x in q)
    print("H, sqrt(3) lambda_8: trace Gram diag(2,6), q mod 3 = (1,1,1)")
    for a, b in product(C, repeat=2):
        assert abs(g[a, b]) + proj[a]*proj[b] == int((w[a]+w[b]) % 3 == 0)
    checked = 0
    for length in range(1, 9):
        for word in product(C, repeat=length):
            edges = list(zip(word, word[1:] + word[:1]))
            # 2/sqrt(3) times the imaginary part of Tr(A S A^-1 S^-1)
            scaled = sum((0, 1, -1)[(w[b]-w[a]) % 3] for a, b in edges)
            assert scaled == 3*sum(g[p] for p in edges)
            assert len(set(word)) == 3 or scaled == 0
            checked += 1
    assert checked == 9840
    print("R135: 9840 cyclic words, lengths 1..8, exact trace identity PASS")
    return g, {0: 0, **proj}


def compare_launches():
    zs = sorted(cb.starts())
    for (m, letters), name in zip(cb.PREP, ("single", "double"), strict=True):
        config = json.loads((INPUT / (name + ".json")).read_text())
        assert config == {k: v for k, v in m.items() if k != "onset"}
        def label(z):
            return (cb.key(z), cb.charge(z)) if name == "single" else cb.key(z)
        table = dict(zip(sorted(set(map(label, zs))), map(int, letters), strict=True))
        observed = {''.join(format(x, 'X') for x in z): table[label(z)] for z in zs}
        expected = {r['Z']: int(r['class']) for r in rows(INPUT / (name + "_starts.csv"))}
        assert len(observed) == 12630 and observed == expected
        print(name, "12630/12630 initial labels and all four words matched")


def aim(g, indicator):
    seen = set()
    for r in rows(AIM / "data/joint/closed_detail.csv"):
        if r["id"] != "19":
            continue
        d, u, v = (int(r[k]) for k in ("sign", "u", "v"))
        flip = abs(g[u, v])
        assert int(r["action"]) == flip
        assert r["M_path"][6] == r["med"]
        assert indicator[int(r["med"])] == 1-flip
        seen.add((d, u, v))
    assert seen == set(product((1, -1), (1, 2), (1, 2)))
    print("Aim 19: action = abs(g), N6 = 1 - abs(g), 8/8 cases")
    seen = set()
    for r in rows(AIM / "gate_rho/data/marker24.csv"):
        if r["test"] != "actual":
            continue
        i = int(r["class"])
        n = [indicator[int(c)] for c in r["colors_0_to_10"]]
        assert ''.join(map(str, n)) == r["N_0_to_10"]
        bit = ''.join(str((1-n[t-2]) * (n[t-1] | n[t])) for t in range(4, 11))
        assert bit == r["word"] == cb.PREP[0][0]["words"][i]
        seen.add((int(r["sign"]), i))
    assert seen == set(product((1, -1), range(4)))
    print("Aim 24: single, 28/28 bits per direction, vacuum handled separately")


if __name__ == "__main__":
    aim(*algebra(*classify()))
    compare_launches()
    cb.run()  # Rebuild both charged conflict tests and both Vlasov directions.
