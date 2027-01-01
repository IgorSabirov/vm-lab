"""Generate a complete, deterministic transition table for the lower ring."""
import argparse
from array import array
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent / "Horizon906"
sys.path.insert(0, str(ROOT / "src"))
from proof import F, P, H
from rings import charge

if not __debug__:
    raise RuntimeError("Run without -O or PYTHONOPTIMIZE")

HEADER = "n,word,F,P,M,C,R,H,dC,dR,support,support_F,T,T_rot\n"


def pack(word):
    value = 0
    for letter in word:
        value = (value << 4) | letter
    return value


def periods(n, step, refs):
    """Trace each indexed orbit once and record its first return up to rotation."""
    size = 16**n
    # In a fixed width, integer order agrees with lexicographic digit order.
    top = 4 * (n - 1)
    representative = array("I", [0]) * size
    for i in range(size):
        w = best = i
        for _ in range(n - 1):
            w = ((w & 15) << top) | (w >> 4)
            if w < best:
                best = w
        representative[i] = best
    exact = array("I", [0]) * size
    cyclic = array("I", [0]) * size
    for start in range(size):
        if exact[start]:
            continue
        orbit = []
        current = start
        t_rot = 0
        while True:
            orbit.append(current)
            current = step[current]
            if not t_rot and representative[current] == representative[start]:
                t_rot = len(orbit)
            if current == start:
                break
        t = len(orbit)
        assert t_rot and t % t_rot == 0
        for i in orbit:
            exact[i], cyclic[i] = t, t_rot
    # Each cyclic state contributes once, even if its spatial period is short.
    populations = Counter(exact), Counter(cyclic[i] for i in range(size) if i == representative[i])
    for ignore, counts in enumerate(populations):
        ref = refs[n, bool(ignore)]
        assert sum(counts.values()) == ref["states"]
        assert counts[1] == ref["fixed"]
        assert counts == {int(t): int(t) * k for t, k in ref["period_counts"].items()}
    for i in range(size):
        rot = ((i & 15) << top) | (i >> 4)
        assert step[rot] == ((step[i] & 15) << top) | (step[i] >> 4)
        assert exact[rot] == exact[i] and cyclic[rot] == cyclic[i]
    return exact, cyclic


def emit(n, target, refs):
    size = 16**n
    step, projection = array("I"), array("I")
    m, c, r, h, mask = (bytearray() for _ in range(5))
    seen = bytearray(size)
    for word in product(range(16), repeat=n):
        next_id = pack(F(word))
        assert not seen[next_id]
        seen[next_id] = 1
        step.append(next_id)
        projection.append(pack(P(word)))
        low, contacts, high = charge(word)
        m.append(low)
        c.append(contacts)
        r.append(high)
        h.append(H(word))
        bits = 0
        for x in word:
            bits = 2 * bits + bool(x)
        mask.append(bits)
    assert len(step) == size and all(seen)
    exact, cyclic = periods(n, step, refs)
    changes = 0
    for i, j in enumerate(step):
        p = projection[i]
        dc, dr = c[j] - c[i], r[j] - r[i]
        assert m[i] == m[j] and h[i] == h[j] and dc == dr
        assert projection[j] == step[p] and projection[p] == p and mask[p] == mask[i]
        assert r[i] - r[p] == h[i] and m[p] == m[i] and c[p] == c[i]
        assert (i == j) == (exact[i] == 1)
        changes += int(dc != 0)
        target.write(f"{n},{i:0{n}X},{j:0{n}X},{p:0{n}X},{m[i]},{c[i]},{r[i]},{h[i]},"
                     f"{dc},{dr},{mask[i]:0{n}b},{mask[j]:0{n}b},{exact[i]},{cyclic[i]}\n")
    print(f"n={n} rows={size} nonzero_dC_dR={changes}", flush=True)
    return size


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New CSV file (ASCII, LF)")
    args = parser.parse_args()
    clocks = json.loads((ROOT / "results" / "clocks.json").read_text(encoding="utf-8"))
    refs = {(r["n"], r["rotations_ignored"]): r for r in clocks}
    assert len(clocks) == len(refs) == 10
    with args.output.open("x", encoding="ascii", newline="") as stream:
        stream.write(HEADER)
        total = sum(emit(n, stream, refs) for n in range(1, 6))
    assert total == 1_118_480
    digest = hashlib.sha256()
    with args.output.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    print(f"rows={total} bytes={args.output.stat().st_size} sha256={digest.hexdigest()}")


if __name__ == "__main__":
    main()
