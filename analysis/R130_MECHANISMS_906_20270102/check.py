"""Test classical trajectories, cyclic return and the two-step charge from outside."""
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from core import (Tape, first_length_change, hx, margin_roundtrip, not_injective_without_tape,
                  orbit, parse, realise, rewrite, second_step, step, witness)
from charge import charges, delta2
from stream import charge_minus, charge_plus

PUBLISHED = {
    "221/328": (15, 2, 14, False, "A84"),
    "906/20B": (6, 3, 2, False, "70B"),
    "1200/2000": (4, 3, 1, False, "4800"),
    "1200/1300": (8, 3, 4, False, "4800"),
    "1200/0200": (4, None, None, True, None),
    "1212/0202": (2, None, None, True, None),
    "1200/1000": (4, None, None, True, None),
}

# Admission is not the event. Ticks are classical length changes.
EVENTS = {
    "328": {"S": (2, 14), "G": (2, 74)},
    "128": {"S": (3, 1), "G": (18, 1)},
    "308": {"S": (2, 2), "G": (2, 2)},
    "320": {"S": (2, 5), "G": (2, 17)},
    "228": {"S": (None, None), "G": (None, None)},
}
ADMISSION = {"328": (2, 14), "128": (3, 1), "308": (2, 2),
             "320": (2, 5), "228": (None, None)}


def image(upper, lower, sign, law):
    b, w = step(parse(upper), parse(lower), sign, law)
    return hx(b) + "/" + hx(w), len(b) - len(upper)


def walk(law, steps):
    b, w = parse("221"), parse("328")
    out = {}
    for t in range(steps + 1):
        plus = first_length_change(b, w, 1, law)
        minus = first_length_change(b, w, -1, law)
        out[t] = (hx(b) + "/" + hx(w), plus["tick"], minus["tick"])
        b, w = step(b, w, -1, law)
    return out


def same_ring(x, y):
    """Only one shift, shared by both rows. Preserve the cyclic orientation."""
    a, b = x
    c, d = y
    n = len(a)
    if not n or not (n == len(b) == len(c) == len(d)):
        return False
    return any(a == c[k:] + c[:k] and b == d[k:] + d[:k] for k in range(n))


def check_return():
    initial = parse("80C"), parse("381")
    back = step(*initial, -1, "S")
    forth = step(*back, 1, "S")
    assert back == (parse("023"), parse("103"))
    assert forth == (parse("0C8"), parse("813"))
    assert initial != forth and same_ring(initial, forth)
    assert not same_ring(initial, (forth[0], initial[1]))
    starts = 0
    unequal = 0
    for n in (1, 2):
        for word in product(range(16), repeat=2*n):
            x = list(word[:n]), list(word[n:])
            starts += 1
            for law in ("S", "G"):
                p = step(*x, 1, law)
                m = step(*x, -1, law)
                assert same_ring(x, step(*p, -1, law)), (law, x, p)
                assert same_ring(x, step(*m, 1, law)), (law, x, m)
                if n == 2 and law == "S":
                    unequal += len(p[0]) != len(m[0])
    assert starts == 65792 and unequal == 1796
    print("cyclic return", starts, "starts x 2 laws x 2 orders, S n=2 unequal first lengths", unequal)


def check_pairs():
    for sign in (-1, 1):
        for pair, merged in (("12", "3"), ("84", "C")):
            assert rewrite(parse(pair), [0, 0], sign) == (parse(merged), [0])
            assert rewrite(parse(merged), [0], sign) == (parse(pair), [0, 0])
            for low in ([0, 1], [1, 0]):
                assert rewrite(parse(pair), low, sign) == (parse(pair), low)
        for pair in ("14", "82"):
            assert rewrite(parse(pair), [0, 0], sign) == (parse(pair), [0, 0])


def check_charge():
    # Six raw sites give five transported nodes on a linear negative ray.
    prefix = [(2, 2), (4, 0), (12, 0), (0, 0), (8, 1), (1, 1)]
    sites = prefix + [(2, 3), (0, 0)]
    assert charge_minus(prefix, "S") == 0
    assert charge_minus(sites[:7], "S") == 1
    for n in (7, 8):
        b, w = map(list, zip(*sites[:n]))
        assert charges(b, w, -1, "S")[1] == 1
        for law in ("S", "G"):
            for sign, read, width in ((1, charge_plus, 6), (-1, charge_minus, 7)):
                q = charges(b, w, sign, law)
                assert sum(q) == delta2(b, w, sign, law)
                for i, value in enumerate(q):
                    window = [sites[(i+j-1) % n] for j in range(width)]
                    assert read(window, law) == value, (window, sign, law, value)


def main():
    if not __debug__:
        raise RuntimeError("Run check.py with assertions enabled")
    check_pairs()
    check_charge()
    check_return()
    for key, (period, plus, minus, locked, wit) in PUBLISHED.items():
        upper, lower = key.split("/")
        info = orbit(parse(upper), parse(lower))
        got = witness(parse(upper), parse(lower), info)
        assert info["period"] == period and info["first_plus"] == plus
        assert info["first_minus"] == minus and info["locked"] is locked
        assert (None if got is None else got["upper"]) == wit
        if got:
            fired = realise(got["upper"], lower, info["first_plus"], got["kind"])
            assert fired["ok"], (key, fired)
            assert fired["delta"] == (1 if got["kind"] == "split" else -1)
    opened = witness(parse("1200"), parse("0000"))
    assert opened["kind"] == "forward_pair" and opened["tick"] == 1
    state, delta = image("1200", "0000", 1, "S")
    assert state == "804/000" and delta == -1
    state, delta = image("1200", "0000", 1, "G")
    assert state == "804/000" and delta == -1
    assert image("125A", "0002", 1, "S") == ("D0E/002", -1)
    assert image("4A58", "0200", 1, "S") == ("F12/200", -1)
    for low, laws in EVENTS.items():
        info = orbit(parse("221"), parse(low))
        assert (info["first_plus"], info["first_minus"]) == ADMISSION[low]
        assert info["locked"] is (low == "228")
        if low == "228":
            assert info["period"] == 3
        for law, (tp, tm) in laws.items():
            got_p = first_length_change(parse("221"), parse(low), 1, law, 80)
            got_m = first_length_change(parse("221"), parse(low), -1, law, 80)
            assert (got_p["tick"], got_m["tick"]) == (tp, tm), (low, law, got_p, got_m)
    slow = walk("S", 12)
    fast = walk("G", 72)
    assert slow[0] == ("221/328", 2, 14)
    assert slow[6] == ("221/813", 8, 8)
    assert slow[12] == ("221/310", 14, 2)
    assert fast[0] == ("221/328", 2, 74)
    assert fast[36] == ("221/813", 38, 38)
    assert fast[72] == ("221/310", 74, 2)
    assert all((p, m) == (2 + t, 14 - t) for t, (_, p, m) in slow.items())
    assert all((p, m) == (2 + t, 74 - t) for t, (_, p, m) in fast.items())
    n2 = second_step(2)
    assert n2["step1_matches_mu"]
    assert [n2[k]["sum2"] for k in ("plus_S", "minus_S", "plus_G", "minus_G")] == [1472, 1472, 1022, 1528]
    assert n2["gap_same_G"] == 506 and n2["gap_mixed_minusG_plusS"] == 56
    assert n2["gap_same_G_by_class"] == {"growth": 510, "still": -4, "shrink": 0}
    assert margin_roundtrip([(1, 5, 7), (5, 5, 8), (2, 4, 7)])
    assert not_injective_without_tape()
    gate = Tape()
    gate.forward(1, 5, 7)
    gate.nodes[-1] = 9
    try:
        gate.inverse()
        raise AssertionError("mismatch must refuse")
    except RuntimeError:
        pass
    assert len(gate.tape) == 1 and gate.nodes == [9]
    print("ok doors, merge sign -1, events, origin flip, n=2 same-law gap 506, tape kept")


if __name__ == "__main__":
    main()
