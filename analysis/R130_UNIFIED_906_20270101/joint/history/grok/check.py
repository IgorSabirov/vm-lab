"""Published doors, the same-law second step, and the origin on one orbit."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from core import Tape, first_length_change, hx, orbit, parse, realise, second_step, step, witness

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


def main():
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
    assert all(p + m == 16 for _, p, m in slow.values())
    assert all(p + m == 76 for _, p, m in fast.values())
    # The two signs are not inverses of each other on this segment.
    back = step(parse("80C"), parse("381"), -1, "S")
    forth = step(*back, 1, "S")
    assert hx(forth[0]) + "/" + hx(forth[1]) != "80C/381"
    n2 = second_step(2)
    assert n2["step1_matches_mu"]
    assert [n2[k]["sum2"] for k in ("plus_S", "minus_S", "plus_G", "minus_G")] == [1472, 1472, 1022, 1528]
    assert n2["gap_same_G"] == 506 and n2["gap_mixed_minusG_plusS"] == 56
    assert n2["gap_same_G_by_class"] == {"growth": 510, "still": -4, "shrink": 0}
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
