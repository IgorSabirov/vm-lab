"""Published doors, witnesses and one-bit openings. No kit required."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from core import earliest, lifts, orbit, parse, realise, witness

PUBLISHED = {
    "221/328": (15, 2, 14, False, "A84"),
    "906/20B": (6, 3, 2, False, "70B"),
    "1200/2000": (4, 3, 1, False, "4800"),
    "1200/1300": (8, 3, 4, False, "4800"),
    "1200/0200": (4, None, None, True, None),
    "1212/0202": (2, None, None, True, None),
    "1200/1000": (4, None, None, True, None),
}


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
    opened = [m for m in lifts(parse("1200"), parse("0200"))["moves"] if m["where"] == "lower"]
    assert len(opened) == 1 and opened[0]["word"] == "0000" and opened[0]["bit"] == 2
    assert realise(opened[0]["witness"], opened[0]["word"], opened[0]["first_plus"], opened[0]["operation"])["ok"]
    pull = earliest(parse("221"), parse("328"))
    assert pull["best"][0]["word"] == "128" and pull["best"][0]["first_minus"] == 1
    assert realise("221", "128", 3, "split")["ok"]
    print("ok", len(PUBLISHED), "doors; 0200 opens on one lower bit; 221/128 realises +3")


if __name__ == "__main__":
    main()
