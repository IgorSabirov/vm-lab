"""Both non-implications for the event counter E. Run against compiled src/."""
import hybrid

if not __debug__:
    raise RuntimeError("Enable assertions")
for word, x, expected in (("3000", "0000", 1), ("4000", "1000", 0)):
    ring = hybrid.Space(word)
    start = ring.init(0, "0000")
    assert "".join(str((v >> 2) & 3) for v in start[1]) == x
    _, event = hybrid.forward_structure(ring, *start)
    assert event[3] == expected
    rows = list(hybrid.propagate(ring, start, 1, "minus", 1024, N=1))
    assert len(rows) == 2 and all(r[7] == expected for r in rows)
    print(f"m={word}, x={x}, E={event[3]}")
