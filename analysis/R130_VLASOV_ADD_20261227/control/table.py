"""Render both finite witnesses as a CSV. Run with Python -B."""
import csv
import sys
from Control_906 import mask, word, matter, z, delta, collide, step

writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(("seed", "t", "mask", "matter", "z", "delta", "after_D", "next_mask"))
for seed in ("213", "223", "113", "123", "023", "1111212", "1111122"):
    state = mask(seed)
    last = 14 if seed == "023" else 8 if len(seed) == 7 else 4
    for t in range(last + 1):
        nxt = step(state)
        assert step(nxt, -1) == state
        writer.writerow((seed, t, word(state), word(matter(state)), word(z(state)),
                         " ".join(map(str, delta(state))), word(collide(state, 1)), word(nxt)))
        state = nxt
