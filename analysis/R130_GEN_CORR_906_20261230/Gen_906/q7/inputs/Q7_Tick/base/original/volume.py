"""A spatial lift of the pinned, named two-channel R130 on oriented lattice polygons."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import r130_reference as r130

EPS = (1, -1)
SPLITS = {3: (1, 2), 12: (8, 4)}
MERGES = {pair: label for label, pair in SPLITS.items()}
DELTAS = tuple(product((-1, 0, 1), repeat=3))
DIRECTIONS = {
    "fcc": tuple(d for d in DELTAS if sum(a*a for a in d) == 2),
    "layer": tuple(d for d in DELTAS if sum(a*a for a in d) == 2 and sum(d) == 0),
    "cubic": tuple(d for d in DELTAS if sum(a*a for a in d) == 1),
}

@lru_cache(maxsize=65536)
def neighbors(p, lattice):
    return frozenset(tuple(a+b for a,b in zip(p,d)) for d in DIRECTIONS[lattice])

@lru_cache(maxsize=65536)
def faces(p, q, lattice):
    if q not in neighbors(p, lattice):
        return ()
    return tuple(sorted(neighbors(p, lattice) & neighbors(q, lattice)))

def face_options(p, q, lattice, fixed):
    candidates = faces(p, q, lattice)
    if fixed and candidates:
        # A directed material normal, with a fixed lab-frame tie break. Ignore occupation here.
        return (max(candidates, key=lambda x: (sum(x), x)),)
    return candidates

@dataclass(frozen=True)
class Ring:
    named: tuple
    sites: tuple

    def key(self):
        return r130.canonical(self.named), frozenset((name, p) for (name,_),p in zip(self.named,self.sites))

def graph_key(rings):
    return tuple(r.key() for r in rings)

def make_ring(symbols, sites, tag):
    assert len(symbols) == len(sites) >= 3
    return Ring(tuple((('atom', (tag, j)), s) for j,s in enumerate(symbols)), tuple(sites))

def admissible(rings, lattice):
    sites = [site for ring in rings for site in ring.sites]
    return (len(sites) == len(set(sites)) and all(
        len(r.sites) >= 3 and all(r.sites[(i+1)%len(r.sites)] in neighbors(p, lattice)
                              for i,p in enumerate(r.sites)) for r in rings))

def transport(ring, phase, inverse=False):
    # Dual slots are indexed by a bond endpoint, alternating between the two endpoints.
    # The incoming phase of the inverse equals the outgoing phase of the forward map.
    shift = phase
    sites = ring.sites[shift:] + ring.sites[:shift]
    return Ring(r130.transport(ring.named, 2, inverse), sites)

def blocks(ring):
    word = r130.word(ring.named)
    n = len(word)
    merges = {i for i,v in enumerate(word) if (v,word[(i+1)%n]) in MERGES}
    ends = {(i+1)%n for i in merges}
    start = next(i for i in range(n) if i not in ends)
    offset = 0
    while offset < n:
        i = (start+offset)%n
        size = 2 if i in merges else 1
        yield i, size
        offset += size

def placements(ring, occupied, lattice, fixed):
    original = ring.sites
    n = len(original)
    target = r130.interact(ring.named, EPS)
    if len(target)<3:
        return
    slots = []
    for i,size in blocks(ring):
        origin = original[i]
        end = original[(i+size)%n]
        slots.append((origin,))
        if size==2:
            # The reverse split must be able to insert exactly this deleted site.
            if original[(i+1)%n] not in face_options(origin,end,lattice,fixed):
                return
        elif ring.named[i][1] in SPLITS:
            choices = tuple(p for p in face_options(origin,end,lattice,fixed) if p not in occupied)
            if not choices:
                return
            slots.append(choices)
    for sites in product(*slots):
        if len(set(sites))==len(sites):
            yield Ring(target,sites)

def interaction(rings, lattice, fixed):
    occupied = frozenset(p for r in rings for p in r.sites)
    for candidate in product(*(placements(r,occupied,lattice,fixed) for r in rings)):
        if admissible(candidate,lattice):
            yield candidate

def step(rings, phase=0, lattice="fcc", fixed=False, inverse=False):
    """All admissible full steps. Empty result means the required move is blocked."""
    if not admissible(rings,lattice):
        raise ValueError("invalid initial polygons")
    if inverse:
        pulled = tuple(transport(r,phase,True) for r in rings)
        yield from ((result,1-phase) for result in interaction(pulled,lattice,fixed))
    else:
        for intermediate in interaction(rings,lattice,fixed):
            yield tuple(transport(r,phase) for r in intermediate),1-phase

def reversible_tick(rings, phase, direction, lattice="fcc"):
    """Optional total dynamics for the fixed-face lift. Turn round if the partial step is blocked."""
    results = list(step(rings,phase,lattice,True,inverse=(direction==-1)))
    if not results:
        return rings,phase,-direction
    (rings,phase), = results
    return rings,phase,direction
