"""Lift the periodic named C2 ring to integer atom addresses and follow one occupied port."""
from functools import lru_cache

import r130_reference as native

SPLIT = {3: (1, 2), 12: (8, 4)}
MERGE = {children: parent for parent, children in SPLIT.items()}
PERIOD = 3


@lru_cache(32768)
def translate(name, offset):
    if not offset:
        return name
    if name[0] == "atom":
        return ("atom", name[1] + offset)
    return (name[0], *(translate(child, offset) for child in name[1:]))


@lru_cache(32768)
def fold(name):
    if name[0] == "atom":
        return ("atom", name[1] % PERIOD)
    if name[0] == "v":
        return native.join(fold(name[1]), fold(name[2]))
    project = native.left if name[0] == "l" else native.right
    return project(fold(name[1]))


@lru_cache(32768)
def tips(name, side):
    """Atoms whose all-left (or all-right) infinite address belongs to this vertex."""
    if name[0] == "atom":
        return (name[1],)
    if name[0] == "v":
        return tips(name[1], side) + tips(name[2], side)
    return tips(name[1], side) if name[0] == side else ()


def entry(ring, index):
    sheet, pos = divmod(index, len(ring))
    name, word = ring[pos]
    return translate(name, sheet * PERIOD), word


def advance(ring, tag, port):
    """Unwrapped F=QI. The tag is an observer index and never enters a bit rule."""
    size = len(ring)
    start = next(i for i in range(size)
                 if (ring[i-1][1], ring[i][1]) not in MERGE)
    middle = []
    index = start
    next_tag = None
    while index < start + size:
        name, word = entry(ring, index)
        other, adjacent = entry(ring, index+1)
        width = 1
        if (word, adjacent) in MERGE:
            rows = [(native.join(name, other), MERGE[word, adjacent])]
            width = 2
        elif word in SPLIT:
            a, b = SPLIT[word]
            rows = [(native.left(name), a), (native.right(name), b)]
        else:
            rows = [(name, word)]
        if tag is not None and (tag-index) % size < width:
            source = index + (tag-index) % size
            assert ring[source % size][1] & port
            child = next(j for j, (_, value) in enumerate(rows) if value & port)
            next_tag = len(middle) + child, (tag-source) // size
        middle.extend(rows)
        index += width
    output = []
    for j, (name, word) in enumerate(middle):
        other, adjacent = entry(middle, j+1)
        output.append((native.join(native.right(name), native.left(other)),
                       (word & 10) | (adjacent & 5)))
    if tag is None:
        return tuple(output), None
    pos, sheet = next_tag
    return tuple(output), pos + sheet*len(middle) - int(port in (1, 4))


def read(ring, tag, atom, side):
    for index, (name, word) in enumerate(ring):
        for address in tips(name, side):
            sheet, residue = divmod(address, PERIOD)
            if residue == atom:
                met = tag is not None and tag % len(ring) == index
                return word, sheet + tag // len(ring) if met else None
    raise AssertionError("Material address disappeared")


def trajectory(words, port, horizon, tag=0, verify=False):
    ring = native.named(words)
    plain = ring
    rows = []
    for t in range(horizon+1):
        if verify:
            assert native.equal(tuple((fold(u), word) for u, word in ring), plain)
            if tag is not None:
                assert ring[tag % len(ring)][1] & port
        rows.append((ring, tag))
        if t < horizon:
            ring, tag = advance(ring, tag, port)
            if verify:
                plain = native.forward(plain, (1,-1))
    return rows


def finite_meter(words, port, horizon, copies, origin, detector):
    """Independent check on a finite cover using the native I,Q and labelled blocks."""
    ring = native.named(words * copies)
    tag = 0
    rows = []
    for t in range(horizon+1):
        def meter(address):
            atom, side = address
            readings = [v for v in tips(ring[tag][0], side) if v % PERIOD == atom]
            assert len(readings) <= 1
            detector_word = next(w for u,w in ring if atom in tips(u, side))
            return detector_word, readings[0] // PERIOD if readings else None
        rows.append((meter(origin), meter(detector)))
        if t == horizon:
            break
        name, word = ring[tag]
        prev, prev_word = ring[tag-1]
        following, next_word = ring[(tag+1) % len(ring)]
        if word in SPLIT:
            first, _ = SPLIT[word]
            name = (native.left if first & port else native.right)(name)
        elif (prev_word, word) in MERGE:
            name = native.join(prev, name)
        elif (word, next_word) in MERGE:
            name = native.join(name, following)
        middle = native.interact(ring, (1,-1))
        index = next(i for i, (u, _) in enumerate(middle) if u == name)
        tag = (index - int(port in (1, 4))) % len(middle)
        ring = native.transport(middle, 2)
        assert ring[tag][1] & port
    return rows
