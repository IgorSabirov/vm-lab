"""Пассивные имена портов для классического шага единого ядра 906."""
import csv
from hashlib import sha256
from pathlib import Path
from typing import NamedTuple

from .kernel import Engine

G3 = Path(__file__).with_name("inputs") / "G3.csv"
G3_SHA = "2b86b45aed48d7356ce67ed0a4462f57374a2c72d3277c739aa40fce72495a02"
# Независимый эталон PR 325, JointWrites_906/synch/tagged.py. См. TAGGED.md.
TRACE_SHA = "9f765cd86f96620844e0634674a0d29923d18a1c24a4edd7d1c43c2fed46e33c"
XY = ("00050A05A5A50A", "50A5A5A050A000")
PQ = ("0021084000000200900400", "0084021000000800600100")
DIGITS = "0123456789ABCDEF"


def word(row):
    return "".join(DIGITS[x & 15] for x in row)


def rotate(x, i):
    return x[i:] + x[:i]


def cyclic(x):
    return min(rotate(x, i) for i in range(len(x)))


def format_ops(commands):
    return " ".join("/".join(op) for op in commands)


class Frame(NamedTuple):
    state: tuple
    ports: tuple

    def colours(self):
        """Словарь A1,B1,... → 1,2,3. Вершины и порты имеют разные имена."""
        values = {}
        for (a, b), x in zip(self.ports, self.state[1], strict=True):
            if a:
                values[a] = (x & 1) + ((x & 4) >> 1)
            if b:
                values[b] = ((x & 2) >> 1) + ((x & 8) >> 2)
        return values

    def key(self):
        """Совместное вращение обеих строк и меток, без имён вершин."""
        return cyclic(tuple(zip(self.state[1], self.state[2], self.ports, strict=True)))

    def mask(self):
        return cyclic(bytes(2 * bool(a) + bool(b) for a, b in self.ports))


class _ObservedEngine(Engine):
    def rewrite(self, n, b, w, s):
        # Оба среза принадлежат одному вызову штатной операции I.
        result = super().rewrite(n, b, w, s)
        self.cuts = (n, b), result[0][:2]
        return result


def _transport(labels, sign):
    # Индексация общего ядра. При отрицательном знаке сдвигается разрез.
    pairs = zip(labels, rotate(labels, 1))
    if sign > 0:
        return tuple((v[0], u[1]) for u, v in pairs)
    return tuple((u[0], v[1]) for u, v in pairs)


class TaggedRing:
    """Метки читаются по деревьям имён вершин после физического шага."""
    def __init__(self, upper, lower=""):
        self.engine = _ObservedEngine(upper)
        state = self.engine.init(lower=lower)
        na = nb = 0
        labels = []
        for x in state[1]:
            na += bool(x & 5)
            nb += bool(x & 10)
            labels.append((f"A{na}" if x & 5 else "", f"B{nb}" if x & 10 else ""))
        self.initial = Frame(state, tuple(labels))

    def _routes(self, labels):
        H = self.engine
        (start, before), (end, after) = H.cuts
        old = dict(zip(start, labels, strict=True))
        surviving = set(end)
        split = {}
        ops = []
        # Если вершина с двумя портами исчезла, оба её ребёнка уже созданы.
        for u, x, (a, b) in zip(start, before, labels, strict=True):
            if u not in surviving and a and b:
                assert x in (3, 12)
                ops.append(("S1" if x == 3 else "S2", a, b))
                split[H.half(u, 0)] = split[H.half(u, 1)] = (a, b)
        updated = []
        for v, x in zip(end, after, strict=True):
            if v in old:
                updated.append(old[v])
            elif v in split:
                a, b = split[v]
                updated.append((a if x & 5 else "", b if x & 10 else ""))
            else:
                # half обрабатывает и случай, когда слияние восстановило старое имя.
                p, q = old[H.half(v, 0)], old[H.half(v, 1)]
                a, b = p[0] or q[0], p[1] or q[1]
                assert a and b and x in (3, 12)
                ops.append(("J1" if x == 3 else "J2", a, b))
                updated.append((a, b))
        return tuple(updated), tuple(sorted(ops))

    def step(self, frame, sign=1):
        """Возвращает новый кадр, именованные команды I и полное событие ядра."""
        state, event = self.engine.classical(frame.state, sign)
        ports = frame.ports if sign > 0 else _transport(frame.ports, sign)
        ports, ops = self._routes(ports)
        if sign > 0:
            ports = _transport(ports, sign)
        assert len(ops) == event[1] + event[2]
        assert sum(op[0][0] == "S" for op in ops) == event[1]
        assert all(bool(a) == bool(x & 5) and bool(b) == bool(x & 10)
                   for (a, b), x in zip(ports, state[1], strict=True))
        return Frame(state, ports), ops, event


def _digest(h, frame, ops, clock):
    j = next(i for i, (a, _) in enumerate(frame.ports) if a == "A1")
    upper = word(rotate(frame.state[1], j))
    tags = " ".join((a or "-") + (b or "-") for a, b in rotate(frame.ports, j))
    h.update(f"{upper}|{tags}|{format_ops(ops)}|{clock}\n".encode("ascii"))


def _g3(outdir):
    if sha256(G3.read_bytes()).hexdigest() != G3_SHA:
        raise ValueError("G3.csv differs from the verified input")
    with G3.open(newline="") as src:
        rows = list(csv.DictReader(src))
    assert len(rows) == len({row["start"] for row in rows}) == 1653
    h = sha256()
    edges = 0
    with (outdir / "tagged_g3.csv").open("w", newline="") as dst:
        table = csv.writer(dst, lineterminator="\n")
        table.writerow(["start", "sign", "period", "clock_period", "splits", "merges",
                        "tagged_return_at_72"])
        for row in rows:
            ring = TaggedRing(row["start"])
            for sign in (1, -1):
                frame = ring.initial
                schedule = row["E"][::sign]
                first = splits = merges = 0
                for k in range(72):
                    frame, ops, event = ring.step(frame, sign)
                    assert event[3] == int(schedule[k % len(schedule)])
                    _digest(h, frame, ops, event[3])
                    splits += event[1]
                    merges += event[2]
                    edges += 1
                    if not first and cyclic(word(frame.state[1])) == row["start"]:
                        first = k + 1
                assert first == int(row["P"])
                assert cyclic(word(frame.state[1])) == row["start"]
                table.writerow([row["start"], sign, first, len(schedule), splits, merges,
                                int(frame.key() == ring.initial.key())])
    if h.hexdigest() != TRACE_SHA:
        raise AssertionError(("G3 reference mismatch", h.hexdigest(), TRACE_SHA))
    return dict(g3_starts=len(rows), g3_edges=edges, g3_sha256=h.hexdigest())


def _changes(x, y):
    a, b = x.colours(), y.colours()
    return sorted(t for t in a if a[t] != b[t])


def _xy(outdir):
    with (outdir / "tagged_xy.csv").open("w", newline="") as dst:
        table = csv.writer(dst, lineterminator="\n")
        table.writerow("sign t X Y same_positions different_colours E I_X I_Y".split())
        for sign in (1, -1):
            rx, ry = map(TaggedRing, XY)
            x, y = rx.initial, ry.initial
            tape = []
            for t in range(70):
                nx, a, ex = rx.step(x, sign)
                ny, b, ey = ry.step(y, sign)
                assert ex[3] == ey[3] and len(x.ports) == len(y.ports)
                assert [op[0] for op in a] == [op[0] for op in b]
                tape.append(ex[3])
                same = cyclic(x.ports) == cyclic(y.ports)
                delta = _changes(x, y)
                if sign == 1 and t == 15:
                    assert same and delta == ["A2", "A4", "B1", "B3"]
                    assert a == (("S2", "A2", "B1"),) and b == (("S2", "A4", "B3"),)
                if sign == 1 and t == 16:
                    assert not same and not delta
                if sign == 1 and t == 24:
                    assert same and len(delta) == 8
                    assert a == (("J1", "A3", "B4"),) and b == (("J1", "A1", "B2"),)
                    assert nx.mask() != ny.mask()
                table.writerow([sign, sign*t, word(x.state[1]), word(y.state[1]), int(same),
                                " ".join(delta), ex[3], format_ops(a), format_ops(b)])
                x, y = nx, ny
            assert x.key() == rx.initial.key() and y.key() == ry.initial.key()
            assert all(rotate(tape, i) != tape for i in range(1, 70))
            if sign > 0:
                forward = tape
            else:
                assert tape == forward[::-1]
    return dict(xy_clock=70, xy_edges=280)


def _pq():
    # Внешняя перестановка слоёв в исходном срезе. Свободный ход её не вызывает.
    p, q = map(TaggedRing, PQ)
    assert word(((x & 3) << 2) | (x >> 2) for x in p.initial.state[1]) == PQ[1]
    for sign in (1, -1):
        x, y = p.initial, q.initial
        tape = []
        for t in range(1, 221):
            x, a, ex = p.step(x, sign)
            y, b, ey = q.step(y, sign)
            assert ex[3] == ey[3] and len(x.ports) == len(y.ports)
            assert [op[0] for op in a] == [op[0] for op in b]
            tape.append(ex[3])
            if t % 110 == 0:
                for z, ring in ((x, p), (y, q)):
                    assert cyclic(z.state[1]) == cyclic(ring.initial.state[1])
                    assert (z.key() == ring.initial.key()) == (t == 220)
        assert [j for j in range(1, 221) if rotate(tape, j) == tape] == [110, 220]
    return dict(pq_clock=110, pq_tagged=220)


def _cycle52(outdir):
    expected = {1: [(20, "0250F"), (41, "0B840"), (52, "F004A")],
                -1: [(11, "0B840"), (32, "0250F"), (52, "F004A")]}
    with (outdir / "tagged_cycle52.csv").open("w", newline="") as dst:
        table = csv.writer(dst, lineterminator="\n")
        table.writerow("sign t_after upper lower E I lower_reset_upper".split())
        for sign in (1, -1):
            ring = TaggedRing("F004A", "00036")
            z = ring.initial
            found = []
            for t in range(1, 53):
                nxt, ops, event = ring.step(z, sign)
                back, _, inv = ring.step(nxt, -sign)
                assert back.key() == z.key() and inv[3] == event[3]
                top, low = map(word, nxt.state[1:])
                aligned = ""
                if len(low) == 5 and "00036" in (low + low):
                    aligned = rotate(top, (low + low).index("00036"))
                    found.append((t, aligned))
                table.writerow([sign, sign*t, top, low, event[3], format_ops(ops), aligned])
                z = nxt
            assert found == expected[sign]
    return dict(cycle52=52, cycle52_edges=104)


def verify(outdir):
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    return {**_xy(outdir), **_cycle52(outdir), **_pq(), **_g3(outdir)}
