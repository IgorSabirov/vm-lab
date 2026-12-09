"""Reproduce the R140 record and postselection tests in exact arithmetic (Python 3)."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

from inputs.graph_engine import forward, named, transport

BASE = Path(__file__).resolve().parent
INPUT = BASE / "inputs"
OUT = BASE / "results"
A = (3, 3, 3, 2, 2, 2, 2, 2)
B = (2, 2, 2, 2, 3, 3, 3, 2)
ZERO = (0, 0)
ONE = (1, 0)


def load_json(name):
    return json.loads((INPUT / name).read_text())


def add(z, w):
    return (z[0] + w[0], z[1] + w[1])


def times(z, w):
    a, b = z
    c, d = w
    return (a*c - b*d, a*d + b*c)


def real_dot(z, w):
    return z[0]*w[0] + z[1]*w[1]


def add_to(table, key, z):
    table[key] = add(table.get(key, ZERO), z)


def freeze(node):
    return tuple(map(freeze, node)) if isinstance(node, list) else node


def rooted(graph):
    return min(graph[k:] + graph[:k] for k in range(len(graph)))


@lru_cache(None)
def alternatives(graph):
    return rooted(transport(graph, 2)), rooted(forward(graph, (1, -1)))


def replay_histories(data):
    x = rooted(named(tuple(data["initial_word"])))
    paths = {((), x): ONE}
    for _ in range(data["steps"]):
        next_paths = {}
        for (history, graph), z in paths.items():
            for out, c in zip(alternatives(graph), (ONE, (0, 1))):
                add_to(next_paths, (history + (len(out),), out), times(z, c))
        paths = next_paths
    endpoints = [freeze(g) for g in data["named_endpoints"]]
    indices = {graph: i for i, graph in enumerate(endpoints)}
    archived = {tuple(b["lengths"]): {i: (re, im) for i, re, im in b["amplitudes"]}
                for b in data["branches"]}
    actual = defaultdict(dict)
    for (record, graph), z in paths.items():
        if z != ZERO:
            actual[record][indices[graph]] = z
    assert dict(actual) == archived
    assert len(archived) == 92 and len(indices) == 40
    return x, endpoints, archived


def length_records(table, endpoints):
    # Independent records of the eight length readings. Single-cell overlap
    # is 1 for the same reading and lambda for any two distinct readings.
    coefficients = defaultdict(Counter)
    for a, va in table.items():
        for b, vb in table.items():
            d = sum(x != y for x, y in zip(a, b))
            for ix in va.keys() & vb.keys():
                coefficients[len(endpoints[ix])][d] += real_dot(va[ix], vb[ix])
    for degree in range(9):
        total = sum(row[degree] for row in coefficients.values())
        assert total == (256 if degree == 0 else 0)
    assert table[A] == {19: (-1, 1)} and table[B] == {19: (1, -1)}
    different = [k+1 for k, (a, b) in enumerate(zip(A, B)) if a != b]
    masks = []
    for mask in product((False, True), repeat=8):
        steps = [k+1 for k, kept in enumerate(mask) if kept]
        overlap = int(set(steps).isdisjoint(different))
        masks.append(dict(recorded_steps=" ".join(map(str, steps)),
                          overlap=overlap, I2=str(-F(overlap, 64)),
                          union=str(F(1-overlap, 64))))
    assert sum(m["overlap"] for m in masks) == 4
    write_csv("record_masks.csv", masks)
    write_csv("length_polynomials.csv",
              [dict(length=s, **{f"lambda_{k}": row[k] for k in range(9)}, denominator=256)
               for s, row in sorted(coefficients.items())])
    mean = [sum(s*row[k] for s, row in coefficients.items()) for k in range(9)]
    assert mean == [811, 0, 12, 0, 12, 0, 16, -4, 0]
    return dict(histories=len(table), endpoints=len(endpoints), differing_steps=different,
                masks_preserving=4, masks_distinguishing=252, original_pair_I2="-1/64",
                independent_cells_I2="-lambda^6/64", pair_union="(1-lambda^6)/64",
                mean_length_independent_cells_numerators=mean, denominator=256)


def state_layers(x):
    # Exact numerator at time t with denominator 2**t. For idle == moved the
    # weights sum to 1 after normalization, fixing the time-branch phase.
    layers = [{x: ONE}]
    for _ in range(8):
        new = {}
        for graph, z in layers[-1].items():
            for out, c in zip(alternatives(graph), ((1, -1), (1, 1))):
                add_to(new, out, times(z, c))
        layers.append({g: z for g, z in new.items() if z != ZERO})
    return layers


def readout(layers, s, t, weight):
    # Real part of <psi_s|weight|psi_t>, sufficient for real control amplitudes.
    return F(sum(real_dot(z, layers[t].get(g, ZERO))*weight(g)
                 for g, z in layers[s].items()), 2**(s+t))


def inner(layers, s, t):
    real = readout(layers, s, t, lambda _: 1)
    imag = sum(times((z[0], -z[1]), layers[t].get(g, ZERO))[1]
               for g, z in layers[s].items())
    return real, F(imag, 2**(s+t))


def controlled_test(layers, t, weight):
    s, u = t+1, t+2
    base, a, b = [readout(layers, k, k, weight) for k in (t, s, u)]
    g = readout(layers, s, u, lambda _: 1)
    q = readout(layers, s, u, weight)
    joint0 = (9*a + 4*b)/25
    i2 = -12*q/25
    p0, p1 = F(13, 25), (13-12*g)/25
    return dict(input=base, one=a, two=b, cross=q, I2_at_1=i2,
                accepted_joint_at_0=joint0, acceptance_at_0=p0, acceptance_at_1=p1,
                selected_at_0=joint0/p0, selected_at_1=(joint0+i2)/p1)


def native_test(x, endpoints, archive):
    layers = state_layers(x)
    for t in range(9):
        assert inner(layers, t, t) == (1, 0)
    # At t=8 the omitted phase in the fixed-duration history export is exp(-2 pi i)=1.
    for i, g in enumerate(endpoints):
        z = ZERO
        for row in archive.values():
            z = add(z, row.get(i, ZERO))
        assert times((16, 0), z) == layers[8].get(g, ZERO)
    assert set(layers[8]) <= set(endpoints)
    sectors = {"all": lambda g: 1, "length_3": lambda g: len(g) == 3,
               "other_lengths": lambda g: len(g) != 3, "size": len,
               "initial_named_graph": lambda g: g == x}
    rows = []
    for t in range(1, 7):
        for label, obs in sectors.items():
            rows.append(dict(input_step=t, observable=label, **controlled_test(layers, t, obs)))
    write_csv("native_witnesses.csv", rows)
    result = {r["observable"]: r for r in rows if r["input_step"] == 4}
    p = result["length_3"]
    assert inner(layers, 5, 6) == ZERO
    assert (p["input"], p["one"], p["two"], p["cross"]) == (F(5,16), F(5,16), F(19,64), -F(1,64))
    assert (p["selected_at_0"], p["selected_at_1"]) == (F(4,13), F(67,208))
    assert result["other_lengths"]["I2_at_1"] == -p["I2_at_1"] == -F(3,400)
    assert result["all"]["I2_at_1"] == 0 and p["acceptance_at_1"] == p["acceptance_at_0"]
    threshold = (p["input"]-p["selected_at_0"])/(p["selected_at_1"]-p["selected_at_0"])
    assert threshold == F(1,3)
    assert result["size"]["selected_at_1"] == F(1219,416) > result["size"]["input"] == F(43,16)
    assert result["initial_named_graph"]["selected_at_0"] == result["initial_named_graph"]["selected_at_1"] == F(1,52)
    assert all(inner(layers, 3, t) == ZERO for t in (4, 5, 6))
    histogram = []
    for size in range(1, 6):
        test = controlled_test(layers, 4, lambda g: len(g) == size)
        change = test["selected_at_1"] - test["selected_at_0"]
        histogram.append(dict(size=size, recorded=test["selected_at_0"],
                              coherent=test["selected_at_1"], change=change))
    assert [r["change"] for r in histogram] == [F(3,208)*v for v in (1,-2,1,0,0)]
    assert sum(r["size"]*r["change"] for r in histogram) == 0
    variance_gain = sum(r["size"]**2*r["change"] for r in histogram)
    assert variance_gain == F(3,104)
    write_csv("native_length_distribution.csv", histogram)
    # A relative pi phase changes the sign of the detected interference.
    phase_flip = (p["accepted_joint_at_0"]-p["I2_at_1"])/p["acceptance_at_1"]
    assert phase_flip == F(61,208)
    # Summing the selected and orthogonal control ports must give the incoherent
    # channel with original branch probabilities 3/5 and 2/5, for every eta.
    for row in rows:
        other_diag = 6*(row["one"]+row["two"])/25
        other_cross = 12*row["cross"]/25
        assert row["I2_at_1"] + other_cross == 0
        assert row["accepted_joint_at_0"] + other_diag == (3*row["one"]+2*row["two"])/5
    return dict(input_step=4, accepted_steps=[5,6], length3_threshold=threshold,
                P_accept=F(13,25), before=F(5,16), fully_coherent=F(67,208),
                max_gain=F(1,104), I2_total=0, I2_length3=F(3,400),
                I2_other_lengths=-F(3,400), return_to_step3=0,
                initial_graph_return_coherent_or_recorded=F(1,52),
                variance_gain=variance_gain, length3_after_phase_flip=phase_flip)


def packet_check():
    with (INPUT / "c1_orbit.csv").open() as file:
        sizes = [int(row["vertices"]) for row in csv.DictReader(file)]
    width = 32
    norm = comb(2*width, width)
    def packet(k):
        return [comb(width, j-k) if k <= j <= k+width else 0 for j in range(width+4)]
    ref, inserted, u, v = map(packet, range(4))
    def dot(a, b, weight):
        return F(sum(x*y*w for x,y,w in zip(a,b,weight)), norm)
    identity = [1]*len(u)
    g = dot(u,v,identity)
    r = [dot(ref,a,identity) for a in (inserted,u,v)]
    def boundary(x, a, b, c):
        return (9*a+4*b-13*x)/(12*(c-x*g))
    size_threshold = boundary(dot(inserted,inserted,sizes), dot(u,u,sizes),
                              dot(v,v,sizes), dot(u,v,sizes))
    return_threshold = boundary(r[0]**2, r[1]**2, r[2]**2, r[1]*r[2])
    assert size_threshold == F(64277373013892657839,66628140390732786048)
    assert return_threshold == F(147389,147896)
    return dict(width=width, size_threshold=size_threshold, reference_threshold=return_threshold)


def h6_controls():
    h6 = load_json("h6_extract.json")
    by_case = {(case["preparation"],case["phase"]): case for case in h6["field"]}
    published = by_case["published_c","0"]["selected_pair"]
    phased = by_case["phase_sensitive_control","pi/2"]
    assert published["I2"] == "-1/128"
    assert F(published["mu_A"]) + F(published["mu_B"]) + F(published["I2"]) == F(published["P19"])
    assert (phased["selected_pair"]["I2"],phased["wrong_same_M"]["I2"]) == ("-1/128","1/128")
    assert h6["observer"] == {"sector_I2":"-1/128","arm_I2":"0"}
    return dict(published=published["I2"], phase_control=phased["selected_pair"]["I2"],
                wrong_same_M=phased["wrong_same_M"]["I2"], **h6["observer"])


def write_csv(name, rows):
    with (OUT/name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUT.mkdir(exist_ok=True)
    for name, sha in {"HISTORIES.json":"6b0c85bf5cc008cf21442dcd6fb4777155dc079f",
                      "graph_engine.py":"f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951"}.items():
        raw = (INPUT/name).read_bytes()
        assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\x00"+raw).hexdigest() == sha
    x, endpoints, archive = replay_histories(load_json("HISTORIES.json"))
    summary = dict(r140_pair=length_records(archive, endpoints),
                   native_time_control=native_test(x, endpoints, archive),
                   orbit_packet=packet_check(), archived_h6=h6_controls())
    rendered = json.dumps(summary, default=str, ensure_ascii=False, indent=2)
    (OUT/"summary.json").write_text(rendered+"\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
