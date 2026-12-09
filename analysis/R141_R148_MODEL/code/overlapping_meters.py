"""Sequential measurements on an alternating ring of independent R140 shape pairs."""
import argparse
import cmath
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import asin, pi
from pathlib import Path
import sys

import numpy as np

from independent_target import PHI, TOL, engine, native, port, r, root, write


def shift(graph, direction):
    return root(r.transport(graph, 2, inverse=direction < 0))


def swap_directions(graph):
    return root(tuple((name, (w & 3) | ((w & 4) << 1) | ((w & 8) >> 1)) for name, w in graph))


def cross_swap(graph):
    # Q06 exchanges a1 at i with a2 at i+1 on the instantaneous directed ring.
    return root(tuple((name, (w & 10) | (4 if graph[i-1][1] & 1 else 0)
                         | (1 if graph[(i+1) % len(graph)][1] & 4 else 0))
                      for i, (name, w) in enumerate(graph)))


@lru_cache(None)
def encode(bits):
    if len(bits) < 4 or len(bits) % 2:
        raise ValueError("The periodic layout requires an even number of sites, at least four.")
    graph = native.named((1, 2, 8, 4) * (len(bits) // 2))
    coarse = {native.domain(2*j) for j, fine in enumerate(bits) if not fine}
    return engine["flip_named"](graph, coarse)


@lru_cache(None)
def mark(graph, sender_colour):
    if sender_colour == 0:  # a2 at i ^= a1 at i-1
        return write(graph, 4)
    # a2 at i ^= b2 at i-1, using only R130 transport and uniform Q06 gates.
    shifted = shift(swap_directions(graph), -1)
    marked = cross_swap(write(cross_swap(shifted), 8))
    return swap_directions(shift(marked, 1))


@lru_cache(None)
def flip(graph, site):
    return engine["flip_named"](graph, {native.domain(2*site)})


@lru_cache(None)
def neighbour_flip(graph, target, size):
    sender = (target-1) % size
    held = mark(graph, sender % 2)
    return mark(flip(held, target), sender % 2)


@lru_cache(None)
def read_frame(graph):
    # Uniform onsite b2 ^= a1, synthesized from Q, W8 and inverse Q.
    return shift(write(shift(graph, 1), 8), -1)


def verify_primitives(size, q06=None):
    for bits in product((0, 1), repeat=size):
        graph = encode(bits)
        if q06:
            assert cross_swap(graph) == root(q06.cross_swap(graph))
            assert swap_directions(graph) == root(q06.direction_swap(graph))
            assert write(graph, 8) == root(q06.flip_from_neighbour(graph))
            assert write(graph, 4) == root(q06.direction_swap(
                q06.flip_from_neighbour(q06.direction_swap(graph))))
            middle = shift(swap_directions(graph), -1)
            assert mark(graph, 1) == root(q06.direction_swap(shift(root(q06.cross_swap(
                q06.flip_from_neighbour(q06.cross_swap(middle)))), 1)))
        for colour, mask in enumerate((1, 8)):
            direct = root(tuple((name, w ^ (4 if graph[i-1][1] & mask else 0))
                                for i, (name, w) in enumerate(graph)))
            assert mark(graph, colour) == direct and mark(direct, colour) == graph
        assert read_frame(read_frame(graph)) == graph
        for target in range(size):
            partner = list(bits)
            partner[target] ^= bits[(target-1) % size]
            assert neighbour_flip(graph, target, size) == encode(tuple(partner))
            assert port(read_frame(graph), 2*target+1, "r", 8) == 1-bits[target]


def xor_route(source, target, size):
    """Adjacent clockwise CNOTs. The four sweeps restore every intermediate site."""
    edges = [(source+j+1) % size for j in range((target-source) % size)]
    assert edges
    if len(edges) == 1:
        return edges
    return edges + edges[-2::-1] + edges[1:] + edges[-2:0:-1]


def routed_xor(source, target, size):
    return [("xor", j, 0) for j in xor_route(source, target, size)]


def programs(site, size, angle):
    """Every address and angle is fixed before preparation. No logical bit is queried."""
    left, right = (site-1) % size, (site+1) % size
    right_into_left = routed_xor(right, left, size)
    left_into_right = routed_xor(left, right, size)
    half = [("controlled", site, -angle/2)]
    # Left holds l, then l XOR r, then r. Finally restore both flanks.
    relabel = right_into_left + left_into_right + right_into_left
    rotation = ([("coin", site, angle)] + half + right_into_left + half
                + left_into_right + right_into_left + half + list(reversed(relabel)))
    parity = routed_xor(left, site, size) + routed_xor(right, site, size)
    return rotation, parity


def inverse(program):
    return [(op, site, -angle) for op, site, angle in reversed(program)]


def run(state, program, size):
    for op, site, angle in program:
        if op == "xor":
            state = {neighbour_flip(g, site, size): c for g, c in state.items()}
            continue
        phase = cmath.exp(-2j*angle)
        keep, turn = (1+phase)/2, (1-phase)/2
        out = defaultdict(complex)
        for g, amplitude in state.items():
            other = flip(g, site) if op == "coin" else neighbour_flip(g, site, size)
            if other == g:
                out[g] += amplitude
            else:
                out[g] += keep*amplitude
                out[other] += turn*amplitude
        state = {g: c for g, c in out.items() if abs(c) > 1e-14}
    return state


def measure(state, site, size, angle, click=True):
    rotation, parity = programs(site, size, angle)
    program = rotation + parity
    moved = run(state, program, size)
    output = {}
    for graph, amp in moved.items():
        held = read_frame(graph)
        if port(held, 2*site+1, "r", 8) == click:
            output[read_frame(held)] = amp
    return run(output, inverse(program), size)


def code(size, periodic):
    return [bits for bits in product((0, 1), repeat=size)
            if all(not (l and rbit) for l, rbit in zip(bits, bits[1:]))
            and not (periodic and bits[0] and bits[-1])]


def donor(paths, site):
    expected = np.zeros((len(paths), len(paths)))
    size = len(paths[0])
    for i, bits in enumerate(paths):
        left, centre, right = (bits[j % size] for j in (site-1, site, site+1))
        if left == right == 1:
            expected[i, i] = 1
        if left == right == 0:
            partner = list(bits)
            partner[site] ^= 1
            index = paths.index(tuple(partner))
            expected[i, i] = PHI**(-2 if centre else -1)
            expected[index, i] = -PHI**-1.5
    return expected


def coordinates(state, index, phases, input_column):
    vector = np.zeros(len(index), complex)
    for graph, amp in state.items():
        row = index[graph]  # Any residual mark, changed name, or forbidden word fails here.
        vector[row] = phases[row].conjugate()*amp*phases[input_column]
    return vector


def certify(size, periodic, angle):
    paths = code(size, periodic)
    graphs = [encode(b) for b in paths]
    index = {g: j for j, g in enumerate(graphs)}
    phases = [1j**sum(b) for b in paths]
    sites = list(range(size) if periodic else range(1, size-1))
    matrices = {}
    residuals = []
    def check(a, b):
        residuals.append(float(np.max(np.abs(a-b))))
        np.testing.assert_allclose(a, b, atol=TOL, rtol=0)

    for site in sites:
        target = donor(paths, site)
        for click in (True, False):
            outputs = [measure({g: 1}, site, size, angle, click) for g in graphs]
            matrix = np.column_stack([coordinates(v, index, phases, k) for k, v in enumerate(outputs)])
            check(matrix, target if click else np.eye(len(paths))-target)
            if click:
                matrices[site] = matrix
                check(matrix@matrix, matrix)
    pairs = [(i, j) for i in sites for j in sites if (j-i) % size in (1, size-1)]
    disjoint = [(i, j) for i in sites for j in sites if i < j and (j-i) % size not in (1, size-1)]
    for i, j in disjoint:
        check(matrices[i]@matrices[j], matrices[j]@matrices[i])
    for i, j in pairs:
        check(matrices[i]@matrices[j]@matrices[i], PHI**-2*matrices[i])
        for col, g in enumerate(graphs):
            state = {g: 1}
            for site in (i, j, i):
                state = measure(state, site, size, angle)
            check(coordinates(state, index, phases, col), PHI**-2*matrices[i][:,col])
    return dict(logical_sites=size, atoms=2*size, periodic=periodic, dimension=len(paths),
                instruments=len(sites), ordered_neighbours=len(pairs), distant_pairs=len(disjoint),
                consecutive_named_columns=len(pairs)*len(paths),
                max_entry_error_below_1e_13=max(residuals)<1e-13)


def coherent_histories(angle):
    # Vacuum eigenvector at zero flanks, and a forced vacuum with flanks 11.
    size, sites = 4, (1, 2, 1)
    paths = code(size, False)
    index = {encode(bits): j for j, bits in enumerate(paths)}
    phases = np.array([1j**sum(bits) for bits in paths])
    vacuum = np.zeros(len(paths))
    forced = np.zeros(len(paths))
    vacuum[paths.index((0,0,0,0))] = PHI**-0.5
    vacuum[paths.index((0,1,0,0))] = -1/PHI
    forced[paths.index((1,0,1,0))] = 1
    state = (vacuum+forced)/np.sqrt(2)
    initial = {g: phases[j]*state[j] for g, j in index.items() if state[j]}
    outcomes = []
    for flags in product((False, True), repeat=3):
        named = initial
        expected = state
        for site, click in zip(sites, flags):
            named = measure(named, site, size, angle, click)
            proj = donor(paths, site)
            expected = (proj if click else np.eye(len(paths))-proj)@expected
        actual = np.array([named.get(g,0)*phases[j].conjugate() for g,j in index.items()])
        assert set(named).issubset(index)
        np.testing.assert_allclose(actual, expected, atol=TOL, rtol=0)
        outcomes.append(float(np.vdot(actual,actual).real))
    assert abs(sum(outcomes)-1) < TOL
    selected = measure(initial, sites[0], size, angle)
    after = np.array([selected.get(g,0)*phases[j].conjugate() for g,j in index.items()])
    recover = abs(np.vdot(state,after))**2
    which = sum(abs(np.vdot(state,part)*np.vdot(part,after))**2 for part in (vacuum,forced))
    assert abs(recover-1)<TOL and abs(which-.5)<TOL
    return dict(bits_order="000 through 111, outcomes of left-right-left",
                probabilities=[round(x,12) for x in outcomes],
                coherent_recovery=round(float(recover),12), which_case_record=round(float(which),12))


def controls(angle):
    size, i, j = 4, 1, 2
    rows = []
    for bits in ((0,0,0,0), (0,0,0,1), (1,0,1,0)):
        def history(t):
            state = {encode(bits): 1}
            weights = []
            for site in (i, j, i):
                state = measure(state, site, size, t)
                weights.append(sum(abs(v)**2 for v in state.values()))
            return [round(weights[1]/weights[0], 12), round(weights[2]/weights[0], 12)]
        gold, quarter = history(angle), history(pi/4)
        assert abs(gold[0]-PHI**-2)<TOL and abs(gold[1]-PHI**-4)<TOL
        rows.append(dict(path="".join(map(str,bits)), gold=gold, pi_over_four=quarter))
    assert [x["pi_over_four"][0] for x in rows] == [.25, .5, .5]
    # Omitting the parity route makes the two single-bit projectors differ from the donor.
    paths = code(4, False)
    mismatch = []
    for bits in paths:
        rotation, _ = programs(i, size, angle)
        g = encode(bits)
        moved = run({g:1}, rotation, size)
        prob = sum(abs(v)**2 for h,v in moved.items() if port(read_frame(h),2*i+1,"r",8))
        k = paths.index(bits)
        if abs(prob-donor(paths,i)[k,k])>TOL:
            mismatch.append("".join(map(str,bits)))
    assert mismatch
    return dict(conditional_right_then_both=rows, missing_parity_wrong_diagonals=mismatch,
                clockwise_xor_counts={str(n):dict(Counter(op for seq in programs(1,n,angle)
                                            for op,_,_ in seq)) for n in (4,6,8)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--q06-directory", type=Path)
    args = parser.parse_args()
    q06 = None
    if args.q06_directory is not None:
        sys.path.insert(0, str(args.q06_directory.resolve()))
        import register as q06
    theta = asin(1/PHI)
    for n in (4,6,8):
        verify_primitives(n, q06)
    reports = [certify(4, False, theta)]
    reports.extend(certify(n, True, theta) for n in (4,6,8))
    print(json.dumps(dict(primitive_inputs=sum(2**n for n in (4,6,8)), checks=reports,
                          coherent_history=coherent_histories(theta), controls=controls(theta)), indent=2))
