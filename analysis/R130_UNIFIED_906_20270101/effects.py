"""Finite internal response cubes. See EFFECTS.md for signs and observation times."""
import csv
import json
from contextlib import ExitStack
from functools import lru_cache, partial
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd

if not __package__:  # Also support launching this file by path.
    import sys
    directory = Path(__file__).resolve().parent
    sys.path.insert(0, str(directory.parent))
    __package__ = directory.name
from .kernel import WORDS, crossings

FULL, OLD = "VQmrDWRFI", "VQDWRF"
CHANNELS = "J U minus_Bc minus_Bw minus_merge minus_hidden".split()
METRICS = (["length"] + CHANNELS +
           "E splits c13 c31 writes radiation trigger delta_length trigger_step".split())
KEYS = "game word sign lower step".split()
TOL = 1e-10
STEPS = 9
CUTS = 24
N0 = 24


class Checks:
    def __init__(self):
        self.errors = {}

    def __call__(self, key, residual):
        maximum = float(np.max(np.abs(residual)))
        if not np.isfinite(maximum) or maximum > TOL:
            raise ValueError(f"{key}: maximum absolute residual {maximum}, limit {TOL}")
        self.errors[key] = max(maximum, self.errors.get(key, 0.0))


def transport_counts(upper, sign, check):
    """Track only occupied ports on a fixed ring. Compare with the index formula."""
    word = np.array([int(c, 16) for c in upper])
    a, b = (word & 5) != 0, (word & 10) != 0
    series = []
    for _ in range(STEPS):
        if sign < 0:
            b = np.roll(b, -1)
        series.append(np.count_nonzero(a & b))
        if sign > 0:
            a = np.roll(a, -1)
    check("fixed_E", np.array(series) - [crossings(upper, sign, t) for t in range(1, STEPS + 1)])
    return np.cumsum(series)


def read_cube(source, check):
    """Align the complete input by key before averaging, irrespective of CSV row order."""
    frame = pd.read_csv(source, dtype={"lower": str}, float_precision="round_trip")
    axes = {"word": ["A", "B"], "sign": [1, -1], "lower": ["328", "B20"],
            "mask": range(1 << len(FULL)), "cut": range(CUTS), "j": range(STEPS)}
    shape = tuple(map(len, axes.values()))
    total = int(np.prod(shape))
    if len(frame) != total:
        raise ValueError(f"Expected {total} observations, got {len(frame)}")
    offset = np.zeros(total, dtype=np.int64)
    for name, levels in axes.items():
        rank = pd.Categorical(frame[name], categories=levels).codes
        if rank.min() < 0:
            raise ValueError(f"Invalid coordinate in {name}")
        offset *= len(levels)
        offset += rank
    if not (np.bincount(offset, minlength=total) == 1).all():
        raise ValueError("Repeated or missing observation")
    index = np.empty_like(offset)
    index[offset] = np.arange(total)

    def column(name):
        series = frame[name].to_numpy(dtype=float)[index].reshape(shape)
        if not np.isfinite(series).all():
            raise ValueError(f"Nonfinite {name}")
        return series

    check("norm", column("norm") - 1)
    if (column("nodes") < 1).any():
        raise ValueError("Empty representation of the state")
    trigger = column("trigger")
    check("trigger_bounds", trigger - np.clip(trigger, 0, 1))
    for sign, start, key in ((0, 0, "forward"), (1, 1, "reverse")):
        writes = column("writes")[:, sign]
        check(key + "_writes_bounds", writes - np.clip(writes, 0, np.arange(STEPS) + start))
    length = column("length")
    increment = np.diff(length, axis=-1, prepend=N0)
    check("raw_length_step", increment - column("splits") + column("M"))
    check("raw_length_channels", increment - column("J") - column("U") + column("Bc")
          + column("Bw") + column("M") + column("Vhidden"))
    off = np.s_[:, :, :, :(1 << FULL.index("I"))]
    check("geometry_off_length", length[off] - N0)
    # 328 and B20 differ only in initial radiation. Excluding r makes them identical.
    no_r = (np.arange(shape[3]) & (1 << FULL.index("r"))) == 0
    events = "J U Bc Bw M Vhidden splits c13 c31 trigger".split()
    out = np.empty(shape[:-2] + (STEPS, len(METRICS)))
    for k, name in enumerate(("length J U Bc Bw M Vhidden E splits c13 c31 "
                              "writes rad trigger delta_length trigger").split()):
        if name == "E":
            # At I=1 use the ledger. At I=0 count actual occupied port crossings.
            out[..., k] = out[..., 1]
            for h, word in enumerate("AB"):
                for s, sign in enumerate((1, -1)):
                    out[h, s, :, :256, :, k] = transport_counts(WORDS[word], sign, check)
            e_full = out[:, :, :, -1, :, k]
            check("full_E", np.diff(e_full, axis=-1, prepend=0.)
                  - column("J")[:, :, :, -1].mean(axis=-2))
            continue
        data = increment if name == "delta_length" else column(name)
        check("no_r_pair", data[:, :, 1, no_r] - data[:, :, 0, no_r])
        if name in events:
            check("geometry_off_events", data[off])
        x = data.mean(axis=-2)
        if name in events and METRICS[k] != "trigger_step":
            x = x.cumsum(axis=-1)
        out[..., k] = -x if METRICS[k].startswith("minus_") else x
    check("mean_length_channels", out[..., 0] - N0 - out[..., 1:7].sum(-1))
    check("mean_length_step", np.diff(out[..., 0], axis=-1, prepend=N0) - out[..., -2])
    return out, length


def transform(x, direction):
    """Apply Möbius (-1) or zeta (+1) transform to the leading binary mask axis."""
    y = x.copy(order="C")
    for bit in range(len(x).bit_length() - 1):
        block = y.reshape(-1, 2, 1 << bit, *x.shape[1:])
        block[:, 1] += direction * block[:, 0]
    return y


@lru_cache(None)
def basis(n):
    """Tally orders once. Cross-check all counts against the closed form."""
    size = 1 << n
    counts = [[0] * size for _ in range(n)]
    for perm in permutations(range(n)):
        before = 0
        for i in perm:
            counts[i][before] += 1
            before |= 1 << i
    shares = np.zeros((n, size))
    for i, row in enumerate(counts):
        for m, freq in enumerate(row):
            if m & (1 << i):
                expected = 0
                shares[i, m] = 1 / m.bit_count()
            else:
                expected = factorial(n) // (n * comb(n - 1, m.bit_count()))
            if freq != expected:
                raise ArithmeticError("Incorrect predecessor multiplicity")
    return np.array(counts) / factorial(n), shares


class Effects(NamedTuple):
    terms: np.ndarray
    phi: np.ndarray
    direct: np.ndarray
    alone: np.ndarray
    last: np.ndarray
    low: np.ndarray
    high: np.ndarray


def decompose(x, check):
    """Scalar, vector or tensor outcomes. The first dimension indexes masks."""
    x = np.asarray(x, dtype=float)
    n = len(x).bit_length() - 1
    if n < 1 or len(x) != 1 << n:
        raise ValueError("A complete binary cube is required")
    weights, shares = basis(n)
    terms = transform(x, -1)
    check("inverse", transform(terms, 1) - x)
    phi = np.einsum("im,m...->i...", shares, terms)
    direct, alone, last, low, high = (np.empty_like(phi) for _ in range(5))
    for i in range(n):
        bg = np.flatnonzero(weights[i])
        marginal = x[bg | (1 << i)] - x[bg]
        direct[i] = np.einsum("m,m...->...", weights[i, bg], marginal)
        alone[i], last[i] = marginal[0], marginal[-1]
        low[i], high[i] = marginal.min(0), marginal.max(0)
    check("two_methods", phi - direct)
    check("closure", phi.sum(0) - (x[-1] - x[0]))
    check("range", np.maximum(np.maximum(low - phi, phi - high), 0))
    return Effects(terms, phi, direct, alone, last, low, high)


def internal_effects(x, check):
    result = decompose(x, check)
    for key, y in (("term", result.terms[1:]), ("player", result.phi),
                   ("alone", result.alone), ("last", result.last)):
        check(key + "_channels", y[..., 0] - y[..., 1:7].sum(-1))
        check(key + "_timing", np.diff(y[..., 0], axis=1, prepend=0.) - y[..., -2])
        check(key + "_trigger", np.diff(y[..., -3], axis=1, prepend=0.) - y[..., -1])
    return result


def label(game, mask):
    return "".join(c for i, c in enumerate(game) if mask & (1 << i)) or "base"


def restriction(game, blocks, fixed=0):
    """Indices embedding a smaller cube, and the induced map on term supports."""
    masks = [sum(1 << game.index(c) for c in b) for b in blocks]
    if (fixed + sum(masks) != (1 << len(game)) - 1
            or sum(map(len, blocks)) + fixed.bit_count() != len(game)):
        raise ValueError("Incomplete partition")
    embed = [fixed + sum(b for i, b in enumerate(masks) if s & (1 << i))
             for s in range(1 << len(masks))]
    image = [sum(1 << i for i, b in enumerate(masks) if s & b)
             for s in range(1 << len(game))]
    return np.array(embed), np.array(image)


def verify_restriction(terms, support, reduced_terms, key, check):
    reduced = np.zeros_like(reduced_terms)
    np.add.at(reduced, support, terms)
    check(key, reduced - reduced_terms)


def contrast(x, sign, lower):
    """First axes of x correspond to sign (1,-1) and preparation (328,B20)."""
    z = x[0] - x[1] if sign == "diff" else x[int(sign == -1)]
    return z[1] - z[0] if lower == "diff" else z[int(lower == "B20")]


HEADERS = {
    "coalitions": ["mask", "name", *METRICS, "cut_min_length", "cut_max_length"],
    "terms": ["mask", "name", "order", *METRICS],
    "shapley": "metric player phi phi_orders alone last low high".split(),
    "grouped": "metric player grouped sum_individual difference alone last low high".split(),
    "orders": "metric order count net absolute positive negative".split(),
    "summary": "metric base full change singles joint largest_term coefficient".split(),
    "pair": "m r D I count changed average minimum maximum min_mask min_cut max_mask max_cut".split(),
    "N9": (["base", "full", "change", "singles", "joint"] + ["phi_" + c for c in FULL]
           + ["grouped_WR", "phi_W_plus_R", "cut_min_full", "cut_max_full"]),
}


def paired_lengths(lengths, writer):
    """Ranges over individual cuts and all 32 settings of V,Q,W,R,F."""
    masks = np.arange(1 << len(FULL))
    for w, word in enumerate("AB"):
        for s, sign in enumerate((1, -1)):
            delta = lengths[w, s, 1] - lengths[w, s, 0]
            for flags in product((0, 1), repeat=4):
                active = np.ones(len(masks), dtype=bool)
                for bit, flag in zip("mrDI", flags):
                    active &= ((masks >> FULL.index(bit)) & 1) == flag
                chosen = masks[active]
                block = delta[chosen].reshape(-1, STEPS)
                for t, values in enumerate(block.T, 1):
                    low, high = values.argmin(), values.argmax()
                    writer((FULL, word, sign, "diff", t, *flags, len(values),
                            np.count_nonzero(np.abs(values) > TOL), values.mean(),
                            values[low], values[high], chosen[low // CUTS], low % CUTS,
                            chosen[high // CUTS], high % CUTS))


def write_case(case, x, lengths, result, writers, check):
    game = case[0]
    terms, phi, direct, alone, last, low, high = result
    expected_gap = np.zeros_like(phi[..., 1])
    if "I" in game:
        expected_gap[game.index("I")] = -x[0, :, METRICS.index("E")]
    check("player_E_minus_J", phi[..., METRICS.index("E")] - phi[..., 1] - expected_gap)
    groups = game.replace("WR", "X")
    groups = ["WR" if c == "X" else c for c in groups]
    embed, support = restriction(game, groups)
    merged, grouped, _, first_g, last_g, low_g, high_g = internal_effects(x[embed], check)
    verify_restriction(terms, support, merged, "grouped_terms", check)
    summed = np.stack([phi[[game.index(c) for c in b]].sum(0) for b in groups])
    check("grouped_total", (grouped - summed).sum(0))

    order = np.array([m.bit_count() for m in range(len(x))])
    names = [label(game, m) for m in range(len(x))]
    counts = np.bincount(order)
    signed = []
    for k in range(1, len(game) + 1):
        block = terms[order == k]
        signed.append((block.sum(0), np.abs(block).sum(0),
                       np.maximum(block, 0).sum(0), np.minimum(block, 0).sum(0)))
    net = np.stack([s[0] for s in signed])
    singles, joint = net[0], net[1:].sum(0)
    check("by_order", singles + joint - (x[-1] - x[0]))
    check("singles", singles - alone.sum(0))
    mixed = np.flatnonzero(order >= 2)
    largest = mixed[np.argmax(np.abs(terms[mixed]), axis=0)]
    cut_min, cut_max = lengths.min(axis=1), lengths.max(axis=1)
    check("contrast_cut_mean", lengths.mean(axis=1) - x[..., 0])
    for t in range(STEPS):
        row = (*case, t + 1)
        for m in range(len(x)):
            writers["coalitions"]((*row, m, names[m], *x[m, t], cut_min[m, t], cut_max[m, t]))
            writers["terms"]((*row, m, names[m], order[m], *terms[m, t]))
        for j, metric in enumerate(METRICS):
            key = (*row, metric)
            for i, player in enumerate(game):
                writers["shapley"]((*key, player, phi[i, t, j], direct[i, t, j],
                                    alone[i, t, j], last[i, t, j], low[i, t, j], high[i, t, j]))
            for i, player in enumerate(groups):
                a, b = grouped[i, t, j], summed[i, t, j]
                writers["grouped"]((*key, player, a, b, a - b, first_g[i, t, j],
                                    last_g[i, t, j], low_g[i, t, j], high_g[i, t, j]))
            for k, values in enumerate(signed, 1):
                writers["orders"]((*key, k, counts[k], *(v[t, j] for v in values)))
            m = largest[t, j]
            coeff = terms[m, t, j]
            name = names[m] if abs(coeff) > TOL else ""
            v = (x[0, t, j], x[-1, t, j], x[-1, t, j] - x[0, t, j], singles[t, j], joint[t, j])
            writers["summary"]((*key, *v, name, coeff))
            if t == STEPS - 1 and metric == "length":
                wr = groups.index("WR")
                by_player = dict(zip(game, phi[:, t, j]))
                writers["N9"]((*row, *v, *(by_player.get(c, "") for c in FULL),
                               grouped[wr, t, j], summed[wr, t, j], cut_min[-1, t], cut_max[-1, t]))


def run(source, outdir):
    """Write all tables and a JSON audit to outdir. Raise on any failed check."""
    target = Path(outdir)
    target.mkdir(parents=True, exist_ok=True)
    check = Checks()
    values, lengths = read_cube(source, check)
    embed, support = restriction(FULL, ["V", "Q", "mrD", "W", "R", "F"], 1 << FULL.index("I"))
    rows = {name: 0 for name in HEADERS}

    def write(name, writer, row):
        writer.writerow(row)
        rows[name] += 1

    with ExitStack() as stack:
        writers = {}
        for name, fields in HEADERS.items():
            f = stack.enter_context((target / f"effects_{name}.csv").open("w", newline="", encoding="utf-8"))
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(KEYS + fields)
            writers[name] = partial(write, name, writer)
        paired_lengths(lengths, writers["pair"])
        for h, word in enumerate("AB"):
            cache = {}
            cases = product((1, -1, "diff"), ("328", "B20", "diff"))
            for sign, lower in sorted(cases, key=lambda pair: "diff" in pair):
                x = contrast(values[h], sign, lower)
                y = contrast(lengths[h], sign, lower)
                for game, data, cuts in ((FULL, x, y), (OLD, x[embed], y[embed])):
                    result = internal_effects(data, check)
                    if game == FULL:
                        full_terms = result.terms
                    else:
                        verify_restriction(full_terms, support, result.terms, "projection_terms", check)
                    if sign != "diff" and lower != "diff":
                        cache[game, sign, lower] = result.phi
                    else:
                        by_case = np.array([[cache[game, s, l] for l in ("328", "B20")]
                                            for s in (1, -1)])
                        check("contrast_phi", result.phi - contrast(by_case, sign, lower))
                    write_case((game, word, sign, lower), data, cuts, result, writers, check)
    report = {"input_rows": int(lengths.size), "rows": rows, "absolute_tolerance": TOL,
              "max_abs": check.errors, "permutations": {str(n): factorial(n) for n in (5, 6, 8, 9)}}
    (target / "effects_checks.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.source, args.outdir), indent=2))
