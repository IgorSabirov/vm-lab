"""Check the Q7 / FCC link without any influence from the Arrighi ring."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from .growth import Growth, WORDS, INDEX, C
from .q7 import Q7

REFERENCE = Path(__file__).with_name("growth_reference.csv")
SOURCE = "dbc54a4ffba21a36266a4d2744de41952bc2c8209838b80c729739f755e54583"
RUNS = (10119, 10231, 11014, 11028)


def _require(test, why):
    if not test:
        raise AssertionError(why)


def _digest(rows, dtype):
    return hashlib.sha256(np.asarray(rows, dtype=dtype).tobytes()).hexdigest()


def _fields_digest(values):
    # Source quadratures are printed with 13 significant digits.
    return _digest(np.rint(1.e9 * np.asarray(values)), "<i8")


def _archive_row(z, run):
    """Read original observations and independently rebuild the last marked grid."""
    stem = "runs/" + str(run)
    meta = z.read(stem + ".run").decode().split(",")
    trace = np.loadtxt(io.BytesIO(z.read(stem + ".q")), delimiter=",")
    table = np.loadtxt(io.BytesIO(z.read(stem + ".csv")), delimiter=",")
    _require(trace.shape[0] == 128 and table.shape == (128*7, 11), "source rows")
    _require(list(map(int, meta[6:11])) == [128, 1, 1, 1, 1], "source controls")
    _require(int(meta[4]) == 7 and int(meta[3]) == 0, "source mask or feed")
    rows = np.column_stack((trace[:, 2], table[:, 3].reshape(-1, 7),
                            table[:, 4].reshape(-1, 7)))
    name = stem + ".ev"
    raw = z.read(name) if name in z.namelist() else gzip.decompress(z.read(name + ".gz"))
    sites = set()
    for line in raw.splitlines():
        ident, step, g, op, x, y, height = map(int, line.split(b","))
        _require(ident == run and 0 <= step <= 128 and op in (-1, 0, 1), "source event")
        key = (g, x, y, height)
        if op == -1:
            sites.remove(key)
        else:
            _require(key not in sites, "source collision")
            sites.add(key)
    _require(len(sites) == int(meta[14]), "source mass")
    return dict(run=run, radius=int(meta[5]), word=WORDS[int(meta[1])],
                first=int(meta[11]), first_mass=int(meta[12]), contacts=int(meta[13]),
                mass=int(meta[14]), max_height=max(int(v) for v in meta[18::2]),
                edge_max=meta[15], observations_sha256=_digest(rows, "<i4"),
                fields_sha256=_fields_digest(trace[:, 5:17]),
                geometry_sha256=_digest(sorted(sites), "<i4"))


def source_rows(path):
    """Optional verification from the original archive. No extraction or code execution."""
    with open(path, "rb") as stream:
        _require(hashlib.file_digest(stream, "sha256").hexdigest() == SOURCE, "source SHA")
    with ZipFile(path) as z:
        return [_archive_row(z, run) for run in RUNS]


def _trial(ref):
    word = ref["word"]
    q7 = Q7(radius=int(ref["radius"]))
    _require(q7.words == WORDS and np.max(np.abs(q7.C - C)) < 1e-14, "mode or word order")
    plus, minus = q7.initial(word), q7.initial(word)
    direct, opposite = Growth(INDEX[word]), Growth(INDEX[word])
    counts, fields = [], []
    edge = norm_error = conjugate_error = 0.
    try:
        for tick in range(1, 129):
            q = q7.q(plus)
            load, obs = direct.step(q)
            other, negative = opposite.step(q7.q(minus))
            _require(obs == negative and obs["step"] == tick, ("growth", tick))
            _require(np.max(np.abs(load - other)) < 1e-13, ("load", tick))
            counts.append((obs["reflected"], *obs["mass7"], *obs["height7"]))
            fields.append(np.r_[q, load])
            plus = q7.evolve(plus, .0125, load)
            minus = q7.evolve(minus, -.0125, other)
            edge = max(edge, q7.edge(plus))
            conjugate_error = max(conjugate_error, float(np.max(np.abs(minus-plus.conj()))))
            norm_error = max(norm_error, abs(float(np.vdot(plus, plus).real)-1.),
                             abs(float(np.vdot(minus, minus).real)-1.))
        for key in ("first", "first_mass", "contacts", "mass", "max_height"):
            _require(obs[key] == int(ref[key]), (key, obs[key], ref[key]))
        _require(_digest(counts, "<i4") == ref["observations_sha256"], "128-packet counters")
        _require(_fields_digest(fields) == ref["fields_sha256"], "quadratures or loads")
        _require(direct.digest() == opposite.digest() == ref["geometry_sha256"], "FCC geometry")
        _require(abs(edge-float(ref["edge_max"])) < 1e-11, "boundary weight")
        _require(norm_error < 1e-10 and conjugate_error < 1e-11, "Q7 propagation")
        return dict(run=int(ref["run"]), word=word, radius=q7.radius, packets_per_sign=128,
                    first=obs["first"], mass=obs["mass"], edge_max=edge,
                    max_norm_error=norm_error, max_conjugate_error=conjugate_error)
    finally:
        direct.close()
        opposite.close()


def run(archive=None):
    """Run the four original preparations for both signs under identical feeding."""
    with REFERENCE.open(encoding="utf-8", newline="") as src:
        refs = list(csv.DictReader(src))
    _require(tuple(int(r["run"]) for r in refs) == RUNS, "reference run IDs")
    if archive is not None:
        _require([{k: str(v) for k, v in r.items()} for r in source_rows(archive)] == refs,
                 "reference archive")
    return dict(archive_checked=archive is not None, runs=[_trial(r) for r in refs])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    print(json.dumps(run(parser.parse_args().archive), indent=2))
