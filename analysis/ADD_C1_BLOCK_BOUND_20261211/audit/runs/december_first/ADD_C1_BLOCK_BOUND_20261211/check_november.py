"""Summarize the four published two-sided R130 trajectories using Python 3."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ADD_C1_AUTHOR_REPRO_20261116"))
import ring_engine


def read_trajectory(directory, seed, direction):
    prefix = directory / f"uniform_{seed}_{direction}"
    with gzip.open(f"{prefix}_words.json.gz", "rt") as stream:
        initial = json.load(stream)["initial"]
    assert len(initial) == 100
    na = sum(symbol & 1 for symbol in initial)
    nb = sum(symbol >> 1 for symbol in initial)
    with gzip.open(f"{prefix}.csv.gz", "rb") as stream:
        raw = stream.read()
    points = []
    for t, row in enumerate(csv.DictReader(io.StringIO(raw.decode("utf-8")))):
        assert (int(row["t"]), int(row["na"]), int(row["nb"])) == (t, na, nb)
        length, entropy = int(row["L"]), float(row["S_global"])
        # log binomial(2L,p), using only p logarithms even for large rings.
        p = na + nb
        expected = math.fsum(math.log((2 * length - i) / (i + 1)) for i in range(p))
        assert math.isclose(expected, entropy, abs_tol=5e-8, rel_tol=1e-10)
        points.append((length, entropy))
    assert len(points) == 4097 and points[0][0] == len(initial)
    return initial, (na, nb), points, hashlib.sha256(raw).hexdigest()


def summarize(directory, seed):
    start, counts, forward, fhash = read_trajectory(directory, seed, "forward")
    other, other_counts, backward, bhash = read_trajectory(directory, seed, "backward")
    assert (start, counts, forward[0]) == (other, other_counts, backward[0])
    timeline = list(reversed(backward[1:])) + forward
    offset = len(backward) - 1
    min_l, min_s = map(min, zip(*timeline))
    size_min_times = [i - offset for i, (l, _) in enumerate(timeline) if l == min_l]
    entropy_min_times = [i - offset for i, (_, s) in enumerate(timeline) if s == min_s]
    assert size_min_times == entropy_min_times
    return {"seed": seed, "n_a": counts[0], "n_b": counts[1],
            "time": [-offset, 0, len(forward) - 1],
            "L": [backward[-1][0], forward[0][0], forward[-1][0]],
            "S_global": [backward[-1][1], forward[0][1], forward[-1][1]],
            "minimum_times": size_min_times, "min_L": min_l, "min_S": min_s,
            "uncompressed_csv_sha256": {"forward": fhash, "backward": bhash}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw_data", type=Path)
    args = parser.parse_args()
    x = ring_engine.make((3, 0, 0))
    controls = []
    for t in range(4):
        word = [s for _, s in x]
        assert len(word) == 3 + t and word.count(3) == 1 and word.count(0) == 2 + t
        controls.append(word)
        x = ring_engine.forward(x, "P_ring")
    result = {
        "november_commit": "d2d0252f4237087552e61cb69894ad3fd6dec0aa",
        "github_actions_run": "44082471150",
        "uniform_runs": [summarize(args.raw_data, seed) for seed in range(202611170, 202611174)],
        "P_ring_single_double_control": controls,
    }
    (HERE / "november_curves.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
