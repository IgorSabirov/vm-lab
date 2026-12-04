#!/usr/bin/env python3
"""Finite cross-check harness for the pinned independent C1 engines.

This harness imports the existing ring_engine.py and graph_engine.py; it does
not copy or modify them. Run from this package directory.
"""
import importlib.util
import json
from pathlib import Path
from itertools import product
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "ADD_C1_AUTHOR_REPRO_20261116"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ring = load("c1_ring_engine", SOURCE / "ring_engine.py")
graph = load("c1_graph_engine", SOURCE / "graph_engine.py")


def snap_ring(x):
    return ring.snapshot(x)


def snap_graph(x):
    return graph.snapshot(x)


def state_key(g):
    return json.dumps(graph.snapshot(g), sort_keys=True, separators=(",", ":"))


def validate_pair(rx, gx):
    ring.validate(rx)
    graph.validate(gx)
    assert snap_ring(rx) == snap_graph(gx), (snap_ring(rx), snap_graph(gx))


def main():
    lengths = range(2, 5)
    words = [w for n in lengths for w in product(range(4), repeat=n)]
    operator_pairs = 0
    validated_outputs = 0

    for w in words:
        rx, gx = ring.make(w), graph.make(w)
        validate_pair(rx, gx)
        r_ops = [
            ring.q(rx), ring.q(rx, inverse=True),
            ring.interact(rx), ring.forward(rx), ring.backward(rx),
            ring.flip(rx), ring.q(ring.q(rx)), ring.interact(ring.interact(rx)),
            ring.forward(ring.backward(rx)), ring.backward(ring.forward(rx)),
            ring.flip(ring.flip(rx)), ring.q(ring.q(rx, inverse=True)),
        ]
        g_ops = [
            graph.q(gx), graph.q(gx, inverse=True),
            graph.interact(gx), graph.forward(gx), graph.backward(gx),
            graph.flip(gx), graph.q(graph.q(gx)), graph.interact(graph.interact(gx)),
            graph.forward(graph.backward(gx)), graph.backward(graph.forward(gx)),
            graph.flip(graph.flip(gx)), graph.q(graph.q(gx, inverse=True)),
        ]
        assert len(r_ops) == len(g_ops)
        for ro, go in zip(r_ops, g_ops):
            validate_pair(ro, go)
            operator_pairs += 1
            validated_outputs += 2

    # Closure from every length-3 word under F and F^{-1}, through depth 6.
    frontier = [(graph.make(w), 0) for w in product(range(4), repeat=3)]
    seen = {}
    while frontier:
        g, depth = frontier.pop()
        key = state_key(g)
        if key in seen and seen[key] <= depth:
            continue
        seen[key] = depth
        graph.validate(g)
        if depth < 6:
            for nxt in (graph.forward(g), graph.backward(g)):
                graph.validate(nxt)
                frontier.append((nxt, depth + 1))

    result = {
        "status": "PASS" if len(words) == 336 and len(seen) == 643 else "REVIEW",
        "source_files": [
            "analysis/ADD_C1_AUTHOR_REPRO_20261116/ring_engine.py",
            "analysis/ADD_C1_AUTHOR_REPRO_20261116/graph_engine.py"
        ],
        "word_domain": "union_{n=2..4} {0,1,2,3}^n",
        "input_words": len(words),
        "operator_output_pairs_compared": operator_pairs,
        "validated_outputs": validated_outputs,
        "length3_seeds": 64,
        "forward_backward_closure_depth": 6,
        "distinct_named_graph_states": len(seen),
        "note": "The harness compares finite snapshots and validators; it is not an asymptotic proof or a test of C2."
    }
    print(json.dumps(result, indent=2))
    if result["status"] != "PASS":
        raise SystemExit("Observed counts differ from the previously recorded finite reproduction; inspect before citing.")


if __name__ == "__main__":
    main()
