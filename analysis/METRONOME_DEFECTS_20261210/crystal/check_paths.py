"""Leading Taylor coefficient behind a missing cell. Python standard library."""
import csv
from collections import Counter, deque
from itertools import product
from math import factorial
from pathlib import Path

RADIUS = 5


def make_graph(dimension, vacant):
    cells = set(product(range(-RADIUS, RADIUS + 1), repeat=dimension))
    if vacant:
        cells.remove((1,) + (0,) * (dimension - 1))
    graph = {}
    for site in cells:
        neighbors = []
        for axis in range(dimension):
            for delta in (-1, 1):
                other = list(site)
                other[axis] += delta
                other = tuple(other)
                if other in cells:
                    neighbors.append(other)
        graph[site] = neighbors
    return graph


def count_shortest_paths(graph, origin, probe):
    distance = {origin: 0}
    count = Counter({origin: 1})
    pending = deque([origin])
    while pending:
        site = pending.popleft()
        for other in graph[site]:
            step = distance[site] + 1
            if other not in distance:
                distance[other] = step
                pending.append(other)
            if distance[other] == step:
                count[other] += count[site]
    return distance.get(probe), count[probe]


def laplacian_check(graph, origin, probe, distance, count):
    # For equal unit springs, find the first nonzero (L^n)[probe,origin].
    field = {origin: 1}
    for n in range(5):
        coefficient = field.get(probe, 0)
        if n == distance:
            assert coefficient == count
            return
        assert coefficient == 0
        field = {p: sum(field.get(q, 0) for q in adj) - len(adj)*field.get(p, 0)
                 for p, adj in graph.items()}
    assert distance is None


def main():
    rows = []
    for dimension in (1, 2, 3):
        origin = (0,) * dimension
        probe = (2,) + (0,) * (dimension - 1)
        for vacant in (False, True):
            graph = make_graph(dimension, vacant)
            d, count = count_shortest_paths(graph, origin, probe)
            laplacian_check(graph, origin, probe, d, count)
            if vacant and dimension == 1:
                assert d is None
            else:
                assert (d, count) == ((4, 2*(dimension-1)) if vacant else (2,1))
            order = 2*d+2 if d is not None else None
            rows.append(dict(dimension=dimension, vacancy=int(vacant), distance=d,
                             shortest_paths=count, t_power=order,
                             factorial_denominator=factorial(order) if order else None))
    dest = Path(__file__).with_name('leading_response.csv')
    with dest.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
