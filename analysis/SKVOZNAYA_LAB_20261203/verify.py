#!/usr/bin/env python3
"""Closed finite identities of the Skvoznaya instrument.

Not a replay of the 92 named histories and not a vm-lab RUN.
Exit 0 only if every archived control value matches.
"""

from __future__ import annotations

import cmath
import json
import math
import sys

INV_SQRT2 = 1.0 / math.sqrt(2.0)


def cabs2(z: complex) -> float:
    return z.real * z.real + z.imag * z.imag


AMP_A = complex(-1 / 16, 1 / 16)
AMP_B = complex(1 / 16, -1 / 16)


def pair(cross: bool) -> tuple[float, float, float, float]:
    mu_a = cabs2(AMP_A)
    mu_b = cabs2(AMP_B)
    mu_u = cabs2(AMP_A + AMP_B) if cross else mu_a + mu_b
    return mu_a, mu_b, mu_u, mu_u - mu_a - mu_b


def binom(n: int, k: int) -> int:
    r = 1
    for i in range(k):
        r = r * (n - i) // (i + 1)
    return r


def i3(amps: list[complex]) -> float:
    def mu(idx: tuple[int, ...]) -> float:
        s = 0j
        for i in idx:
            s += amps[i]
        return cabs2(s)

    return (
        mu((0, 1, 2))
        - mu((0, 1))
        - mu((0, 2))
        - mu((1, 2))
        + mu((0,))
        + mu((1,))
        + mu((2,))
    )


W_PATTERN = (
    (1, 0, 0, 1, 0, 0),
    (0, 0, 1, 0, 1, 0),
    (0, 1, 0, 0, 0, 1),
)


def build_w(scale: float) -> list[list[float]]:
    return [[v * scale for v in row] for row in W_PATTERN]


def gram(w: list[list[float]]) -> list[list[float]]:
    r = len(w)
    n = len(w[0])
    g = [[0.0] * r for _ in range(r)]
    for i in range(r):
        for j in range(r):
            g[i][j] = sum(w[i][k] * w[j][k] for k in range(n))
    return g


def gram_defect(g: list[list[float]]) -> float:
    m = 0.0
    for i, row in enumerate(g):
        for j, value in enumerate(row):
            m = max(m, abs(value - (1.0 if i == j else 0.0)))
    return m


def descent_leak(w: list[list[float]], diag: list[float]) -> float:
    r = len(w)
    n = len(w[0])
    p = [[0.0] * n for _ in range(n)]
    for a in range(n):
        for b in range(n):
            p[a][b] = sum(w[i][a] * w[i][b] for i in range(r))
    leak = 0.0
    for i in range(r):
        for b in range(n):
            s = 0.0
            for a in range(n):
                s += w[i][a] * diag[a] * ((1.0 if a == b else 0.0) - p[a][b])
            leak = max(leak, abs(s))
    return leak


def z3_prob_h1() -> float:
    omega = cmath.exp(2j * math.pi / 3)
    vals = [1 + 1, 1 + omega, 1 + omega * omega]
    weights = [cabs2(v / math.sqrt(2)) for v in vals]
    return weights[0] / sum(weights)


def apply_m(v: list[complex], inverse: bool) -> list[complex]:
    if not inverse:
        return [v[2], v[0], v[1]]
    return [v[1], v[2], v[0]]


def apply_j(v: list[complex]) -> list[complex]:
    return [v[0], v[2], v[1]]


def overlap(prep: list[complex], inverse: bool) -> complex:
    image = apply_m(prep, inverse)
    return sum(prep[i].conjugate() * image[i] for i in range(3))


def field_i2(s: complex, phi: float) -> float:
    rotated = cmath.exp(1j * phi) * s
    return -rotated.real / 64


S = INV_SQRT2
PREP_REAL = [S + 0j, S + 0j, 0j]
PREP_PHASE = [S + 0j, 1j * S, 0j]

NEIGHBORS = [[1, 2], [0, 3, 4], [0, 5, 6], [1], [1], [2], [2]]
EDGES = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]


def stationary() -> list[float]:
    degrees = [len(n) for n in NEIGHBORS]
    total = sum(degrees)
    return [d / total for d in degrees]


def step(p: list[float], lazy: bool) -> list[float]:
    nxt = [0.0] * len(p)
    for i, mass in enumerate(p):
        if mass == 0.0:
            continue
        deg = len(NEIGHBORS[i])
        if lazy:
            nxt[i] += mass * 0.5
            for j in NEIGHBORS[i]:
                nxt[j] += mass * 0.5 / deg
        else:
            for j in NEIGHBORS[i]:
                nxt[j] += mass / deg
    return nxt


def kl(p: list[float], pi: list[float]) -> float:
    return sum(p[i] * math.log(p[i] / pi[i]) for i in range(len(p)) if p[i] > 1e-18)


def v2(n: int) -> int:
    x = abs(int(n))
    if x == 0:
        return 99
    v = 0
    while x % 2 == 0:
        x //= 2
        v += 1
    return v


def max_norm(a: int, b: int) -> float:
    def nrm(v: int) -> float:
        val = v2(v)
        return 0.0 if val >= 99 else 2.0 ** (-val)

    return max(nrm(a), nrm(b))


def galois(a: int, b: int) -> tuple[int, int]:
    return a - b, -b


def run() -> list[dict]:
    rows: list[dict] = []

    def check(name: str, ok: bool, detail: str) -> None:
        rows.append({"name": name, "ok": bool(ok), "detail": detail})

    mu_a, mu_b, mu_u, i2 = pair(True)
    check("mu(A)", abs(mu_a - 1 / 128) < 1e-12, f"{mu_a:.12g}")
    check("mu(B)", abs(mu_b - 1 / 128) < 1e-12, f"{mu_b:.12g}")
    check("mu(A cup B) coherent", abs(mu_u) < 1e-15, f"{mu_u:.3e}")
    check("I2 geometry", abs(i2 + 1 / 64) < 1e-12, f"{i2:.12g}")
    _, _, rec_u, rec_i2 = pair(False)
    check("full record", abs(rec_i2) < 1e-15 and abs(rec_u - 1 / 64) < 1e-12, f"{rec_i2:.3e}")
    check("C(92,2)", binom(92, 2) == 4186, str(binom(92, 2)))
    check("C(92,3)", binom(92, 3) == 125580, str(binom(92, 3)))
    check("90 is not 92", binom(90, 2) != 4186, str(binom(90, 2)))
    check("I3 quadratic", abs(i3([AMP_A, AMP_B, 0.125 + 0j])) < 1e-12, "0")

    good = gram(build_w(INV_SQRT2))
    bad = gram(build_w(0.5))
    check("W+ gram", gram_defect(good) < 1e-12, f"{gram_defect(good):.3e}")
    check("exporter half", abs(bad[0][0] - 0.5) < 1e-12 and abs(bad[0][1]) < 1e-12, f"{bad[0][0]:.6g}")
    w = build_w(INV_SQRT2)
    check("column weight", all(abs(sum(w[i][k] ** 2 for i in range(3)) - 0.5) < 1e-12 for k in range(6)), "1/2")
    check("sum descends", descent_leak(w, [1, 1, 1, 1, 1, 1]) < 1e-9, "0")
    check("difference does not", descent_leak(w, [1, 1, 1, -1, -1, -1]) > 0.1, "nonzero")

    check("P(h=1)", abs(z3_prob_h1() - 2 / 3) < 1e-12, f"{z3_prob_h1():.12g}")
    for p in (2, 3, 5):
        ratio = p ** -4 / p ** -3
        check(f"cylinder p={p}", abs(ratio - 1 / p) < 1e-12, f"{ratio:.6g}")

    s_real = overlap(PREP_REAL, False)
    check("real overlap", abs(s_real - 0.5) < 1e-12, f"{s_real}")
    check("real phi=0", abs(field_i2(s_real, 0.0) + 1 / 128) < 1e-12, f"{field_i2(s_real, 0):.12g}")
    check("real phi=pi/2", abs(field_i2(s_real, math.pi / 2)) < 1e-12, "0")
    s_phase = overlap(PREP_PHASE, False)
    s_back = overlap(PREP_PHASE, True)
    check("phase overlap", abs(s_phase - (-0.5j)) < 1e-12, f"{s_phase}")
    check("phase inverse overlap", abs(s_back - (0.5j)) < 1e-12, f"{s_back}")
    check("blind phi=0", abs(field_i2(s_phase, 0.0)) < 1e-12 and abs(field_i2(s_back, 0.0)) < 1e-12, "0")
    i_fwd = field_i2(s_phase, math.pi / 2)
    i_back = field_i2(s_back, math.pi / 2)
    check("phase phi=pi/2 M", abs(i_fwd + 1 / 128) < 1e-12, f"{i_fwd:.12g}")
    check("phase phi=pi/2 M-1", abs(i_back - 1 / 128) < 1e-12, f"{i_back:.12g}")
    j_prep = apply_j(PREP_PHASE)
    check(
        "consistent transfer",
        abs(field_i2(overlap(j_prep, True), math.pi / 2) + 1 / 128) < 1e-12,
        "-1/128",
    )
    check(
        "state-only error",
        abs(field_i2(overlap(j_prep, False), math.pi / 2) - 1 / 128) < 1e-12,
        "+1/128",
    )

    pi = stationary()
    check("stationary norm", abs(sum(pi) - 1) < 1e-12, "1")
    p = [1.0, 0, 0, 0, 0, 0, 0]
    p = step(p, False)
    check("plain KL", abs(kl(p, pi) - math.log(2)) < 1e-10, f"{kl(p, pi):.6g}")
    even = p[0] + p[3] + p[4] + p[5] + p[6]
    check("plain even mass", abs(even) < 1e-12, f"{even:.3e}")
    p_lazy = [1.0, 0, 0, 0, 0, 0, 0]
    p_lazy = step(p_lazy, True)
    p1 = p_lazy[:]
    max_res = 0.0
    for t in range(1, 13):
        factor = 2.0 ** -(t - 1)
        for i in range(7):
            pred = pi[i] + factor * (p1[i] - pi[i])
            max_res = max(max_res, abs(p_lazy[i] - pred))
        if t < 12:
            p_lazy = step(p_lazy, True)
    check("lazy formula", max_res < 1e-9, f"{max_res:.3e}")
    max_j = 0.0
    for i, j in EDGES:
        qi = 1 / len(NEIGHBORS[i])
        qj = 1 / len(NEIGHBORS[j])
        max_j = max(max_j, abs(pi[i] * qi - pi[j] * qj))
    check("stationary current", max_j < 1e-12, f"{max_j:.3e}")

    s_mat = ((1, -1), (0, -1))
    s2 = (
        (s_mat[0][0] * s_mat[0][0] + s_mat[0][1] * s_mat[1][0], s_mat[0][0] * s_mat[0][1] + s_mat[0][1] * s_mat[1][1]),
        (s_mat[1][0] * s_mat[0][0] + s_mat[1][1] * s_mat[1][0], s_mat[1][0] * s_mat[0][1] + s_mat[1][1] * s_mat[1][1]),
    )
    det = s_mat[0][0] * s_mat[1][1] - s_mat[0][1] * s_mat[1][0]
    check("S^2 and det", s2 == ((1, 0), (0, 1)) and det == -1, f"det {det}")
    samples = [(1, 0), (1, 1), (2, 2), (3, 1), (4, 6), (5, 8), (7, 14)]
    norms_ok = all(abs(max_norm(a, b) - max_norm(*galois(a, b))) < 1e-12 for a, b in samples)
    check("Galois norm", norms_ok, str(len(samples)))
    return rows


def main() -> int:
    rows = run()
    failed = [row for row in rows if not row["ok"]]
    payload = {"status": "PASS" if not failed else "FAIL", "n": len(rows), "failed": len(failed), "checks": rows}
    if "--json" in sys.argv:
        json.dump(payload, sys.stdout, ensure_ascii=False, indent=2)
        sys.stdout.write("\n")
    else:
        for row in rows:
            mark = "PASS" if row["ok"] else "FAIL"
            print(f"{mark}  {row['name']}  {row['detail']}")
        print(f"{payload['status']}  {len(rows) - len(failed)}/{len(rows)}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
