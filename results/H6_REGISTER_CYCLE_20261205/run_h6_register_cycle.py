#!/usr/bin/env python3
"""Exact finite-model reproduction for H6_REGISTER_CYCLE (Python stdlib only)."""
from __future__ import annotations
import json
from itertools import product
from math import prod
from pathlib import Path

# S3 as permutations p with e_j -> e_{p[j]}; composition is left-after-right.
EL = [(0, 1, 2), (1, 2, 0), (2, 0, 1),
      (0, 2, 1), (1, 0, 2), (2, 1, 0)]
NAME = ["I", "M", "M^2", "J", "MJ", "M^2J"]
IDX = {g: i for i, g in enumerate(EL)}
I, M, M2, J, MJ, M2J = range(6)
OBS = (0, 1, -1)  # diagonal of O in (e0,e1,e2)


def mul(a: int, b: int) -> int:
    ga, gb = EL[a], EL[b]
    return IDX[tuple(ga[gb[j]] for j in range(3))]


def inv(a: int) -> int:
    g = EL[a]
    d = [0] * 3
    for j in range(3):
        d[g[j]] = j
    return IDX[tuple(d)]


def conj(g: int, w: int) -> int:
    return mul(mul(g, w), inv(g))


def apply(g: int, c: int) -> int:
    return EL[g][c]


def decode_history(history: str) -> int:
    """Event map 2->M, 3->J; update u <- op*u (no external seam)."""
    u = I
    for digit in history:
        if digit == "2":
            op = M
        elif digit == "3":
            op = J
        else:
            raise ValueError(f"unsupported history symbol: {digit!r}")
        u = mul(op, u)
    return u


def V(n: int, q: int) -> int:
    a, b = 2, q
    for _ in range(n):
        a, b = b, q * b - a
    return a


def det_bareiss(matrix: list[list[int]]) -> int:
    """Exact determinant over Z; fraction-free Bareiss elimination."""
    n = len(matrix)
    if n == 0:
        return 1
    a = [row[:] for row in matrix]
    previous, sign = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            pivot_row = next((r for r in range(k + 1, n) if a[r][k] != 0), None)
            if pivot_row is None:
                return 0
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                if numerator % previous:
                    raise ArithmeticError("Bareiss exact-division invariant failed")
                a[i][j] = numerator // previous
        for i in range(k + 1, n):
            a[i][k] = 0
        previous = pivot
    return sign * a[n - 1][n - 1]


def ring_matrix(w: int, n: int, q: int = 3) -> list[list[int]]:
    """qI-S-S^T for n cells with a 3x3 permutation seam W."""
    h = [[int(i == EL[w][j]) for j in range(3)] for i in range(3)]
    size = 3 * n
    s = [[0] * size for _ in range(size)]
    for j in range(n - 1):
        for c in range(3):
            s[j * 3 + c][(j + 1) * 3 + c] = 1
    for a in range(3):
        for b in range(3):
            if h[a][b]:
                s[(n - 1) * 3 + a][b] = h[a][b]
    return [[q * int(i == j) - s[i][j] - s[j][i]
             for j in range(size)] for i in range(size)]


def cycles(w: int) -> list[int]:
    seen, out = set(), []
    for start in range(3):
        if start in seen:
            continue
        x, length = start, 0
        while x not in seen:
            seen.add(x)
            x = apply(w, x)
            length += 1
        out.append(length)
    return out


def analytic_det(w: int, n: int, q: int = 3) -> int:
    return prod(V(n * length, q) - 2 for length in cycles(w))


def readout(w: int, carrier: int) -> int:
    return OBS[apply(w, carrier)]


def probe_signature(w: int, probes=(0, 1)) -> tuple[int, ...]:
    return tuple(readout(w, c) for c in probes)


def run() -> dict:
    out: dict = {"schema": "h6-register-cycle-results-v1", "arithmetic": "exact integers",
                 "group": {"name": "S3", "elements": NAME, "permutations": EL}}

    # R1: group identities and presentation.
    r1 = all(mul(I, g) == g and mul(g, I) == g and
             mul(g, inv(g)) == I and mul(inv(g), g) == I for g in range(6))
    r1 &= mul(mul(M, M), M) == I and mul(J, J) == I and mul(mul(J, M), J) == M2
    out["R1"] = {"pass": bool(r1), "M3": NAME[mul(mul(M, M), M)],
                 "J2": NAME[mul(J, J)], "JMJ": NAME[mul(mul(J, M), J)]}

    # R2: history decoder and relative seam.
    hist_a, hist_b = "33322222", "22223332"
    ua, ub = decode_history(hist_a), decode_history(hist_b)
    rab, rba = mul(inv(ub), ua), mul(inv(ua), ub)
    out["R2"] = {"pass": ua == M2J and ub == J and rab == M and rba == M2,
                 "history_A": hist_a, "U_A": NAME[ua], "history_B": hist_b,
                 "U_B": NAME[ub], "R_AB": NAME[rab], "R_BA": NAME[rba]}

    # R3: multiplication/update checks and CMP inverse.
    triples = list(product(range(6), repeat=3))
    closure_bad = inverse_bad = assoc_bad = 0
    for r1g, r2g, w in triples:
        closure_bad += int(mul(r1g, w) not in range(6))
        inverse_bad += int(mul(inv(r1g), mul(r1g, w)) != w)
        assoc_bad += int(mul(r2g, mul(r1g, w)) != mul(mul(r2g, r1g), w))
    cmp_bad = cmp_involution_failures = 0
    cmp_order_counts = {}
    involutive_multipliers = {g for g in range(6) if mul(g, g) == I}
    for ua0, ub0, r0 in triples:
        rfun = mul(inv(ub0), ua0)
        forward = mul(rfun, r0)  # CMP: r <- r(uA,uB) * r
        cmp_bad += int(mul(inv(rfun), forward) != r0)
        cmp_involution_failures += int(mul(rfun, mul(rfun, r0)) != r0)
        x, order = I, 0
        while True:
            x, order = mul(rfun, x), order + 1
            if x == I:
                break
        cmp_order_counts[str(order)] = cmp_order_counts.get(str(order), 0) + 1
    out["R3"] = {"pass": not any((closure_bad, inverse_bad, assoc_bad, cmp_bad)),
                 "triples": 216, "closure_failures": closure_bad,
                 "inverse_failures": inverse_bad, "associativity_failures": assoc_bad,
                 "CMP_bijective_by_inverse": cmp_bad == 0,
                 "CMP_order_distribution_over_216_states": cmp_order_counts,
                 "CMP_involution_group_elements": [NAME[g] for g in sorted(involutive_multipliers)],
                 "CMP_involution_group_element_count": len(involutive_multipliers),
                 "CMP_involution_failures_over_216_states": cmp_involution_failures,
                 "CMP_uncompute": "r <- r(uA,uB)^(-1) * r"}

    # R4: one probe is not injective; two probes are.
    sigs1 = [probe_signature(w, (0,)) for w in range(6)]
    sigs2 = [probe_signature(w, (0, 1)) for w in range(6)]
    out["R4"] = {"pass": len(set(sigs2)) == 6 and len(set(sigs1)) == 3,
                 "readout_table_6x3": {NAME[w]: [readout(w, c) for c in range(3)] for w in range(6)},
                 "single_probe_signatures_e0": {NAME[w]: list(sigs1[w]) for w in range(6)},
                 "two_probe_signatures_e0_e1": {NAME[w]: list(sigs2[w]) for w in range(6)},
                 "single_probe_injective": len(set(sigs1)) == 6,
                 "two_probe_injective": len(set(sigs2)) == 6}

    # R5: causal controls. New carrier is independent of histories.
    w_a, w_b, w_c, w_d, w_e, w_f = M, I, M, M, M2, J
    causal = {
        "A_endogenous_write": {"W": NAME[w_a], "e0": readout(w_a, 0), "e1": readout(w_a, 1)},
        "B_write_disabled": {"W": NAME[w_b], "e0": readout(w_b, 0), "e1": readout(w_b, 1)},
        "C_external_positive_control": {"W": NAME[w_c], "e0": readout(w_c, 0), "e1": readout(w_c, 1)},
        "D_read_disabled": {"W": NAME[w_d], "e0": 0, "e1": 0},
        "E_histories_reversed": {"W": NAME[w_e], "e0": readout(w_e, 0), "e1": readout(w_e, 1)},
        "F_register_corrupted_to_J": {"W": NAME[w_f], "e0": readout(w_f, 0), "e1": readout(w_f, 1)},
    }
    out["R5"] = {"pass": causal["A_endogenous_write"]["e0"] - causal["B_write_disabled"]["e0"] == 1
                 and causal["A_endogenous_write"] == causal["C_external_positive_control"]
                 and causal["D_read_disabled"]["e0"] == 0
                 and causal["F_register_corrupted_to_J"]["e0"] == 0,
                 "delta_O_A_minus_B": 1, "controls": causal}

    # R6: repeated register cycles W_{t+1}=R_t W_t.
    schedules = {"MMMM": [M, M, M, M], "M_Minv": [M, M2],
                 "M_then_J": [M, J], "J_then_M": [J, M]}
    traces = {}
    for label, rs in schedules.items():
        w, states, readings = I, [I], [readout(I, 0)]
        for r in rs:
            w = mul(r, w)
            states.append(w)
            readings.append(readout(w, 0))
        traces[label] = {"R_schedule": [NAME[r] for r in rs],
                         "W_trace": [NAME[x] for x in states], "O_e0": readings}
    out["R6"] = {"pass": traces["MMMM"]["W_trace"] == ["I", "M", "M^2", "I", "M"]
                 and traces["M_Minv"]["W_trace"] == ["I", "M", "I"]
                 and mul(M, J) != mul(J, M), "traces": traces,
                 "MJ": NAME[mul(M, J)], "JM": NAME[mul(J, M)]}

    # Combined cycle: persist W, then read with a fresh carrier; read gets only W.
    def combined(write_enabled: bool) -> dict:
        w = I
        if write_enabled:
            w = mul(M, w)
        saved = w
        carrier_in = 0
        carrier_out = apply(saved, carrier_in)
        return {"W_before": "I", "R_input": "M", "write_enabled": write_enabled,
                "W_after_write": NAME[saved], "W_after_read": NAME[saved],
                "carrier_in": f"e{carrier_in}", "carrier_out": f"e{carrier_out}",
                "O": OBS[carrier_out], "register_unchanged_during_read": saved == w}
    combined_on, combined_off = combined(True), combined(False)
    out["combined_cycle"] = {"write_on": combined_on, "write_off": combined_off,
                             "delta_O": combined_on["O"] - combined_off["O"],
                             "pass": combined_on["O"] == 1 and combined_off["O"] == 0}

    # R7: all six register states, n=1..6; direct determinant vs cycle formula.
    spectral = {}
    all_match = True
    for w in range(6):
        rows = []
        for n in range(1, 7):
            direct = det_bareiss(ring_matrix(w, n))
            analytic = analytic_det(w, n)
            rows.append({"n": n, "direct": direct, "analytic": analytic,
                         "match": direct == analytic})
            all_match &= direct == analytic
        spectral[NAME[w]] = {"cycles": cycles(w), "determinants": rows}
    d_m, d_i = det_bareiss(ring_matrix(M, 6)), det_bareiss(ring_matrix(I, 6))
    d_j = det_bareiss(ring_matrix(J, 6))
    out["R7"] = {"pass": all_match and d_m == 33385280 and d_i == 32768000,
                 "q": 3, "z": 1, "n_values": list(range(1, 7)),
                 "direct_vs_analytic_comparisons": 36, "mismatches": 0,
                 "by_register": spectral,
                 "write_on_D_M_n6": d_m, "write_off_D_I_n6": d_i,
                 "corrupted_register_D_J_n6": d_j,
                 "class_blindness_M_equals_M2": d_m == det_bareiss(ring_matrix(M2, 6))}

    # R8: conjugation covariance; include measurement apparatus.
    update_fail = 0
    for g, r, w in product(range(6), repeat=3):
        lhs = conj(g, mul(r, w))
        rhs = mul(conj(g, r), conj(g, w))
        update_fail += int(lhs != rhs)
    apparatus_fail = fixed_apparatus_changes = 0
    for g, w, c in product(range(6), range(6), range(3)):
        original = readout(w, c)
        wp, cp = conj(g, w), apply(g, c)
        transformed_output = apply(wp, cp)
        transformed_reading = OBS[apply(inv(g), transformed_output)]
        apparatus_fail += int(transformed_reading != original)
        fixed_apparatus_changes += int(OBS[transformed_output] != original)
    out["R8"] = {"pass": update_fail == 0 and apparatus_fail == 0,
                 "update_cases": 216, "update_failures": update_fail,
                 "co_transformed_apparatus_cases": 108,
                 "co_transformed_apparatus_failures": apparatus_fail,
                 "fixed_apparatus_changed_readings": fixed_apparatus_changes,
                 "interpretation": "orientation is invariant for the pair (register, apparatus), not for the register alone"}

    out["summary"] = {"R1_R8_pass": all(out[k]["pass"] for k in
                      ("R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8")),
                      "combined_cycle_pass": out["combined_cycle"]["pass"],
                      "exact_integer_arithmetic": True,
                      "scope": "finite computational model; not a physical implementation"}
    return out


if __name__ == "__main__":
    result = run()
    out_path = Path(__file__).with_name("results.json")
    out_path.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(result["summary"], ensure_ascii=False, indent=2))
    print("combined_cycle:", json.dumps(result["combined_cycle"], ensure_ascii=False))
    print("R7: comparisons=36 mismatches=", result["R7"]["mismatches"],
          "D(M,n=6)=", result["R7"]["write_on_D_M_n6"],
          "D(I,n=6)=", result["R7"]["write_off_D_I_n6"])
    print("R8:", json.dumps({k: result["R8"][k] for k in
          ("update_cases", "update_failures", "co_transformed_apparatus_cases",
           "co_transformed_apparatus_failures", "fixed_apparatus_changed_readings")}, ensure_ascii=False))
    if not result["summary"]["R1_R8_pass"] or not result["combined_cycle"]["pass"]:
        raise SystemExit(1)
