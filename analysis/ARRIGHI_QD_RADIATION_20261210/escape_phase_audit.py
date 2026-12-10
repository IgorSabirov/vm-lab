"""Reproduce the cut- and phase-resolved diagnostics from the local open QD rule.

Run: python escape_phase_audit.py > escape_phase_audit.json
Means over an orbit use all distinct phases once. Totals sum all 24 cuts.
"""
from collections import Counter
from fractions import Fraction
import json

from arrighi_open_escape import WORDS, rad, simulate


def audit_word(string):
    word = tuple(map(int, string))
    rows = []
    sectors = {}
    escaped_by_time = Counter()
    for cut in range(len(word)):
        run, states = simulate(word[cut:] + word[:cut])
        start, period = run["cycle_start"], run["period"]
        phases = [rad(state) for state in states[start:start + period]]
        assert states[start] == states[start + period]
        assert max(run["left_steps"] + run["right_steps"], default=0) <= start
        emitted, absorbed = run["created_through_first_repeat"], run["absorbed_through_first_repeat"]
        escaped = run["escaped"]
        assert emitted - absorbed == escaped + phases[0]
        left, right = len(run["left_steps"]), len(run["right_steps"])
        rows.append(dict(cut=cut, cycle_start=start, period=period, escaped=escaped,
                         created=emitted, absorbed=absorbed, matter_escaped=run["matter_escaped"],
                         left=left, right=right, radiation_by_orbit_phase=phases,
                         mean_orbit_radiation=str(Fraction(sum(phases), period))))
        sector = sectors.setdefault("period_2" if period == 2 else "longer", Counter())
        sector.update(cuts=1, left=left, right=right, escaped=escaped, radiation_at_repeat=phases[0])
        escaped_by_time.update(run["left_steps"] + run["right_steps"])
    sums = {field: sum(row[field] for row in rows) for field in
            ("escaped", "left", "right", "created", "absorbed", "matter_escaped")}
    sums["net_at_first_repeat"] = sums["created"] - sums["absorbed"]
    sums["radiation_at_first_repeat"] = sum(row["radiation_by_orbit_phase"][0] for row in rows)
    sums["radiation_one_step_later"] = sum(row["radiation_by_orbit_phase"][1 % row["period"]] for row in rows)
    sums["sum_of_orbit_means"] = str(sum(Fraction(row["mean_orbit_radiation"]) for row in rows))
    return dict(word=string, totals=sums, sectors=sectors, escapes_by_step=dict(sorted(escaped_by_time.items())), cuts=rows)


def main():
    cases = {name: audit_word(string) for name, string in WORDS.items()}
    a, b = cases["A"], cases["B"]
    diffs = Counter(y["escaped"] - x["escaped"] for x, y in zip(a["cuts"], b["cuts"]))
    totals = [case["totals"] for case in (a, b)]
    assert [t["escaped"] for t in totals] == [76, 80]
    assert [t["net_at_first_repeat"] for t in totals] == [87, 87]
    assert [t["radiation_one_step_later"] for t in totals] == [10, 4]
    assert [t["sum_of_orbit_means"] for t in totals] == ["28/3", "8"]
    crossing = [sum(count for step, count in case["escapes_by_step"].items() if step <= 31)
                for case in (a, b)]
    assert crossing == [49, 49]
    ratios = [Fraction(y["escaped"], x["escaped"]) for x, y in zip(a["cuts"], b["cuts"])]
    print(json.dumps(dict(cases=cases, paired_B_minus_A=dict(sorted(diffs.items())),
                          B_over_A_uniform=str(Fraction(80, 76)),
                          B_over_A_cut_range=[str(min(ratios)), str(max(ratios))],
                          cumulative_at_31=crossing), indent=2))


if __name__ == "__main__":
    main()
