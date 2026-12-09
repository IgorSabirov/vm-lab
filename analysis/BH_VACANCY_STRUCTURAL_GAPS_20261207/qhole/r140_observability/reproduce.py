"""Rebuild the Q-hole/R140 tables from the two pinned inputs, without network access."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import exp, log, log2
from pathlib import Path

from field_and_register import field_checks, register_checks

HERE = Path(__file__).resolve().parent


def read_input(name, manifest):
    data = (HERE/"inputs"/name).read_bytes()
    if sha256(data).hexdigest() != manifest[name]["sha256"]:
        raise ValueError(f"unexpected source hash for {name}")
    return json.loads(data)


def law(counts):
    return {key: Fraction(value, counts.total()) for key, value in counts.items()}


def entropy(prob):
    return -sum(float(p)*log2(float(p)) for p in prob.values() if p)


def squared_distance(left, right):
    return sum((left.get(k, 0)-right.get(k, 0))**2 for k in left.keys() | right.keys())


def total_variation(left, right):
    return sum(abs(left.get(k, 0)-right.get(k, 0)) for k in left.keys() | right.keys())/2


def history_checks(archive):
    if (archive["amplitude_denominator"], archive["steps"], archive["index_base"]) != ("sqrt(256)", 8, 0):
        raise ValueError("unexpected R140 archive convention")
    den = 256
    prefixes = defaultdict(Counter)
    endpoint19 = []
    seen = set()
    for row in archive["branches"]:
        history = tuple(row["lengths"])
        if len(history) != 8 or history in seen:
            raise ValueError(f"invalid or repeated history {history}")
        seen.add(history)
        amps = row["amplitudes"]
        if len({e for e, _, _ in amps}) != len(amps):
            raise ValueError("duplicate endpoint within a history")
        for e, real, imag in amps:
            if not 0 <= e < len(archive["named_endpoints"]):
                raise ValueError("invalid endpoint")
            if e == 19:
                endpoint19.append((history, real, imag))
        weight = sum(real**2 + imag**2 for _, real, imag in amps)
        if weight:
            prefixes[history[:-1]][history[-1]] += weight

    full_laws = {h: law(counts) for h, counts in prefixes.items()}
    if sum(c.total() for c in prefixes.values()) != den:
        raise ValueError("recorded history weights do not sum to one")
    rows, witness = [], []
    for m in range(1, 8):
        groups = defaultdict(list)
        for h in sorted(prefixes):
            groups[h[-m:]].append(h)
        comparisons = []
        conflicting = multi = mass = 0
        brier_gain = Fraction(0)
        info = 0.
        for suffix, group in groups.items():
            if len(group) < 2:
                continue
            multi += 1
            distances = [total_variation(full_laws[a],full_laws[b]) for a,b in combinations(group,2)]
            comparisons.extend(distances)
            if max(distances) == 0:
                continue
            conflicting += 1
            pooled = sum((prefixes[h] for h in group), Counter())
            mass += pooled.total()
            marginal = law(pooled)
            info += pooled.total()*entropy(marginal)
            for h in group:
                info -= prefixes[h].total()*entropy(full_laws[h])
                brier_gain += prefixes[h].total()*squared_distance(full_laws[h],marginal)
            if m == 5:
                witness.append({
                    "suffix":list(suffix), "mass":str(Fraction(pooled.total(),den)),
                    "prefixes":[{"prefix":list(h), "weight":str(Fraction(prefixes[h].total(),den)),
                                 "law_L8":{str(k):str(v) for k,v in sorted(full_laws[h].items())}}
                                for h in group]})
        rows.append({
            "m":m, "suffixes":len(groups), "comparable_groups":multi, "conflicting_groups":conflicting,
            "pairs":len(comparisons), "max_tv":str(max(comparisons)) if comparisons else None,
            "conflicting_mass":str(Fraction(mass,den)), "log_loss_gain_bits":round(info/den,12),
            "brier_gain_sum_over_categories":str(brier_gain/den)})

    if len(endpoint19) != 2:
        raise ValueError("expected two branches at endpoint 19")
    (_,a,b),(_,c,d) = sorted(endpoint19)
    each = [Fraction(a*a+b*b,den),Fraction(c*c+d*d,den)]
    interference = Fraction(2*(a*c+b*d),den)
    return {
        "steps":8,"histories":len(seen),"named_endpoints":len(archive["named_endpoints"]),
        "positive_prefixes":len(prefixes),"diagonal_probability_total":"1",
        "suffix_table":rows,"five_step_witnesses":witness,
        "endpoint_19":{"history_and_complex_numerator":[[list(h),x,y] for h,x,y in sorted(endpoint19)],
                       "amplitude_denominator":16,"individual_weights":list(map(str,each)),
                       "I2":str(interference),"coherent_union":str(sum(each)+interference),
                       "fully_recorded_union":str(sum(each))}}


def sphere_summary(data):
    # The archived outputs belong to the flat radial calculation, not to COSMOS E1.
    profile = data["profile"]
    by_n = {row["n"]:row for row in data["fem_at_fixed_L"]}
    coarse, fine = by_n[288], by_n[384]
    if coarse["L"] != fine["L"] or coarse["stiffness"] != fine["stiffness"]:
        raise ValueError("Richardson extrapolation needs comparable grids")
    limit = fine["s"]+(fine["s"]-coarse["s"])/((fine["n"]/coarse["n"])**2-1)
    reference = min(data["collocation"],key=lambda row:(-row["L"],row["tol"]))
    rate = reference["s"]
    return {"R":profile["R"], "fprime_R":profile["fp_R"], "gamma":profile["gamma"],
            "energy_excess":profile["energy_excess"], "charge_excess":profile["charge_excess"],
            "shell_edges":profile["shell_roots"], "mass_excess_at_shell_edges":profile["mass_at_shell_roots"],
            "mass_excess_at_R":profile["mass_at_R"], "collocation":reference,
            "richardson_288_384":limit,"richardson_abs_difference":abs(limit-rate),
            "uncoupled_analytic_rate":data["uncoupled_exact"],
            "rate_overestimate_percent":round(100*(data["uncoupled_exact"]/rate-1),10),
            "dimensionless_doubling_time":round(log(2)/rate,12),
            "amplification_at_Mt3":round(exp(3*rate),12),
            "interface_velocity_for_positive_kick_epsilon_0.015_uR_1":round(-.015/profile["fp_R"],12)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",help="compare to the committed numerical result")
    args = parser.parse_args()
    sources = json.loads((HERE/"SOURCES.json").read_text())["inputs"]
    result = {"sphere_from_archive":sphere_summary(read_input("spherical_audit.json",sources)),
              "charge_response":field_checks(), "R140":history_checks(read_input("HISTORIES.json",sources)),
              "register":register_checks()}
    if args.check:
        expected = json.loads((HERE/"results.json").read_text())
        if expected != result:
            raise SystemExit("recalculated data differ from results.json")
        print("PASS: archived sphere, KG identities, R140 histories, register and recording controls")
    else:
        print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
