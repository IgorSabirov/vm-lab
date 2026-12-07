#!/usr/bin/env python3
"""Exact algebraic reproduction of the BH vacancy report.

Python 3 standard library only. This is not a physical simulation.
Input coefficients are in ascending powers. Fraction avoids floating error.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical(poly):
    result = list(poly)
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return result


def derivative(poly):
    return canonical([i * value for i, value in enumerate(poly)][1:] or [Q(0)])


def evaluate(poly, point):
    value = Q(0)
    for coefficient in reversed(poly):
        value = value * point + coefficient
    return value


def square(poly):
    result = [Q(0)] * (2 * len(poly) - 1)
    for i, left in enumerate(poly):
        for j, right in enumerate(poly):
            result[i + j] += left * right
    return canonical(result)


def strings(mapping):
    return {key: str(value) for key, value in mapping.items()}


def reproduce(inputs):
    stress = inputs["stress_tensor"]
    scale = Q(stress["h_over_V"])
    tensors = []
    records = []
    for state in stress["states"]:
        particles = [(Q(p["e"]), Q(p["j"])) for p in state["particles"]]
        require(len(particles) == 4, "Expected the four source particles")
        require(all(e > 0 and abs(j) <= e for e, j in particles),
                "Invalid future-directed causal particle in the chosen dictionary")
        tensor = {
            "T00": scale * sum(e for e, j in particles),
            "T0x": scale * sum(j for e, j in particles),
            "Txx": scale * sum(j*j/e for e, j in particles),
        }
        tensor["Tkk"] = tensor["T00"] - 2*tensor["T0x"] + tensor["Txx"]
        direct = scale * sum((e-j)**2/e for e, j in particles)
        require(direct == tensor["Tkk"], "The two contractions disagree")
        for key, expected in state["expected"].items():
            require(tensor[key] == Q(expected), f"Source mismatch: {state['id']} {key}")
        tensors.append(tensor)
        records.append({"id": state["id"], "tensor": strings(tensor),
                        "direct_null_contraction": str(direct)})
    require(len(tensors) == 2, "Expected two source states")
    difference = {key: tensors[0][key] - tensors[1][key] for key in tensors[0]}
    for key, expected in stress["expected_difference"].items():
        require(difference[key] == Q(expected), f"Difference mismatch: {key}")

    core = inputs["core_mass"]
    b = Q(core["b"])
    constants = [Q(value) for value in core["constants"]]
    require(len(constants) == 2 and constants[0] != constants[1],
            "Two distinct core constants are required")
    core_records = []
    for witness in core["witnesses"]:
        primitive = [Q(value) for value in witness["primitive_coefficients"]]
        masses = []
        for constant in constants:
            mass = list(primitive)
            mass[0] += constant - evaluate(primitive, b)
            require(evaluate(mass, b) == constant, "Inner boundary mismatch")
            require(derivative(mass) == derivative(primitive), "Source changed")
            masses.append(mass)
        delta = canonical([left-right for left, right in zip(*masses)])
        require(delta == [constants[0]-constants[1]], "Mass difference is not constant")
        core_records.append({
            "id": witness["id"],
            "mass_polynomials": [[str(x) for x in p] for p in masses],
            "common_derivative": [str(x) for x in derivative(primitive)],
            "difference": [str(x) for x in delta],
            "inner_boundary_values": [str(evaluate(p, b)) for p in masses],
            "scope": witness["role"],
        })

    potential = inputs["potential"]
    deficit = [Q(value) for value in potential["deficit_coefficients"]]
    original = [Q(value) for value in potential["original_factor_coefficients"]]
    normalized = square(original)
    require(normalized == square(deficit), "Potential identity failed")
    require(evaluate(normalized, Q(1)) == 0, "Background potential must vanish")
    require(evaluate(normalized, Q(0)) == 1, "Empty-core normalized potential mismatch")
    return {
        "schema": "bh-vacancy-algebra-output-v1",
        "status": "ALGEBRA_REPRODUCED",
        "physical_simulations_executed": False,
        "scientific_status_promoted": False,
        "stress_tensor": {"states": records, "difference": strings(difference),
                          "scope": stress["scope"]},
        "core_mass": {"witnesses": core_records, "scope": core["scope"]},
        "potential": {"normalized_coefficients": [str(x) for x in normalized],
                      "background_q1": "0", "empty_core_q0": "1",
                      "energy_prefactor": potential["energy_prefactor"],
                      "scope": potential["scope"]},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path,
                        default=Path(__file__).with_name("INPUTS.json"))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    result = reproduce(json.loads(raw))
    result["provenance"] = {
        "input_sha256": hashlib.sha256(raw).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    rendered = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()

