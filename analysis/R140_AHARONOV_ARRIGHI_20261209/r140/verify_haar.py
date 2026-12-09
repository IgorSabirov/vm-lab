"""Recompute the finite Z3 Haar/Sorkin controls from the pinned history table."""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def quantum_measure(records):
    # The table gives Gaussian integer amplitudes in units of 1/16.
    real, imag = Counter(), Counter()
    for record in records:
        for index, a, b in record["amplitudes"]:
            real[index] += a
            imag[index] += b
    return Fraction(sum(real[i]**2 + imag[i]**2 for i in real), 256)


def interference(events):
    result = 0
    for size in range(1, len(events) + 1):
        for subset in combinations(events, size):
            records = [record for event in subset for record in event]
            result += (-1)**(len(events) - size) * quantum_measure(records)
    return result


def main():
    checks = json.loads((ROOT / "inputs/R140_CHECKS.json").read_text())
    records = json.loads((ROOT / "inputs/HISTORIES.json").read_text())["branches"]
    assert checks["finite_group"] == "Z3" and len(records) == 92
    # Merge of two independent uniform links has uniform holonomy modulo 3.
    counts = Counter((a+b) % 3 for a, b in product(range(3), repeat=2))
    haar = [Fraction(counts[h], 9) for h in range(3)]
    assert haar == [Fraction(1,3)] * 3
    # |1 + exp(2 pi i h/3)|^2 has weights (4,1,1) before normalization.
    weights = [haar[h]*v for h, v in enumerate([4,1,1])]
    born = [w/sum(weights) for w in weights]
    assert str(born[0]) == checks["H0_H3"]["initial_holonomy_zero_probability"]
    a, b = checks["H4_H5"]["selected"]
    by_length = {tuple(r["lengths"]): r for r in records}
    pair = [[by_length[tuple(a)]], [by_length[tuple(b)]]]
    rest = [r for r in records if r["lengths"] not in (a, b)]
    partition = [*pair, rest[::2], rest[1::2]]
    i2 = interference(pair)
    expected = checks["H4_H5"]
    assert i2 == Fraction(expected["I2_numerator"], expected["denominator"])
    joint = i2 * born[0]  # factorized input, conserved holonomy
    assert str(joint) == expected["I2_with_holonomy_zero"]
    i3 = [interference(triple) for triple in combinations(partition, 3)]
    i4 = interference(partition)
    assert i3 == [expected["I3"]] * 4 and i4 == expected["I4"] == 0
    assert quantum_measure(records) == 1
    result = dict(group="Z3", haar_pushforward=list(map(str, haar)),
                  prepared_holonomy=list(map(str, born)), geometric_I2=str(i2),
                  joint_I2_holonomy_identity=str(joint),
                  I3_for_four_triples=list(map(str, i3)), I4=str(i4))
    output = ROOT / "results/haar_sorkin.json"
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(output.read_text(), end="")


if __name__ == "__main__":
    main()
