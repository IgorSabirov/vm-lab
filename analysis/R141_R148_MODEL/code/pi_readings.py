"""Reproduce the vertical spectrum and the independent character integrals in PI.md."""
import json
import math

import mpmath as mp
import numpy as np


def first_vertical_level(nodes, length):
    shift = np.roll(np.eye(nodes), 1, axis=0)
    spacing = length / nodes
    laplacian = (2 * np.eye(nodes) - shift - shift.T) / spacing**2
    levels = np.linalg.eigvalsh(laplacian)
    assert abs(levels[0]) < 1e-8
    assert math.isclose(levels[1], levels[2], rel_tol=1e-9)
    return levels[1]


def main():
    mp.mp.dps = 45
    phi = (1 + mp.sqrt(5)) / 2
    ell = 2 * mp.log(phi)
    readings = {}
    for nodes in (32, 128, 512):
        level = first_vertical_level(nodes, float(ell))  # b=1
        reading = float(ell) * math.sqrt(level) / 2
        expected = nodes * math.sin(math.pi / nodes)
        assert math.isclose(reading, expected, abs_tol=1e-9, rel_tol=0)
        readings[str(nodes)] = f"{reading:.8f}"

    l5 = mp.quad(lambda x: (1-x*x)/(1+x+x**2+x**3+x**4), [0, 1])
    l4 = mp.quad(lambda x: 1/(1+x*x), [0, 1])
    class_value = l5 * l4
    arithmetic_pi = 4 * mp.sqrt(5) * class_value / ell
    assert mp.almosteq(l5, 2 * mp.log(phi) / mp.sqrt(5))
    assert mp.almosteq(l4, mp.pi / 4)
    assert mp.almosteq(arithmetic_pi, mp.pi)
    print(json.dumps({
        "q": 3,
        "b": 1,
        "coordinate_period": mp.nstr(ell, 24),
        "vertical_first_positive_level_continuum": mp.nstr((2*mp.pi/ell)**2, 24),
        "grid_half_length_times_wavenumber": readings,
        "L_K_at_one": mp.nstr(class_value, 24),
        "pi_from_characters_and_period": mp.nstr(arithmetic_pi, 24),
    }, indent=2))


if __name__ == "__main__":
    main()
