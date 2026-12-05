import unittest

import numpy as np

from toy_two_level import (
    cross_section,
    effective_hamiltonian,
    pole_data,
    scattering_amplitude,
    small_mixing_data,
)


class ToyTwoLevelTests(unittest.TestCase):
    def test_exact_dark_state_at_zero_mixing(self):
        H, W = effective_hamiltonian(0.0)
        d = np.array([0.0, 1.0], dtype=complex)
        self.assertAlmostEqual(float(np.linalg.norm(W.conj().T @ d)), 0.0)
        self.assertAlmostEqual(float(np.linalg.norm(H @ d - 1.2 * d)), 0.0)
        widths = sorted([-2.0 * z.imag for z in np.linalg.eigvals(H)])
        self.assertAlmostEqual(widths[0], 0.0, places=12)
        self.assertAlmostEqual(widths[1], 1.0, places=12)

    def test_nonzero_mixing_lifts_exact_dark_state(self):
        poles = pole_data(delta=0.15)
        self.assertGreater(poles[0]["width"], 0.0)
        self.assertGreater(poles[1]["width"], 0.0)

    def test_poles_match_reference(self):
        poles = pole_data(delta=0.15)
        self.assertAlmostEqual(poles[0]["re"], 0.9810262235859243, places=10)
        self.assertAlmostEqual(poles[0]["width"], 0.920260679495686, places=10)
        self.assertAlmostEqual(poles[1]["re"], 1.2189737764140758, places=10)
        self.assertAlmostEqual(poles[1]["width"], 0.07973932150431354, places=10)

    def test_exact_amplitude_zero(self):
        self.assertLess(abs(scattering_amplitude(1.2)), 1e-12)
        self.assertLess(cross_section(1.2), 1e-24)

    def test_small_mixing_coefficient(self):
        result = small_mixing_data(deltas=(1e-4, 2e-4, 5e-4))
        self.assertAlmostEqual(
            result["asymptotic_coefficient"], 3.4482758620689657, places=12
        )
        self.assertAlmostEqual(
            result["rows"][0]["width_over_delta_squared"],
            result["asymptotic_coefficient"], places=5
        )

    def test_width_sum_is_trace_width(self):
        poles = pole_data(delta=0.15)
        self.assertAlmostEqual(sum(p["width"] for p in poles), 1.0, places=12)


if __name__ == "__main__":
    unittest.main()
