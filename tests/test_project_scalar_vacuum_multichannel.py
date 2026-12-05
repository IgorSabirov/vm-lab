import math
import sys
import unittest
from pathlib import Path

import numpy as np

MODULE_DIR = (
    Path(__file__).resolve().parents[1]
    / "analysis" / "SCALAR_VACUUM_FANO_20261205"
)
sys.path.insert(0, str(MODULE_DIR))

from scalar_vacuum_multichannel import (  # noqa: E402
    CHANNELS,
    DARK_VECTOR,
    aligned_dark_state_diagnostics,
    aligned_mass_matrix,
    channel_momentum,
    coupling_matrix,
    deform_couplings,
    generic_mass_matrix,
    gamma_matrix,
    matrix_rank,
    normalize_kappa_squared,
    projected_dark_width,
    width_scaling_scan,
)


class ScalarVacuumMultichannelTests(unittest.TestCase):
    def setUp(self):
        self.W = coupling_matrix(0.41)
        self.M = aligned_mass_matrix()

    def test_exact_coupling_row_identity_and_rank(self):
        residual = self.W[0] - self.W[1] / math.sqrt(2.0) - self.W[2]
        self.assertLess(np.linalg.norm(residual), 1e-12)
        self.assertEqual(matrix_rank(self.W), 2)

    def test_dark_vector_is_exact_coupling_null_vector(self):
        self.assertAlmostEqual(float(np.linalg.norm(DARK_VECTOR)), 1.0, places=13)
        self.assertLess(np.linalg.norm(self.W.T @ DARK_VECTOR), 1e-12)

    def test_aligned_mass_matrix_makes_embedded_dark_eigenstate(self):
        result = aligned_dark_state_diagnostics(self.M, self.W)
        self.assertTrue(result["exact_bic_conditions_pass"])
        self.assertLess(result["mass_eigenvector_residual_gev"], 1e-12)
        self.assertLess(result["coupling_null_residual"], 1e-12)
        self.assertIn("pi_pi", result["open_channels_at_candidate_energy"])
        self.assertIn("K_Kbar", result["open_channels_at_candidate_energy"])

    def test_generic_mass_matrix_breaks_invariance(self):
        M = generic_mass_matrix()
        energy = float(DARK_VECTOR @ M @ DARK_VECTOR)
        residual = np.linalg.norm(M @ DARK_VECTOR - energy * DARK_VECTOR)
        self.assertGreater(residual, 1e-3)

    def test_eta_eta_prime_threshold_is_sum_of_masses(self):
        channel = next(c for c in CHANNELS if c.name == "eta_eta_prime")
        self.assertAlmostEqual(channel.threshold, 1.50564, places=12)

    def test_open_channel_momentum_is_positive_on_upper_rim(self):
        q = channel_momentum(1.70 + 1e-12j, CHANNELS[0], 1)
        self.assertGreater(q.real, 0.0)
        self.assertLess(abs(q.imag), 1e-8)

    def test_kappa_normalization_and_positive_gamma(self):
        k2 = normalize_kappa_squared(self.W)
        gamma = gamma_matrix(1.70, self.W, k2)
        self.assertAlmostEqual(float(np.trace(gamma)), 0.65, places=11)
        self.assertGreaterEqual(float(np.min(np.linalg.eigvalsh(gamma))), -1e-12)

    def test_fourth_channel_can_preserve_or_lift_dark_direction(self):
        W_preserving = np.column_stack((
            self.W, np.array([0.9, 0.4, 0.9 - 0.4 / math.sqrt(2.0)])
        ))
        W_breaking = np.column_stack((self.W, np.array([0.9, 0.4, 0.7])))
        self.assertLess(np.linalg.norm(W_preserving.T @ DARK_VECTOR), 1e-12)
        self.assertGreater(np.linalg.norm(W_breaking.T @ DARK_VECTOR), 1e-3)
        self.assertEqual(matrix_rank(W_preserving), 2)
        self.assertEqual(matrix_rank(W_breaking), 3)

    def test_imposed_epsilon_deformation_has_quadratic_small_epsilon_law(self):
        k2 = normalize_kappa_squared(self.W)
        E = aligned_dark_state_diagnostics(self.M, self.W)["candidate_energy_gev"]
        result = width_scaling_scan(
            self.W, E, k2, epsilons=(1e-5, 2e-5, 5e-5, 1e-4, 2e-4)
        )
        self.assertIsNotNone(result["log_log_slope"])
        self.assertAlmostEqual(result["log_log_slope"], 2.0, places=5)
        self.assertTrue(all(
            row["projected_width_gev"] > 0.0 for row in result["rows"]
        ))

    def test_unperturbed_projected_dark_width_is_zero(self):
        k2 = normalize_kappa_squared(self.W)
        E = aligned_dark_state_diagnostics(self.M, self.W)["candidate_energy_gev"]
        self.assertLess(projected_dark_width(E, self.W, k2), 1e-24)

    def test_deformation_can_raise_coupling_rank_to_three(self):
        self.assertEqual(matrix_rank(deform_couplings(self.W, 0.05)), 3)


if __name__ == "__main__":
    unittest.main()
