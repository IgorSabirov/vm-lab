"""Lock the D4 input contract used by issue 164. Not an ensemble run."""
import math
import unittest

import numpy as np

from measure_field import count_windows


def polyakov_bytes(ns):
    return ns ** 3 * 16


class D4InputContract(unittest.TestCase):
    def test_links_are_rejected(self):
        links = np.zeros((4, 4, 4, 4), dtype=np.complex128)
        with self.assertRaises(ValueError):
            count_windows(links, 1)

    def test_protocol_cut_keeps_ninety_percent_of_sites_and_fewer_windows(self):
        cut = math.pi / 30
        self.assertAlmostEqual(cut, 0.10471975511965977, places=15)
        self.assertAlmostEqual(1 - 3 * cut / math.pi, 0.90, places=12)
        rng = np.random.default_rng(164)
        phase = np.exp(1j * rng.uniform(-np.pi, np.pi, size=(48, 48, 48)))
        centers = np.exp(2j * np.pi * np.arange(3) / 3)
        distance = np.abs(np.angle(phase[..., None] * np.conjugate(centers))).min(axis=-1)
        site_kept = np.mean(distance < np.pi / 3 - cut - 1e-12)
        self.assertAlmostEqual(site_kept, 0.90, delta=0.01)
        windows = count_windows(phase, 1, cut)["axes"]["x"]
        self.assertAlmostEqual(windows["accepted"] / windows["total"], 0.90 ** 4, delta=0.01)

    def test_storage_of_p_is_megabytes_not_terabytes_per_thousand_slices(self):
        per_slice = sum(polyakov_bytes(ns) for ns in (24, 48, 32, 64))
        self.assertEqual(per_slice, 6_709_248)
        self.assertLess(1000 * per_slice, 7 * 10 ** 9)


if __name__ == "__main__":
    unittest.main()
