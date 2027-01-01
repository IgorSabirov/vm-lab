import unittest
from run_h6_register_cycle import run

class H6RegisterCycleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run()

    def test_all_protocol_blocks_pass(self):
        self.assertTrue(self.result["summary"]["R1_R8_pass"])
        self.assertTrue(self.result["summary"]["combined_cycle_pass"])

    def test_cmp_uses_inverse_for_uncompute(self):
        r3 = self.result["R3"]
        self.assertEqual(r3["CMP_involution_group_element_count"], 4)
        self.assertEqual(set(r3["CMP_involution_group_elements"]), {"I", "J", "MJ", "M^2J"})
        self.assertEqual(r3["CMP_involution_failures_over_216_states"], 72)

    def test_two_probes_are_injective(self):
        self.assertTrue(self.result["R4"]["two_probe_injective"])
        self.assertFalse(self.result["R4"]["single_probe_injective"])

    def test_write_read_causal_contrast(self):
        c = self.result["combined_cycle"]
        self.assertEqual(c["write_on"]["O"], 1)
        self.assertEqual(c["write_off"]["O"], 0)
        self.assertEqual(c["delta_O"], 1)

    def test_spectral_bridge_and_leak_control(self):
        r7 = self.result["R7"]
        self.assertEqual(r7["mismatches"], 0)
        self.assertEqual(r7["write_on_D_M_n6"], 33385280)
        self.assertEqual(r7["write_off_D_I_n6"], 32768000)
        self.assertTrue(r7["class_blindness_M_equals_M2"])

    def test_gauge_covariance(self):
        r8 = self.result["R8"]
        self.assertEqual(r8["update_failures"], 0)
        self.assertEqual(r8["co_transformed_apparatus_failures"], 0)
        self.assertEqual(r8["fixed_apparatus_changed_readings"], 72)

if __name__ == "__main__":
    unittest.main(verbosity=2)
