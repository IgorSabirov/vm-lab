import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

PACKAGE = (Path(__file__).resolve().parents[1] / "analysis"
           / "SCALAR_VACUUM_FANO_20261205" / "dark_state_riemann_sheet")
sys.path.insert(0, str(PACKAGE))
from test_control_run import DarkStateControlRunTests

class TestProjectDarkStateControlRun(DarkStateControlRunTests):
    """Expose the seven package regressions to the repository integrity suite."""
    pass

class TestProjectDarkStateControlRunCLI(unittest.TestCase):
    def test_cli_reproduces_exact_energy_and_width_data(self):
        with tempfile.TemporaryDirectory(prefix="dark-state-control-") as tmp:
            out = Path(tmp) / "evidence"
            completed = subprocess.run(
                [sys.executable, str(PACKAGE / "control_run.py"),
                 "--dps", "50", "--output-dir", str(out)],
                check=True, capture_output=True, text=True, timeout=180)
            self.assertIn("REPRODUCED_CONTROL_RUN_EXACT_ED", completed.stdout)
            result = json.loads((out / "control_run_results.json").read_text())
            self.assertEqual(result["status"], "REPRODUCED_CONTROL_RUN_EXACT_ED")
            self.assertEqual(result["model"]["Ed_exact_gev"],
                             "1.05857864376269049511983112758")
            self.assertEqual(len(result["pole_scan"]), 5)
            self.assertAlmostEqual(
                float(result["asymptotic_fit_gamma_over_epsilon2"]
                      ["coefficients_c2_to_c6"][0]),
                0.0676186424400236244, places=14)
            self.assertTrue((out / "pole_scan.csv").is_file())
            self.assertTrue((out / "static_direct_bright.csv").is_file())

if __name__ == "__main__":
    unittest.main()
