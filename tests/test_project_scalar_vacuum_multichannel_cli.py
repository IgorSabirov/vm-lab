import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "analysis" / "SCALAR_VACUUM_FANO_20261205"
    / "scalar_vacuum_multichannel.py"
)


class ScalarVacuumMultichannelCliTests(unittest.TestCase):
    def test_full_analysis_cli_writes_json_and_csv_evidence(self):
        with tempfile.TemporaryDirectory(prefix="scalar-vacuum-ci-") as tmp:
            output_dir = Path(tmp) / "evidence"
            completed = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--output-dir", str(output_dir),
                ],
                check=True,
                capture_output=True,
                text=True,
                timeout=180,
            )
            self.assertIn("NUMERICAL_TOY_ANALYSIS_NOT_QCD_FIT", completed.stdout)

            result_path = output_dir / "scalar_vacuum_multichannel_results.json"
            poles_path = output_dir / "scalar_vacuum_multichannel_poles.csv"
            width_path = output_dir / "scalar_vacuum_dark_width_scan.csv"
            self.assertTrue(result_path.is_file())
            self.assertTrue(poles_path.is_file())
            self.assertTrue(width_path.is_file())

            result = json.loads(result_path.read_text(encoding="utf-8"))
            self.assertEqual(result["status"], "NUMERICAL_TOY_ANALYSIS_NOT_QCD_FIT")
            self.assertEqual(result["pole_search"]["sheets_searched"], 16)
            self.assertTrue(result["aligned_dark_state"]["exact_bic_conditions_pass"])
            self.assertAlmostEqual(
                result["normalization_check"]["trace_gamma_gev"], 0.65, places=10
            )
            self.assertAlmostEqual(
                result["dark_width_scaling"]["log_log_slope"], 2.0, places=4
            )


if __name__ == "__main__":
    unittest.main()
