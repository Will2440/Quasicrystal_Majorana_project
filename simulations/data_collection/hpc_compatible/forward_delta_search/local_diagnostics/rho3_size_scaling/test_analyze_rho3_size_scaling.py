import unittest

import numpy as np

from analyze_rho3_size_scaling import fit_power_law_break, load_size_curve


class PowerLawBreakTests(unittest.TestCase):
    def test_detects_slowdown_on_lower_delta_side(self):
        x = np.linspace(0.0, 2.0, 40)
        breakpoint = 1.0
        log_count = np.where(
            x <= breakpoint,
            1.4 * x,
            1.4 * breakpoint + 0.25 * (x - breakpoint),
        )

        result = fit_power_law_break(x, log_count)

        self.assertIsNotNone(result)
        self.assertAlmostEqual(result["x_break"], breakpoint, delta=0.08)
        self.assertGreater(result["slope_high_delta"],
                           result["slope_low_delta"])
        self.assertGreater(result["bic_improvement"], 6.0)

    def test_does_not_report_break_for_single_power_law(self):
        x = np.linspace(0.0, 2.0, 40)
        log_count = 0.8 * x + 1.0

        result = fit_power_law_break(x, log_count)

        self.assertTrue(
            result is None or result["bic_improvement"] < 6.0)

    def test_campaign_manifest_marks_incomplete_multistage_run(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory

        with TemporaryDirectory() as temporary:
            size_dir = Path(temporary) / "N1000"
            run_root = size_dir / "runs" / "coarse"
            run_root.mkdir(parents=True)
            (size_dir / "transition_curve.csv").write_text(
                "N,rho,Delta,kappa,transitions\n"
                "1000,3.0,0.01,0.00002,4\n")
            (size_dir / "latest_run_root.txt").write_text(str(run_root))
            (size_dir / "size_manifest.csv").write_text(
                "N,status\n1000,running\n")
            (run_root / "run_status.txt").write_text("status=completed\n")

            _, _, status = load_size_curve(size_dir)

            self.assertEqual(status, "running")


if __name__ == "__main__":
    unittest.main()
