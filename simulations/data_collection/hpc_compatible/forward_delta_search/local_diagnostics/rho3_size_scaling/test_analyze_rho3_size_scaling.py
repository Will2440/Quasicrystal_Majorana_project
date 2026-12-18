import unittest

import numpy as np

from analyze_rho3_size_scaling import fit_power_law_break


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


if __name__ == "__main__":
    unittest.main()
