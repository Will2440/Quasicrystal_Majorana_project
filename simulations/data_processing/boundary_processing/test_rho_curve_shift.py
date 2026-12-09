import unittest

import numpy as np
import pandas as pd

from analyze_rho_curve_shift import fit_curve, fit_shared, predict_curve, shared_shape


class RhoShiftTests(unittest.TestCase):
    def test_linear_and_shifted_log_predict_held_out_values(self):
        x = np.linspace(1.5, 3, 31)
        test = np.linspace(3.05, 4, 20)
        for model, function in (
            ("linear", lambda r: 0.02 + 0.1 * r),
            ("shifted_log", lambda r: 0.03 + 0.2 * np.log(r + 3)),
        ):
            fitted = fit_curve(x, function(x), model)
            np.testing.assert_allclose(predict_curve(test, model, fitted), function(test), atol=1e-6)

    def test_shared_fit_preserves_normalization_and_predicts_other_rho(self):
        rho = np.linspace(1.5, 3, 31)
        observations = []
        for n, amp in ((5, 0.1), (10, 0.05), (20, 0.02)):
            for r in rho:
                observations.append(dict(n=n, rho=r, midpoint=amp * (r - 0.9) / 1.1, reference=amp))
        rho0, curvature, amplitudes = fit_shared(pd.DataFrame(observations), "linear")
        self.assertAlmostEqual(rho0, 0.9, places=4)
        self.assertIsNone(curvature)
        self.assertAlmostEqual(shared_shape(2.0, "linear", rho0), 1)
        self.assertAlmostEqual(amplitudes[10] * shared_shape(4.0, "linear", rho0), 0.05 * 3.1 / 1.1, places=6)


if __name__ == "__main__":
    unittest.main()
