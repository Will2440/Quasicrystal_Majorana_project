import unittest

import numpy as np

from analyze_silver_boundary_scaling import SILVER, radial_fit, radial_predict


class SilverBoundaryScalingTests(unittest.TestCase):
    def test_silver_quarter_turn_and_fixed_pitch_fit(self):
        theta = np.linspace(-1, 1, 31)
        pitch = 2 * np.log(SILVER) / np.pi
        radius = 2 * np.exp(pitch * theta)
        pars = radial_fit(theta, radius, "silver_out")
        np.testing.assert_allclose(pars, [2, pitch], atol=1e-12)
        self.assertAlmostEqual(radial_predict(np.array([np.pi / 2]), "silver_out", pars)[0] / pars[0], SILVER)

    def test_free_pitch_and_linear_models_recover_synthetic_curves(self):
        theta = np.linspace(-0.5, 0.5, 31)
        for model, radius in (
            ("archimedean", 2 + 0.3 * theta),
            ("free_log", 2 * np.exp(0.7 * theta)),
        ):
            pars = radial_fit(theta, radius, model)
            np.testing.assert_allclose(radial_predict(theta, model, pars), radius, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
