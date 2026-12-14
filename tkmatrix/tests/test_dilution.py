"""DILUTION_FACTOR: transits injected as diluted by other stars' light in the aperture (ellc third light)."""
import os
import shutil
import tempfile
import unittest

import astropy.units as u
import numpy as np
import pandas as pd

from tkmatrix.inject_model import InjectModel


class TestDilutionFactor(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.time = np.linspace(0, 20, 20 * 24 * 30)  # 2 min cadence, a transit at t0 = 5 and at 15
        self.flux = np.ones_like(self.time)

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def depth(self, dilution_factor, rplanet=2.0):
        model = InjectModel(self.dir, self.time, self.flux, self.flux * 1e-4, 0.3 * u.R_sun, 0.3 * u.M_sun, 5.0, 10.0,
                            rplanet * u.R_earth, 120, (0.3, 0.3), dilution_factor=dilution_factor)
        InjectModel.make_model(model)
        csv = [f for f in os.listdir(self.dir) if f.endswith(".csv")]
        self.assertEqual(1, len(csv))
        flux = pd.read_csv(os.path.join(self.dir, csv[0]))["flux"].to_numpy()
        os.remove(os.path.join(self.dir, csv[0]))
        return 1 - flux.min(), flux

    def test_default_is_undiluted(self):
        default, _ = self.depth(None)
        undiluted, _ = self.depth(1.0)
        self.assertGreater(undiluted, 0)
        self.assertEqual(default, undiluted)

    def test_depth_scales_with_the_target_flux_fraction(self):
        undiluted, flux_1 = self.depth(1.0)
        for dilution in (0.8, 0.5, 0.1):
            diluted, flux_d = self.depth(dilution)
            self.assertAlmostEqual(dilution, diluted / undiluted, places=6)
            # the whole curve, not only the minimum: 1 + D (f - 1)
            np.testing.assert_allclose(flux_d, 1 + dilution * (flux_1 - 1), atol=1e-12)

    def test_third_light(self):
        self.assertEqual(0, InjectModel.third_light(1.0))
        self.assertAlmostEqual(1.0, InjectModel.third_light(0.5))
        self.assertAlmostEqual(9.0, InjectModel.third_light(0.1))

    def test_out_of_range_is_refused(self):
        for bad in (0, -0.2, 1.5):
            with self.assertRaises(ValueError):
                InjectModel(self.dir, self.time, self.flux, self.flux, 0.3 * u.R_sun, 0.3 * u.M_sun, 5.0, 10.0,
                            1 * u.R_earth, 120, (0.3, 0.3), dilution_factor=bad)

    def test_batman_fallback_is_diluted_too(self):
        # make ellc fail (nan) to force the batman fallback
        import tkmatrix.inject_model as im
        original = im.lc
        im.lc = lambda **kwargs: np.full(len(kwargs["t_obs"]), np.nan)
        try:
            undiluted, flux_1 = self.depth(1.0)
            diluted, flux_d = self.depth(0.4)
        finally:
            im.lc = original
        self.assertGreater(undiluted, 0)
        self.assertAlmostEqual(0.4, diluted / undiluted, places=6)
        np.testing.assert_allclose(flux_d, 1 + 0.4 * (flux_1 - 1), atol=1e-12)


if __name__ == '__main__':
    unittest.main()
