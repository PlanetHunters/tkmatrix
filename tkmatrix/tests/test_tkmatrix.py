import os
import re
import shutil
import unittest
import numpy as np
import lcbuilder.constants
import pytest
from lcbuilder.star.starinfo import StarInfo

from tkmatrix.tkmatrix_class import MATRIX


# Injection and recovery on a real star: the star is downloaded from MAST (measured: with the sockets closed only test_inject_inputs
# runs). The two that take more than a minute are slow (92 s and 601 s on 2 threads).
pytestmark = pytest.mark.integration


CURVE = re.compile(r"P(\d+\.\d+)_R(\d+\.\d+)_T(\d+\.\d+)\.csv")


def injected_curves(inject_dir):
    """
    The curves that an injection wrote, as {(period, radius): [epochs]}, read from their names. What is checked is which scenarios were
    injected, not how many entries the directory has: lcbuilder writes its own files in it, and how many has changed between its versions.
    """
    curves = {}
    for name in os.listdir(inject_dir):
        match = CURVE.fullmatch(name)
        if match:
            curves.setdefault((float(match[1]), float(match[2])), []).append(float(match[3]))
    return curves


def assert_injected(test, inject_dir, periods, radii, phases):
    """The directory has the curves of exactly these periods and radii, with this number of different epochs each."""
    curves = injected_curves(inject_dir)
    test.assertEqual({(float(period), float(radius)) for period in periods for radius in radii}, set(curves))
    for scenario, epochs in curves.items():
        test.assertEqual(phases, len(set(epochs)), scenario)


class TestsMatrix(unittest.TestCase):
    @pytest.mark.network
    @pytest.mark.slow
    def test_inject_one(self):
        target = "TIC 220513363"
        matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, ".", exposure_time=120)
        inject_dir = None
        try:
            inject_dir, period_grid, radius_grid = matrix.inject(1, 5, 5, 3, 3, 3, 3)
            assert_injected(self, inject_dir, [5.0], [3.0], 1)         # a grid of 3 equal periods and radii is one scenario
            self.assertEqual([1], matrix.search_input.sectors)
            self.assertAlmostEqual(0.47, matrix.search_input.star_info.mass, 2)
            self.assertAlmostEqual(0.44, matrix.search_input.star_info.mass_min, 2)
            self.assertAlmostEqual(0.5, matrix.search_input.star_info.mass_max, 2)
            self.assertAlmostEqual(0.18, matrix.search_input.star_info.radius, 2)
            self.assertAlmostEqual(0.076, matrix.search_input.star_info.radius_min, 3)
            self.assertAlmostEqual(0.284, matrix.search_input.star_info.radius_max, 3)
            self.assertEqual("TIC 220513363", matrix.object_info.mission_id())
            self.assertEqual("TIC 220513363", matrix.search_input.target)
            self.assertAlmostEqual(0.47, matrix.search_input.mstar.value, 2)
            self.assertAlmostEqual(0.44, matrix.search_input.mstar_min.value, 2)
            self.assertAlmostEqual(0.5, matrix.search_input.mstar_max.value, 2)
            self.assertAlmostEqual(0.18, matrix.search_input.rstar.value, 2)
            self.assertAlmostEqual(0.076, matrix.search_input.rstar_min.value, 3)
            self.assertAlmostEqual(0.284, matrix.search_input.rstar_max.value, 3)
            self.assertEqual(".", matrix.search_input.dir)
            matrix.recovery(inject_dir, 5, detrend_ws=0, oversampling=0.1)
            result_files = set(os.listdir(inject_dir))
            self.assertTrue({"a_tls_report.csv", "a_tls_report_per_run.csv", "matrix.log"}.issubset(result_files))
            self.assertFalse(any(file.startswith("P") and file.endswith(".csv") for file in result_files))
        finally:
            if inject_dir is not None:
                shutil.rmtree(inject_dir, ignore_errors=True)

    @pytest.mark.network
    @pytest.mark.slow
    def test_inject_9_preserve(self):
        target = "TIC 220513363"
        matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, ".", True, exposure_time=120)
        inject_dir = None
        try:
            inject_dir, period_grid, radius_grid = matrix.inject(1, 3, 5, 3, 1, 3, 3)
            matrix.recovery(inject_dir, 5, detrend_ws=0, oversampling=0.1)
            matrix.plot_results(target, inject_dir)
            # What tkmatrix promises with preserve=True: the 9 injected curves (3 periods x 1 phase x 3 radii), the two reports, the
            # plot and the log. The number of entries is not a promise: what lcbuilder writes in the same directory changes with it
            # (20 entries until lcbuilder 0.27.1 stopped one of its plots, 19 since).
            assert_injected(self, inject_dir, [3.0, 4.0, 5.0], [1.0, 2.0, 3.0], 1)
            files = set(os.listdir(inject_dir))
            self.assertTrue({"a_tls_report.csv", "a_tls_report_per_run.csv", "inj-rec.png", "matrix.log"}.issubset(files))
        finally:
            if inject_dir is not None:
                shutil.rmtree(inject_dir, ignore_errors=True)

    @pytest.mark.network
    def test_inject_four(self):
        target = "TIC 220513363"
        matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, ".", exposure_time=120)
        inject_dir = None
        try:
            inject_dir, period_grid, radius_grid = matrix.inject(1, 5, 5.1, 2, 3, 3.1, 2)
            assert_injected(self, inject_dir, [5.0, 5.1], [3.0, 3.1], 1)
        finally:
            if inject_dir is not None:
                shutil.rmtree(inject_dir, ignore_errors=True)

    @pytest.mark.network
    def test_inject_multiphase(self):
        target = "TIC 220513363"
        matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, ".", exposure_time=120)
        inject_dir = None
        try:
            inject_dir, period_grid, radius_grid = matrix.inject(2, 5, 5, 1, 3, 3, 1)
            assert_injected(self, inject_dir, [5.0], [3.0], 2)
        finally:
            if inject_dir is not None:
                shutil.rmtree(inject_dir, ignore_errors=True)

    def test_inject_inputs(self):
        target = "TIC 305048087"
        matrix = MATRIX(target, [2], lcbuilder.constants.SPOC_AUTHOR, ".", exposure_time=120)
        inject_dir = None
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(2, 5, 5.1, 2, 3, 3.1, "ho")
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(2, 5, 5.1, 2, 3, 3.1, -0.1)
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(2, 5, 5.1, 2, 3, -3.1, 2)
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(2, 5, 5.1, 2, -3, 3.1, 2)
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(2, 5, 5.1, -2, 3, 3.1, 2)
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(2, 5, -5.1, 2, 3, 3.1, 2)
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(2, -5, 5.1, 2, 3, 3.1, 2)
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)
        with(pytest.raises(AssertionError)):
            inject_dir, period_grid, radius_grid = matrix.inject(-2, 5, 5.1, 2, 3, 3.1, 2)
        if inject_dir is not None:
            shutil.rmtree(inject_dir, ignore_errors=True)

    @pytest.mark.network
    def test_inject_dir(self):
        inject_dir1 = None
        inject_dir2 = None
        target = "TIC 305048087"
        matrix = MATRIX(target, [2], lcbuilder.constants.SPOC_AUTHOR, ".", exposure_time=120)
        try:
            inject_dir1, period_grid, radius_grid = matrix.inject(2, 5, 5, 1, 3, 3, 1)
            self.assertTrue(os.path.isdir(inject_dir1))
            inject_dir2, period_grid, radius_grid = matrix.inject(2, 5, 5, 1, 3, 3, 1)
            self.assertTrue(os.path.isdir(inject_dir2))
        finally:
            if inject_dir1 is not None:
                shutil.rmtree(inject_dir1, ignore_errors=True)
            if inject_dir2 is not None:
                shutil.rmtree(inject_dir2, ignore_errors=True)

    @pytest.mark.network
    def test_star_info(self):
        target = "TIC 220513363"
        star_info = StarInfo(target, (0.2, 0.5), 2000, 1.2, None, None, 0.5, 0.1, 0.2, 0.7, 0.15, 0.05, None, None)
        matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, ".", False, star_info, exposure_time=120)
        inject_dir = None
        try:
            inject_dir, period_grid, radius_grid = matrix.inject(1, 5, 5, 1, 3, 3, 1)
            assert_injected(self, inject_dir, [5.0], [3.0], 1)
            self.assertEqual((0.2, 0.5), matrix.search_input.star_info.ld_coefficients)
            self.assertEqual(2000, matrix.search_input.star_info.teff)
            self.assertAlmostEqual(0.7, matrix.search_input.star_info.mass)
            self.assertAlmostEqual(0.55, matrix.search_input.star_info.mass_min)
            self.assertAlmostEqual(0.75, matrix.search_input.star_info.mass_max)
            self.assertAlmostEqual(0.5, matrix.search_input.star_info.radius)
            self.assertAlmostEqual(0.4, matrix.search_input.star_info.radius_min)
            self.assertAlmostEqual(0.7, matrix.search_input.star_info.radius_max)
        finally:
            if inject_dir is not None:
                shutil.rmtree(inject_dir, ignore_errors=True)
        matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, ".", exposure_time=120)
        inject_dir = None
        try:
            inject_dir, period_grid, radius_grid = matrix.inject(1, 5, 5, 1, 3, 3, 1)
            assert_injected(self, inject_dir, [5.0], [3.0], 1)
            self.assertEqual((0.1258, 0.235), matrix.search_input.star_info.ld_coefficients)
            self.assertEqual(31000.0, matrix.search_input.star_info.teff)
            self.assertAlmostEqual(0.47, matrix.search_input.star_info.mass)
            self.assertAlmostEqual(0.44, matrix.search_input.star_info.mass_min)
            self.assertAlmostEqual(0.5, matrix.search_input.star_info.mass_max)
            self.assertAlmostEqual(0.18, matrix.search_input.star_info.radius)
            self.assertAlmostEqual(0.076, matrix.search_input.star_info.radius_min)
            self.assertAlmostEqual(0.284, matrix.search_input.star_info.radius_max)
        finally:
            if inject_dir is not None:
                shutil.rmtree(inject_dir, ignore_errors=True)

    @pytest.mark.network
    def test_inject_grids(self):
        target = "TIC 220513363"
        matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, ".", exposure_time=120)
        inject_dir = None
        period_grid_expected = [1, 2, 3, 8, 20]
        radius_grid_expected = [1.1, 1.4, 2, 2.5]
        try:
            inject_dir, period_grid, radius_grid = matrix.inject(1, 5, 5.1, 2, 3, 3.1, 2, period_grid=period_grid_expected,
                                                                 radius_grid=radius_grid_expected)
            assert_injected(self, inject_dir, period_grid_expected, radius_grid_expected, 1)
            np.testing.assert_array_equal(period_grid, period_grid_expected)
            np.testing.assert_array_equal(radius_grid, radius_grid_expected)
        finally:
            if inject_dir is not None:
                shutil.rmtree(inject_dir, ignore_errors=True)


if __name__ == '__main__':
    unittest.main()
