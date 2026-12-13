"""--resume: continue an interrupted photometric run where it stopped (e.g. after the computer is switched off)."""
import os
import shutil
import tempfile
import unittest

import lcbuilder.constants
import pandas as pd
import pytest

from tkmatrix.tkmatrix_class import MATRIX

REPORT_COLUMNS = ['period', 'radius', 'epoch', 'duration_found', 'period_found', 'epoch_found', 'found', 'snr', 'sde',
                  'run']


def write_report(directory, rows=()):
    os.makedirs(directory, exist_ok=True)
    pd.DataFrame(list(rows), columns=REPORT_COLUMNS).to_csv(os.path.join(directory, "a_tls_report.csv"), index=False)
    pd.DataFrame(list(rows), columns=REPORT_COLUMNS).to_csv(os.path.join(directory, "a_tls_report_per_run.csv"),
                                                            index=False)


class TestResumableInjectDir(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def test_last_run_with_a_report(self):
        write_report(os.path.join(self.dir, "TIC1_ir_0"))
        write_report(os.path.join(self.dir, "TIC1_ir_2"))
        os.makedirs(os.path.join(self.dir, "TIC1_ir_10"))          # injection interrupted: no report, nothing to resume
        os.makedirs(os.path.join(self.dir, "other"))
        self.assertEqual(os.path.join(self.dir, "TIC1_ir_2") + "/", MATRIX.resumable_inject_dir(self.dir))

    def test_runs_ordered_by_number_not_by_name(self):
        write_report(os.path.join(self.dir, "TIC1_ir_9"))
        write_report(os.path.join(self.dir, "TIC1_ir_10"))
        self.assertEqual(os.path.join(self.dir, "TIC1_ir_10") + "/", MATRIX.resumable_inject_dir(self.dir))

    def test_nothing_to_resume(self):
        os.makedirs(os.path.join(self.dir, "TIC1_ir_0"))
        self.assertIsNone(MATRIX.resumable_inject_dir(self.dir))


class TestRestoreState(unittest.TestCase):
    """The star of an interrupted run comes back from lcbuilder's params_star.csv, without MAST."""

    def setUp(self):
        self.dir = tempfile.mkdtemp() + "/"

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def star_file(self):
        pd.DataFrame([{"obj_id": "TIC 1", "ra": 10.0, "dec": -20.0, "R_star": 0.1058, "R_star_lerr": 0.0053,
                       "R_star_uerr": 0.0053, "M_star": 0.0673, "M_star_lerr": 0.0067, "M_star_uerr": 0.0067,
                       "Teff_star": 2600, "Teff_star_lerr": 200, "Teff_star_uerr": 200, "ld_a": 0.3685, "ld_b": 0.5069,
                       "logg": 5.2, "logg_err": 0.1, "lum": 0.00025}]).to_csv(self.dir + "params_star.csv", index=False)

    def test_limits_are_the_value_minus_and_plus_the_errors(self):
        self.star_file()
        write_report(self.dir)
        matrix = MATRIX("TIC 1", [1], lcbuilder.constants.SPOC_AUTHOR, self.dir, exposure_time=120)
        self.assertTrue(matrix.restore_state(self.dir))
        star = matrix.search_input.star_info
        self.assertAlmostEqual(0.1005, star.radius_min)
        self.assertAlmostEqual(0.1111, star.radius_max)
        self.assertAlmostEqual(0.0606, star.mass_min)
        self.assertAlmostEqual(0.0740, star.mass_max)
        self.assertEqual((0.3685, 0.5069), tuple(matrix.search_input.ab))
        self.assertAlmostEqual(0.1058, matrix.search_input.rstar.value)

    def test_no_restore_before_the_recovery_started(self):
        self.star_file()                                         # no a_tls_report.csv: the injection may be incomplete
        matrix = MATRIX("TIC 1", [1], lcbuilder.constants.SPOC_AUTHOR, self.dir, exposure_time=120)
        self.assertFalse(matrix.restore_state(self.dir))


@pytest.mark.integration
@pytest.mark.network
@pytest.mark.slow
class TestRecoveryResume(unittest.TestCase):
    """A recovery cut after its first scenario and resumed gives the same report as a run without interruption."""

    def test_resumed_report_equals_the_uninterrupted_one(self):
        target = "TIC 220513363"
        work = tempfile.mkdtemp()
        try:
            matrix = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, work, True, exposure_time=120)
            inject_dir, _, _ = matrix.inject(3, 5, 5, 1, 3, 3, 1)
            matrix.recovery(inject_dir, 5, detrend_ws=0, oversampling=0.1)
            full = pd.read_csv(inject_dir + "a_tls_report.csv").sort_values(["period", "radius", "epoch"])
            per_run = pd.read_csv(inject_dir + "a_tls_report_per_run.csv")
            self.assertEqual(3, len(full))
            # the interruption: only the first scenario reached the reports
            first = full.iloc[:1]
            first.to_csv(inject_dir + "a_tls_report.csv", index=False)
            per_run.merge(first[["period", "radius", "epoch"]]).to_csv(inject_dir + "a_tls_report_per_run.csv",
                                                                        index=False)
            resumed = MATRIX(target, [1], lcbuilder.constants.SPOC_AUTHOR, work, True, exposure_time=120)
            self.assertEqual(inject_dir, MATRIX.resumable_inject_dir(work))
            self.assertTrue(resumed.restore_state(inject_dir))
            resumed.recovery(inject_dir, 5, detrend_ws=0, oversampling=0.1, resume=True)
            again = pd.read_csv(inject_dir + "a_tls_report.csv").sort_values(["period", "radius", "epoch"])
            self.assertEqual(3, len(again))
            for column in ["period", "radius", "epoch", "found", "snr", "sde", "period_found", "epoch_found", "run"]:
                self.assertEqual(list(full[column].astype(str)), list(again[column].astype(str)), column)
        finally:
            shutil.rmtree(work, ignore_errors=True)
