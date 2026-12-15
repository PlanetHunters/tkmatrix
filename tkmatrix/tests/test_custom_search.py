"""CUSTOM_SEARCH_ALGORITHM: a search class provided by the user receives what the interface promises."""
import inspect
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import yaml
from lcbuilder.helper import LcbuilderHelper
from lcbuilder.star.starinfo import StarInfo

from tkmatrix.__main__ import extract_custom_class
from tkmatrix.custom_algorithms.custom_search import CustomSearchAlgorithm
from tkmatrix.tests.service_errors import check_command
from tkmatrix.tkmatrix_class import MATRIX

NOT_FOUND = ([False], [1.0], [1.0], [0], [0.1], [3.0], [0.0])

USER_SEARCH = '''
from tkmatrix.custom_algorithms.custom_search import CustomSearchAlgorithm


class UserSearch(CustomSearchAlgorithm):
    def search(self, time, flux, rstar, rstar_min, rstar_max, mass, mstar_min, mstar_max, ab, epoch, period, min_period,
               max_period, min_snr, cores, transit_template, detrend_method, ws, transits_min_count,
               signal_selection_mode, run_limit, oversampling, period_match_tolerance, epoch_match_tolerance):
        assert oversampling >= 1
        # The tolerances go into the report, so that the test sees which ones arrived.
        return [True], [9.0], [period_match_tolerance], [0], [epoch_match_tolerance], [period], [epoch]
'''


class RecordingSearch(CustomSearchAlgorithm):
    """Binds what it is called with to the names of the interface, as a class that follows it would."""

    def search(self, *args, **kwargs):
        self.received = inspect.signature(CustomSearchAlgorithm.search).bind(self, *args, **kwargs).arguments
        return NOT_FOUND


# Every value is different, so two swapped arguments cannot pass for each other.
TIME = np.arange(0, 27, 0.02)
SENT = dict(time=TIME, flux=np.ones_like(TIME), rstar=1.0, rstar_min=0.91, rstar_max=1.11, mass=1.01, mstar_min=0.92,
            mstar_max=1.12, ab=(0.25, 0.4), epoch=2.3, period=4.0, min_period=0.6, max_period=8.0, min_snr=5,
            transit_template="tls", detrend_method="biweight", ws=0.7, transits_min_count=2, run_limit=3,
            signal_selection_mode="period-epoch", cores=6, period_match_tolerance=0.013, epoch_match_tolerance=0.017)
STAR = StarInfo(radius=1.0, mass=1.0)


def search_with(algorithm):
    return MATRIX.search(**SENT, custom_search_algorithm=algorithm, oversampling=4, star_info=STAR, search_engine="cpu")


def test_every_argument_arrives_under_its_name():
    _, oversampling = LcbuilderHelper.calculate_period_grid(TIME, 0.6, 8.0, 4, STAR, 2)
    algorithm = RecordingSearch()

    result = search_with(algorithm)

    received = {name: value for name, value in algorithm.received.items() if name != "self"}
    expected = {**SENT, "oversampling": oversampling}
    assert result == NOT_FOUND
    assert received.pop("time") is expected.pop("time")
    assert received.pop("flux") is expected.pop("flux")
    assert received == expected


def test_a_class_loaded_from_the_file_of_the_user_is_called(tmp_path):
    (tmp_path / "UserSearch.py").write_text(USER_SEARCH, encoding="utf-8")

    result = search_with(extract_custom_class(str(tmp_path / "UserSearch.py")))

    assert result == ([True], [9.0], [0.013], [0], [0.017], [4.0], [2.3])


# The command asks MAST for the star even with FILE and STAR in the properties (network).
@pytest.mark.e2e
@pytest.mark.network
def test_the_command_runs_the_search_of_the_user(tmp_path):
    time = np.arange(1500, 1520, 10 / 1440)
    flux = 1 + np.random.default_rng(1).normal(0, 5e-4, len(time))
    pd.DataFrame({"time": time, "flux": flux, "flux_err": 5e-4}).to_csv(tmp_path / "lc.csv", index=False)
    (tmp_path / "UserSearch.py").write_text(USER_SEARCH, encoding="utf-8")
    (tmp_path / "properties.yaml").write_text(yaml.safe_dump({
        "TARGET": "TIC 305048087", "FILE": str(tmp_path / "lc.csv"), "AUTHOR": "SPOC", "SECTORS": [1],
        "EXPOSURE_TIME": 600, "PERIOD_GRID": [2, 4], "RADIUS_GRID": [2, 4], "PHASES": 1, "MAX_PERIOD_SEARCH": 6,
        "CPUS": 1, "PERIOD_MATCH_TOLERANCE": 0.013, "EPOCH_MATCH_TOLERANCE": 0.017,
        "CUSTOM_SEARCH_ALGORITHM": str(tmp_path / "UserSearch.py"),
        "STAR": {"MASS": 1.0, "MASS_LOWER_ERROR": 0.1, "MASS_UPPER_ERROR": 0.1, "RADIUS": 1.0,
                 "RADIUS_LOWER_ERROR": 0.05, "RADIUS_UPPER_ERROR": 0.05, "TEFF": 5700, "LUM": 1.0, "LOGG": 4.4,
                 "RA": 10.0, "DEC": 10.0, "LD_COEFFICIENTS": [0.25, 0.4]}}), encoding="utf-8")

    run = subprocess.run([sys.executable, "-W", "ignore", "-m", "tkmatrix", "--properties",
                          str(tmp_path / "properties.yaml"), "--dir", str(tmp_path)],
                         capture_output=True, text=True, timeout=600)

    check_command(run)
    report = pd.read_csv(tmp_path / "TIC305048087_ir_0" / "a_tls_report.csv")
    assert sorted(zip(report["period"], report["radius"])) == [(2, 2), (2, 4), (4, 2), (4, 4)]
    assert report["found"].all()
    assert set(report["sde"]) == {0.013} and set(report["duration_found"]) == {0.017}
