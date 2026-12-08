"""The GPU search: the statistics are the ones of the CPU search, whatever computes the spectrum."""
import sys
import warnings
from types import ModuleType, SimpleNamespace
from unittest import mock

import numpy as np
import pytest
from foldedleastsquares import transitleastsquares

from tkmatrix.gtls_search import check_search_engine, gpu_power
from tkmatrix.tkmatrix_class import MATRIX

PERIODS = np.linspace(3.5, 4.5, 400)
ARGS = dict(period_grid=PERIODS, period_min=3.5, period_max=4.5, u=(0.48, 0.19), R_star=1.0, R_star_min=0.9,
            R_star_max=1.1, M_star=1.0, M_star_min=0.9, M_star_max=1.1, show_progress_bar=False, use_threads=1,
            transit_template="default", n_transits_min=2)


def _curve():
    time = np.arange(1.0, 40.0, 0.02)
    flux = 1 + np.random.default_rng(3).normal(0.0, 5e-4, len(time))
    flux[np.abs((time - 2.3 + 2.0) % 4.0 - 2.0) < 0.08] -= 0.008
    return time, flux


class _CpuAsGpu:
    """A ``gputls.gtls`` whose chi2 spectrum is the CPU one, so both searches start from the same numbers."""

    def __init__(self, t, y, verbose, dy=None):
        self.t, self.y, self.dy = t, y, dy

    def power(self, periods, GPUDeviceID, **kwargs):
        results = transitleastsquares(self.t, self.y, self.dy).power(
            period_grid=periods, use_threads=1, show_progress_bar=False, **kwargs)
        return SimpleNamespace(chi2=np.ma.array(results.chi2))


@pytest.fixture
def fake_gputls(monkeypatch):
    module = ModuleType("gputls")
    module.gtls = _CpuAsGpu
    monkeypatch.setitem(sys.modules, "gputls", module)


def test_gpu_search_returns_what_the_cpu_search_returns(fake_gputls):
    time, flux = _curve()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gpu = gpu_power(time, flux, **ARGS)
        cpu = transitleastsquares(time, flux).power(**ARGS)

    for name in ("period", "T0", "duration", "depth", "snr", "SDE", "FAP", "odd_even_mismatch",
                 "distinct_transit_count", "transit_times", "transit_depths"):
        np.testing.assert_allclose(getattr(gpu, name), getattr(cpu, name), rtol=1e-6, err_msg=name)


@pytest.mark.parametrize("search_engine, uses_gpu", [("cpu", False), ("gpu", True)])
def test_recovery_runs_on_the_requested_engine(search_engine, uses_gpu):
    time, flux = _curve()
    result = SimpleNamespace(snr=1.0, SDE=1.0, duration=0.1, period=4.0, T0=2.3, transit_times=[2.3])

    with mock.patch("tkmatrix.tkmatrix_class.gpu_power", return_value=result) as gpu, \
            mock.patch("tkmatrix.tkmatrix_class.transitleastsquares") as cpu:
        cpu.return_value.power.return_value = result
        MATRIX.tls_search(time, flux, 1.0, 0.9, 1.1, 1.0, 0.9, 1.1, (0.48, 0.19), 2.3, 4.0, 3.5, 4.5, 5, 1, "default",
                          "biweight", 0, 2, 1, PERIODS, "period-epoch", search_engine)

    assert gpu.called == uses_gpu
    assert cpu.return_value.power.called != uses_gpu


@pytest.mark.parametrize("search_engine", ["gpu_approximate", "cuda", None])
def test_unknown_engines_are_refused(search_engine):
    with pytest.raises(ValueError, match="search_engine must be one of"):
        check_search_engine(search_engine)


def test_real_gpu_finds_the_period_of_the_cpu_search():
    cupy = pytest.importorskip("cupy")
    pytest.importorskip("gputls")
    try:
        cupy.cuda.runtime.getDeviceCount()
    except cupy.cuda.runtime.CUDARuntimeError as error:
        pytest.skip(f"no working CUDA device: {error}")
    time, flux = _curve()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gpu = gpu_power(time, flux, **ARGS)
        cpu = transitleastsquares(time, flux).power(**ARGS)

    assert gpu.period == cpu.period
    np.testing.assert_allclose(gpu.snr, cpu.snr, rtol=0.01)
