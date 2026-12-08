import numpy as np
from foldedleastsquares import transitleastsquares
from foldedleastsquares.core import search_period
from foldedleastsquares.stats import spectra
from foldedleastsquares.validate import validate_args

SEARCH_ENGINES = ('cpu', 'gpu')


def check_search_engine(search_engine):
    """Raises ``ValueError`` for an unknown ``search_engine``."""
    if search_engine not in SEARCH_ENGINES:
        raise ValueError("search_engine must be one of " + str(SEARCH_ENGINES) + ", not '" + str(search_engine) + "'")


def gpu_power(time, flux, gpu_device_id=0, **kwargs):
    """
    The GPU equivalent of ``transitleastsquares(time, flux).power(**kwargs)``.

    The GPU (``gputls``) only computes the chi2 of every trial period, which is the expensive part. The winning period
    is then refitted with ``foldedleastsquares``, which also computes every statistic, so the returned object and its
    definitions are the ones of a CPU search.

    :param time: the time array
    :param flux: the normalized flux array
    :param gpu_device_id: the CUDA device
    :param kwargs: the arguments of ``transitleastsquares.power``; ``period_grid`` is mandatory
    :return: a ``transitleastsquaresresults``
    """
    try:
        from gputls import gtls
    except ModuleNotFoundError as error:
        if error.name == 'cupy':
            raise ImportError("search_engine='gpu' requires CuPy. Install a CuPy build matching the CUDA version of "
                              "this machine, e.g. 'python -m pip install cupy-cuda13x'.") from error
        raise
    periods = np.sort(np.asarray(kwargs['period_grid'], dtype=float))
    model = transitleastsquares(time, flux)
    model, _ = validate_args(model, {**kwargs, 'period_grid': periods})
    gpu_args = {name: getattr(model, name) for name in (
        'period_min', 'period_max', 'n_transits_min', 'T0_fit_margin', 'oversampling_factor', 'duration_grid_step',
        'transit_template', 'transit_depth_min', 'R_star', 'R_star_min', 'R_star_max', 'M_star', 'M_star_min',
        'M_star_max', 'u', 'limb_dark')}
    # No dy: both libraries rescale a given one to mean 1, which changes the chi2 scale the SDE depends on
    gpu_results = gtls(t=model.t, y=model.y, verbose=False).power(periods=periods, GPUDeviceID=gpu_device_id,
                                                                  **gpu_args)
    # As in foldedleastsquares, no period can be worse than a flat line, whose chi2 is the number of points
    chi2 = np.minimum(np.asarray(np.ma.getdata(gpu_results.chi2), dtype=float), len(model.y))
    return _tls_results(model, periods, chi2)


def _tls_results(model, periods, chi2):
    """Builds the ``foldedleastsquares`` results object from a chi2 spectrum computed elsewhere."""
    generator = model.transit_template_generators[model.transit_template]
    durations = generator.duration_grid(periods, shortest=1 / len(model.t), log_step=model.duration_grid_step)
    maxwidth_in_samples = int(np.max(durations) * np.size(model.y))
    maxwidth_in_samples += maxwidth_in_samples % 2
    lc_cache_overview, lc_arr = generator.get_cache(
        period_grid=periods, durations=durations, maxwidth_in_samples=maxwidth_in_samples, per=model.per, rp=model.rp,
        a=model.a, inc=model.inc, ecc=model.ecc, w=model.w, u=model.u, limb_dark=model.limb_dark)
    chi2_baseline = len(model.y)
    no_transits_were_fit = len(chi2) > 1 and np.max(chi2) == np.min(chi2)
    best_period = periods[0] if no_transits_were_fit else \
        periods[np.argmax(spectra(chi2, model.oversampling_factor, chi2_baseline)[2])]
    _, _, best_row, depth = search_period(
        generator, best_period, t=model.t, y=model.y, dy=model.dy, transit_depth_min=model.transit_depth_min,
        R_star_min=model.R_star_min, R_star_max=model.R_star_max, M_star_min=model.M_star_min,
        M_star_max=model.M_star_max, lc_arr=lc_arr, lc_cache_overview=lc_cache_overview,
        T0_fit_margin=model.T0_fit_margin)
    chi2red = chi2 / (len(model.t) - 4)
    return generator.calculate_results(
        no_transits_were_fit, chi2, chi2red, np.min(chi2), np.min(chi2red), periods, np.full(len(periods), depth),
        model, lc_arr, best_row, periods, durations, lc_cache_overview["duration"][best_row], maxwidth_in_samples,
        chi2_baseline)
