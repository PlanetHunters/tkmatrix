# Changelog

This file starts with the pull request that introduced it. What happened before is in the history of the repository and in its
releases on GitHub and PyPI.

## Unreleased

### Changed

- `lcbuilder` 1.0.1: masking known objects of interest no longer erases the flux errors, and the automatic detrending
  only reports a periodicity when the amplitude of the peak is above 800 ppm and it is significant.

### Fixed

- Forked workers died when the parent process had already run a parallel `numba` kernel (`wotan` 2, TLS 2) on the GNU
  OpenMP threading layer: the recovery stopped with a misleading "lack of memory" error and the other pools waited for
  ever. `tkmatrix` now selects the `workqueue` layer unless `NUMBA_THREADING_LAYER` is set. `workqueue` does not admit
  parallel kernels called from several threads at once.

### Breaking

- The GPU recovery is gone: `SEARCH_ENGINE` in the properties (a `gpu` value logs a warning and runs on the CPU), the
  `search_engine` argument of `MATRIX`, `tkmatrix/gtls_search.py` and the `gputls` dependency. TLS on the CPU is now fast
  enough.
- `lcbuilder` 1.0.0: the recovery uses upstream `transitleastsquares` 2.5.2 instead of the `foldedleastsquares` fork, and
  `wotan` 2.1.6. The fork's `tailed` and `custom` transit templates do not exist there, and the SDE values differ slightly
  (the fork corrected the power spectrum further). The GP detrending asks wotan to clip outliers (`robust=True`), which it
  did by itself before.
- `batman-package` is declared: it only came through the fork.

### Added

- `DILUTION_FACTOR` (`MATRIX.inject(..., dilution_factor=...)`): the fraction of the aperture flux that comes from the
  target star, in (0, 1]. The injected transits are diluted by it, as the light of other stars in the aperture would dilute
  a real one: it goes to ellc as third light, `light_3 = (1 - DILUTION_FACTOR) / DILUTION_FACTOR`, and the batman fallback
  scales the depth by hand. `1`, the default, injects as before. It is meant for curves that are not corrected for that
  light, such as a star with an unresolved companion; SPOC PDCSAP curves are already corrected with `CROWDSAP`.
- `--resume` (`MATRIX.recovery(..., resume=True)`): an interrupted photometric run is continued where it stopped instead of
  starting again. The reports were already written scenario by scenario; now the run reopens its directory (the last
  `*_ir_<n>` with an `a_tls_report.csv`, `MATRIX.resumable_inject_dir`), keeps the reports, skips the scenarios already in
  them and does not inject again: the star parameters and the limb darkening come back from `lcbuilder`'s `params_star.csv`
  (`MATRIX.restore_state`), so resuming needs no MAST query. A recovery cut after part of its scenarios and resumed gives the
  same report as an uninterrupted one (`tkmatrix/tests/test_resume.py`); the found durations may differ in the last digit,
  because the stellar limits are rebuilt from the errors written in `params_star.csv`.

### Fixed

- `CUSTOM_SEARCH_ALGORITHM`: a search that followed the interface (`CustomSearchAlgorithm.search`) failed in every scenario
  with `missing 1 required positional argument`, because the recovery did not pass `oversampling`. It does now, so **a class
  written without that parameter to avoid the error has to add it**, between `run_limit` and `period_match_tolerance`.
- The nightly workflow was red every night: its second command selected no test, which is an error for pytest, and so GitHub never
  kept the downloads between nights. An outage of MAST inside a command launched by a test is now a skip, as in the other tests,
  and a light curve whose download was cut is removed from the cache before the retry.
- tkmatrix no longer requires `mock==5.2.0` and `pyparsing==3.2.3`, which it never imports (the tests use `unittest.mock`, and
  matplotlib asks for the `pyparsing` it needs). They made it impossible to install it together with SHERLOCK, which pins
  `mock==4.0.3` and, through dearwatson, `pyparsing==2.4.7`.
- The user guide and `properties.yaml` offered `FIT_METHOD: grazing`, which the recovery refuses.
- `docs/AGENTS_USER.md` says how to use `MATRIX` from Python, what to do when something goes wrong and how to cite, and has
  the GPU recovery in its own section.

### Added

- `lcbuilder` 0.28.2, which brings `foldedleastsquares` 1.1.15: the same search results, with the work after the period
  search (final epoch fit, pink noise, data cleaning) much faster, which is most of a GPU search.
- `SEARCH_ENGINE: 'gpu'` (`search_engine='gpu'`) runs the TLS recovery on the GPU with `gputls` 2.2.7: the GPU scans the
  periods and `foldedleastsquares` refits the best one and computes its statistics. It needs CuPy, installed by hand. Until
  now the option was accepted and silently ignored: the search ran on the CPU. `gpu_approximate` and other values, which
  were ignored too, are now refused.
- The tests have a strategy (`docs/TESTING.md`): every test has a type (`unit` by default, `integration`, `e2e`, `smoke`,
  `regression`, `perf`) and may have conditions (`network`, `slow`), declared in `pytest.ini` and added by `conftest.py`.
  A `network` test is skipped, not failed, when MAST cannot be reached or answers an error (`tkmatrix/tests/service_errors.py`).
- `tox -e py311-gha` (offline and not slow, in parallel, with the sockets closed), `py311-local` (network and slow) and
  `py311-nightly`. `tox` alone runs `gha` and `local`, which is every test.
- A nightly workflow for the tests that need MAST; the pull request workflow runs `py311-gha` and a `package` job.
- `tools/verify_package.sh` (build the package, install it in a clean environment, check the packaged data, the imports, the
  command and `pip check`) and `tools/verify_release.sh` (the same for a published version, in a clean container).
- `tkmatrix/tests/test_docs_commands.py`: the commands and the properties that the documents show must exist.
- `docs/AGENTS_USER.md`, a guide for people who use tkmatrix with an AI agent, and a pull request template with a `Docs` section.

### Fixed

- The tests no longer count the entries of a directory; they check the names. `test_inject_9_preserve` (`network`, `slow`) asserted that the
  injection directory had 20 entries and had 19 since `lcbuilder` 0.27.1 stopped one of its plots, so the release gate (`py311-local`) was red and
  `release.sh --tests` aborted: it was not a defect of `tkmatrix`, which does not promise what `lcbuilder` writes in the same directory. The injection
  tests (`test_inject_one`, `_four`, `_multiphase`, `_grids`, the two of the star information, `_9_preserve`) read the injected curves from their names
  (`P005.00_R03.00_T1326.80.csv`) and check which periods, radii and how many epochs were injected; `test_make_model_injects_transit_with_ellc` checks
  the name of the curve; the radial-velocity test of the kept files compares the names before and after the failure.

### Changed

- `lcbuilder` 0.28.0 (it was 0.27.1): it no longer lists everything the archives hold for the target unless asked (10 to 35 s per light curve of
  a search, only written to the log) and skips the authors that have no data of the mission. `build_object_info` and `build` take the same
  arguments as before for what tkmatrix passes; the injection and the recoveries of `tls` and `bls-periodogram` were run on it, with the same
  report for `bls-periodogram` as with the threads fix alone.
- Every pool of the package (`Pool` of `inject`, `inject_rv` and `rv.py`, `ProcessPoolExecutor` of `recovery` and `recovery_rv`) starts its
  workers with `tkmatrix.threads.one_thread_per_worker`: the BLAS and OpenMP libraries work with one thread in each worker, so that a
  machine whose BLAS splits an operation over every core on its own (the BLS search on an Ubuntu server, reported by the owner) does not
  run `cores x cores` threads. A test fails for a pool without the initializer. `threadpoolctl>=3.1.0` is now declared in `setup.py`
  (scikit-learn brought it in already).
- `release.sh --tests` runs `py311-gha` and `py311-local` (every test) and then `tools/verify_package.sh` on the package that it is
  going to publish.
- The pull request workflow no longer runs the tests that download from MAST (the whole suite took 26 minutes and a timeout of MAST
  failed `test_inject_dir`); they run at night and in the release, where a service error is a skip.
- `AGENTS.md`: the version, the dependencies and the tests that it listed were out of date, and it has the rule that every pull
  request updates the documentation, everywhere, in the same pull request.

### Fixed

- README, installation page: `python3.8` (the package needs Python 3.11 or newer), "SHERLOCK" where it meant MATRIX, a path of the
  `Dockerfile` that does not exist, and `a_tls_report.png`, a file that is not written (it is `inj-rec.png`).
