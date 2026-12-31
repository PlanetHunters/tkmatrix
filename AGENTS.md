# AGENTS.md — tkmatrix

> Agent-facing guide for the `tkmatrix` (MATRIX ToolKit) project.

## Before Making Changes

Always understand the user's question or command fully before writing any code. If there is any ambiguity or doubt about what to change, ask clarifying questions. Only make edits when the action is clear and unambiguous. Do not assume intent — confirm it.

## Read the `docs/` folder first

The `docs/` folder says how the project is meant to be worked on. Before anything beyond a trivial edit, read what applies, and
update it in the same change when you change what it describes:

| When you... | Read |
|---|---|
| write, change, run or fix tests; decide where a check belongs; touch the CI, `tox.ini` or `release.sh` | `docs/TESTING.md`: the types of test, what runs at each stage of the life of a change, what a test may do |
| change a command, an option or a property | `tkmatrix/properties.yaml` (the reference), the README, `docs/AGENTS_USER.md` and the pages of `docs/source/`; `test_docs_commands.py` fails when a document shows a command or a property that does not exist |
| change a system requirement or the installation | `docs/source/installation.rst`, the README and the `Dockerfile`; the guide for users repeats the requirements |
| explain tkmatrix to a person who uses it | `docs/AGENTS_USER.md`, the guide that users copy as their `AGENTS.md` |

## Project Intent

**tkmatrix** (MATRIX ToolKit) is an injection-recovery software for exoplanet research. It creates grids of synthetic transiting exoplanet signals (varying periods, radii, and epochs) injected into real light curves, then attempts to recover them using transit search algorithms (TLS, BLS, etc.). A key feature is **multi-phase analysis**, where multiple epochs are tested for each period-radius combination, improving accuracy over traditional 2D approaches.

- **Package:** `tkmatrix`
- **Version:** `0.16.0` (the version is in `setup.py`; `release.sh` sets it)
- **Authors:** M. Devora-Pajares & F.J. Pozuelos
- **License:** MIT
- **Repository:** https://github.com/PlanetHunters/tkmatrix
- **Documentation:** https://tkmatrix.readthedocs.io/

## Architecture

```
tkmatrix/
├── __init__.py              # Package marker
├── __main__.py              # CLI entrypoint
├── tkmatrix_class.py        # MATRIX class — core engine
├── inject_model.py          # Light curve injection (batman + ellc)
├── inject_rv_model.py       # Radial Velocity injection
├── rv.py                    # RV injection, recovery and fitting, built on ravex
├── bayesian.py              # Bayesian analysis utilities
├── custom_algorithms/        # Pluggable search algorithms
│   ├── custom_search.py                # CustomSearchAlgorithm, the interface of CUSTOM_SEARCH_ALGORITHM
│   └── BlsCustomSearchAlgorithm.py     # bls-periodogram
├── ravex/                   # RV engine, pinned to a tag (git submodule). Never depend on `ravex` from PyPI: it is an unrelated package
├── properties.yaml          # Default/reference configuration schema
├── programmatic.py           # Example programmatic API usage
└── tests/                   # see docs/TESTING.md
    ├── test_rv_unit.py, test_ellc_dependency.py   # unit
    ├── test_rv_integration.py                      # integration, offline (only the loading of the star is stubbed)
    ├── test_tkmatrix.py, test_rv_e2e.py            # real MAST: network and slow
    ├── test_custom_search.py                       # a search of the user: unit, and the command (network)
    ├── test_docs_commands.py                       # smoke: the documents show commands and properties that exist
    └── service_errors.py, test_service_errors.py   # which errors are the service's and not the code's
```

### Key Classes

| Class | Role |
|-------|------|
| `MATRIX` | Core engine. Methods: `inject()`, `recovery()`, `plot_results()`. |
| `SearchInput` | Dataclass for search configuration. |
| `InjectModel` | Light curve injection logic using `batman` and `ellc`. |
| `InjectRvModel` | Radial velocity injection logic. |
| `RvFitter` | RV recovery and fitting. |
| `CustomSearchAlgorithm` | ABC for pluggable search algorithms (e.g., `BlsCustomSearchAlgorithm`). |

### Execution Flow

1. `__main__.py` parses CLI args, loads YAML properties, instantiates `MATRIX`.
2. `MATRIX.retrieve_object_data()` downloads/reads light curve via `lcbuilder`.
3. `MATRIX.inject()` creates a grid of period x radius x phase scenarios, spawns `InjectModel` per scenario, writes CSV files.
4. `MATRIX.recovery()` reads injected CSVs, runs TLS/BLS/custom search per file, writes `a_tls_report.csv`.
5. `MATRIX.plot_results()` reads reports, generates `inj-rec.png` heatmap.

## Entrypoints

No `console_scripts` in `setup.py`. Entry is via `python -m` module execution or library import.

### CLI Entrypoint

```bash
python3 -m tkmatrix --properties user-properties.yaml
```

Arguments:
- `--properties <path>` (required) — path to user YAML config
- `--dir <path>` (optional, default `./`) — working directory
- `--preserve` (optional flag) — keep injected curve CSVs after execution

### Programmatic / Library Entrypoint

```python
from tkmatrix.tkmatrix_class import MATRIX
from lcbuilder.star.starinfo import StarInfo
import lcbuilder.constants

target = "TIC 220513363"
matrix = MATRIX(
    target=target,
    sectors=[1],
    author=lcbuilder.constants.SPOC_AUTHOR,
    dir=".",
    exposure_time=120
)

inject_dir, period_grid, radius_grid = matrix.inject(
    phases=2,
    min_period=5, max_period=5, steps_period=1,
    min_radius=3, max_radius=3, steps_radius=1
)

matrix.recovery(
    inject_dir,
    snr_threshold=5,
    detrend_ws=0,
    detrend_method='biweight',
    fit_method='bls-periodogram',
    run_limit=2,
    custom_search_algorithm=None,
    min_period_search=0.5,
    max_period_search=25,
    oversampling=1,
    signal_selection_mode='period-epoch'
)

matrix.plot_results(target, inject_dir)
```

## Environment Setup

### Prerequisites

- Python `>= 3.11`
- `gfortran` — `ellc==1.9.0` is installed from its PyPI sdist and builds `libellc.so` with meson at install time
- `conda` (tox-conda is used for tests)

### Conda Environment Setup

```bash
cd /path/to/tkmatrix
conda create -n tkmatrix311 python=3.11
conda activate tkmatrix311

# Install the package (builds the ellc dependency, needs gfortran)
pip install -e .
# or install pinned deps first
pip install -r requirements.txt
```

### Docker (alternative)

```bash
docker build -t tkmatrix .
docker run -it -v $(pwd):/work tkmatrix
```

### Key Dependencies

| Package | Purpose |
|---------|---------|
| `lcbuilder==0.28.2` | Light curve building, object info, star catalogs |
| `transitleastsquares` | TLS search engine (comes through `lcbuilder`, which pins it exactly) |
| `lightkurve==2.5.0` | Mission data download |
| `batman-package==2.5.3` | Transit modeling |
| `numpy==2.1.1` | Core numerics |
| `astropy==7.0.1`, `astroquery==0.4.10` | Astronomy stack |
| `mock`, `pyparsing` | Not dependencies, on purpose: tkmatrix does not import them, and an exact version here blocks the installation next to SHERLOCK |
| `matplotlib==3.10.1`, `seaborn==0.13.2`, `corner==2.2.3` | Plotting |
| `Cython==3.0.6`, `numba==0.61.2`, `pybind11==2.11.1` | Compiled extensions |

## Build & Test

### Testing

The strategy, the stages of the life of a change and what a test may do are in **`docs/TESTING.md`**: read it before you write, run
or move a test. In short: every test has a type (`unit` is the default; `integration`, `e2e`, `smoke`, `regression`, `perf`) and may
have conditions (`network`: needs MAST; `slow`: about a minute or more), all declared in `pytest.ini` and added by `conftest.py`.

```bash
tox -e py311-gha     # what the pull request runs: offline and not slow, in parallel, with the sockets closed
tox -e py311-local   # what the gha stage leaves out: network and slow (the release runs both)
tox -e py311-nightly # what runs every night in the CI: the network and the slow tests, with retries
pytest -m "not network and not slow" tkmatrix/tests    # the same as gha, without tox, while you work
```

- `release.sh VERSION --tests` runs `py311-gha` and `py311-local` (every test), then `tools/verify_package.sh` on the package that
  it is going to publish. After the release, `tools/verify_release.sh VERSION [TIC_ID]` installs the published version from PyPI in a
  clean container.
- MAST is a shared service. A `network` test is **skipped, not failed,** when MAST cannot be reached or answers an error (see
  `tkmatrix/tests/service_errors.py`); a failed assertion or any error of the code still fails.
- The CI runs the same `py311-gha` and a `package` job on every pull request and push, and the network tests every night
  (`.github/workflows/tests.yml`, `nightly.yml`). Read the number of tests that ran, not only the colour: before this change the
  workflow ran every test (26 minutes) and failed twice, on a timeout of MAST and on `test_inject_9_preserve`.
- The submodule `tkmatrix/ravex` has to be checked out (`git submodule update --init`), or the tests of the radial velocities and the
  package check fail at import.

## Execution Recipes

### Use Case A: CLI Execution (Recommended)

1. Create a properties YAML file based on `user-properties.yaml` or files in `examples/`.
2. Run:
   ```bash
   python3 -m tkmatrix --properties my-properties.yaml
   ```
3. Optional flags:
   ```bash
   python3 -m tkmatrix --properties my-properties.yaml --preserve --dir /path/to/output
   ```

### Use Case B: Programmatic / Notebook Execution

```python
from tkmatrix.tkmatrix_class import MATRIX
from lcbuilder.star.starinfo import StarInfo
import lcbuilder.constants

target = "TIC 220513363"
matrix = MATRIX(
    target=target,
    sectors=[1],
    author=lcbuilder.constants.SPOC_AUTHOR,
    dir=".",
    exposure_time=120
)

inject_dir, period_grid, radius_grid = matrix.inject(
    phases=2,
    min_period=5, max_period=5, steps_period=1,
    min_radius=3, max_radius=3, steps_radius=1
)

matrix.recovery(
    inject_dir,
    snr_threshold=5,
    detrend_ws=0,
    detrend_method='biweight',
    fit_method='bls-periodogram',
    run_limit=2,
    custom_search_algorithm=None,
    min_period_search=0.5,
    max_period_search=25,
    oversampling=1,
    signal_selection_mode='period-epoch'
)

matrix.plot_results(target, inject_dir)
```

### Use Case C: Docker Execution

```bash
docker build -t tkmatrix .
docker run -it -v $(pwd):/work tkmatrix
# inside container:
python3 -m tkmatrix --properties /work/user-properties.yaml
```

### Use Case D: RV Injection & Recovery

The properties YAML supports an `RV:` block. When `RV.FILE` is provided, the tool will:
1. Run `recovery_rv_periods()` on the original RV file.
2. Inject synthetic RV signals (`inject_rv`).
3. Run RV recovery (`recovery_rv`).
4. Plot RV results.

If the top-level `PHASES` is empty, the photometric stage is skipped and the run is RV-only.

The search weights points by `rv_err`. `SNR` and `SDE` are computed from the square root of the GLS power, so `SNR_THRESHOLD` keeps its meaning. `epoch_found` in `a_rv_report.csv` holds the fitted phase in radians, not an epoch.

`RV.MIN_PERIOD_SEARCH` and `RV.PERIOD_MATCH_TOLERANCE` default to the global `MIN_PERIOD_SEARCH` and `PERIOD_MATCH_TOLERANCE`. The tolerance is relative, and on short baselines it can be finer than the period resolution of the search, which marks strong long-period signals as not found. `a_rv_report.csv` is rewritten at most every `RV_REPORT_SAVE_SECONDS` during recovery.

`found` follows the ravex `period+fap` criterion: the peak matches the injected period and its Baluev false alarm probability is below `RV.FAP_THRESHOLD`, 0.01 by default. A value above 1 disables the check. A matching peak above the threshold ends the search for that scenario, because going on would subtract the injected signal. `fap` is the last column of `a_rv_report.csv`, and the last element of the `recover_signal` and `recover_strongest_signal` tuples.

`plot_results` and `plot_diff` draw one cell around each grid value, and use a log axis for grids closer to geometric than arithmetic.

## Pools and threads

`MATRIX` runs its scenarios in `multiprocessing.Pool` (`inject`, `inject_rv`, the radial-velocity fits in `rv.py`) and in a
`ProcessPoolExecutor` (`recovery` with `bls-periodogram` and `recovery_rv`, which raise when a worker dies instead of waiting for
ever). **Every one of them starts its workers with `tkmatrix.threads.one_thread_per_worker`**: the BLAS and OpenMP libraries that numpy,
scipy and astropy load work with one thread in each worker, because the pool is the parallelism. A test (`tkmatrix/tests/test_threads.py`)
fails for a `Pool` or `ProcessPoolExecutor` without an `initializer`, and checks inside real workers that they end with one thread
per library. A new pool needs the initializer; the one of the recovery also sets the lock of the reports (`MATRIX._start_recovery_worker`).

The parallel `numba` kernels (`wotan` 2, TLS 2) also run with one thread in the workers. `tkmatrix` selects numba's `workqueue`
threading layer (`tkmatrix/__init__.py`): with the OpenMP one, a process forked after a parallel kernel is terminated when it runs
another. `workqueue` does not admit parallel kernels called from several threads at once.

What was measured (a single sector, 18 000 points, `astropy` 7.0.1 and `numpy` 2.1.1 on Linux under WSL): the BLS search of
`bls-periodogram` is one thread in this build (a worker on four free cores, with four threads allowed, used as much CPU as wall time),
and four workers scale 3.7 times. The owner saw the BLS search use every core of an Ubuntu server on its own, presumably BLAS on longer
light curves (OpenBLAS only splits an operation above a size): that is what the initializer prevents. The `tls` recovery has no
pool: its scenarios run one after another and the parallelism is the threads of TLS (`use_threads=cores`, 85 % efficient with
four), so the initializer does not apply to it. `tox.ini` also sets one thread per library for the tests.

## Documentation goes in the same pull request

**Every pull request updates the documentation that its change touches, everywhere it is written, in that same pull request.** Not
afterwards and not in a follow-up: a change merged with stale documents is a regression of the documents, and the next person or agent
that reads them acts on what is false (the README told people to run `python3.8`, this file listed `torch` and a version two releases
old). Performance changes included: a number, a default, a log line, a file or a limitation that changed.

| Surface | What lives there |
|---|---|
| `README.md` | what MATRIX is, the command, the by-products |
| `docs/source/*.rst` (Read the Docs) | installation, the tutorials, the API pages (built from the docstrings) |
| `docs/TESTING.md` | the types of test, the stages, what a test may do, where the tests live |
| `docs/AGENTS_USER.md` | the guide for people who use tkmatrix, copied by them as their `AGENTS.md` |
| `AGENTS.md` (this file) | architecture, environment, tests, release, known issues |
| `CHANGELOG.md` | every change a user can see, under *Unreleased* |
| `tkmatrix/properties.yaml`, `examples/` | the comment of every property and the example configurations |
| `Dockerfile`, `.github/workflows/*` | system requirements, the stages of the CI |

Before you open the pull request: list what your change alters that a reader could rely on; search every surface for it (`grep -rn` the
property, the file name, the old number); update what you find; run `test_docs_commands.py`; and put a `## Docs` section in the
description with what you updated, or `Docs: not needed, because ...`. The template of the pull request has it. When a change of
`lcbuilder`, `transitleastsquares` or `ravex` alters what tkmatrix does or shows, the pull request that bumps the pin here updates these
documents. Numbers in documents say where they come from (target, machine, repetitions) and are ratios, not promises in seconds.
