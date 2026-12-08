# Using tkmatrix (MATRIX) with an AI agent

A guide for people who **use** tkmatrix and want their agent to run it well. Copy it into your project as `AGENTS.md` (or into the
instructions of your agent). It is not for people who change the code of tkmatrix: they read the `AGENTS.md` of the repository.

tkmatrix, MATRIX, is an **injection and recovery** tool: it injects synthetic transiting planets (or radial velocity signals) of a
grid of periods and radii (masses, for velocities) and epochs ("phases") into the real data of a star, tries to recover them with
a transit search (TLS, BLS ...) and tells which scenarios are recovered. The result is the sensitivity of the data.

## Install

- GPU recovery (optional): with an NVIDIA GPU, install the CuPy build of your CUDA version (e.g.
  `pip install cupy-cuda13x`) and set `SEARCH_ENGINE: 'gpu'` (or `search_engine='gpu'`). Only the TLS recovery uses it,
  not `bls-periodogram`. In tkmatrix 0.16.1 and earlier the option was ignored and the search ran on the CPU.

- Python 3.11 or newer, `gcc` and `gfortran` (`ellc`, the eclipsing binary model, is built from source at install time), and
  internet for the data of the star (MAST through `lcbuilder`).
- `pip install tkmatrix`. Do **not** `pip install ravex`: tkmatrix carries its own copy (the radial velocity engine) and the
  `ravex` of PyPI is an unrelated package.
- From a clone: `git clone --recurse-submodules https://github.com/PlanetHunters/tkmatrix.git` (the submodule is `tkmatrix/ravex`).

## The command

```bash
python -m tkmatrix --properties my-properties.yaml [--dir WORKING_DIRECTORY] [--preserve]
```

- `--properties` (required): the YAML file. `--dir`: where the results are written (the current directory by default).
  `--preserve`: keep the injected curves, which are removed otherwise.
- `python -m tkmatrix --help` answers without doing any work.

## What to do and not to do

1. **Ask before a run.** A run injects and searches every scenario of the grid: periods x radii x `PHASES`, each searched up to
   `RUN_LIMIT` times. It uses all the cores you give it (`CPUS`) for minutes to days. Say how many scenarios it will be and wait
   for a yes.
2. **Start with a tiny grid** (3 periods, 3 radii, 1 phase) to see that the target, the sectors and the author give a light curve;
   then grow it.
3. **Set `CPUS`** to what you may use. It is capped at the cores of the machine.
4. Never write the results into the directory of the project that you are working on: use `--dir`.
5. A run needs MAST for the star. If it fails with a connection error, say so and retry later; do not change the properties to
   work around it.
6. Read `found` as "recovered": the search found the injected period (and epoch, if `SIGNAL_SELECTION_MODE` is `period-epoch`)
   with an SNR above `SNR_THRESHOLD`. It says nothing about planets that are in the real data.

## The properties of the photometric run

The file is YAML; the reference with every property and its comment is
[`tkmatrix/properties.yaml`](https://github.com/PlanetHunters/tkmatrix/blob/master/tkmatrix/properties.yaml). The ones you set most:

| Property | Meaning |
|---|---|
| `TARGET` | The star: `TIC 220513363`, `KIC ...`, `EPIC ...`. |
| `SECTORS` | Sectors (quarters, campaigns) to use, as a list: `[1]`. |
| `AUTHOR` | Author of the light curve product: `SPOC`, `TESS-SPOC`, `Kepler`, `K2`. |
| `EXPOSURE_TIME` | Cadence of the curve in seconds (`60`, `120`, `600`, `1800`) or `fast`, `short`, `long`. |
| `PHASES` | Epochs injected for every period and radius. The cost grows with it. Empty in an RV-only run. |
| `MIN_PERIOD` | Shortest period of the grid, in days. |
| `MAX_PERIOD` | Longest period of the grid, in days. |
| `STEPS_PERIOD` | Number of periods of the grid. |
| `PERIOD_GRID_GEOM` | `lin` or `log` spacing of the periods. |
| `MIN_RADIUS` | Smallest planet radius, in Earth radii. |
| `MAX_RADIUS` | Largest planet radius, in Earth radii. |
| `STEPS_RADIUS` | Number of radii of the grid. |
| `RADIUS_GRID_GEOM` | `lin` or `log` spacing of the radii. |
| `MIN_PERIOD_SEARCH` | Shortest period of the recovery search. |
| `MAX_PERIOD_SEARCH` | Longest period of the recovery search; larger than `MAX_PERIOD`. |
| `FIT_METHOD` | `tls`, `bls`, `grazing` or `bls-periodogram`. |
| `RUN_LIMIT` | Search trials for each scenario before it counts as not recovered. |
| `SNR_THRESHOLD` | SNR a found signal needs to count as recovered. |
| `SIGNAL_SELECTION_MODE` | `period-epoch` or `period`: what has to match the injection. |
| `PERIOD_MATCH_TOLERANCE` | Relative period difference that counts as a match. |
| `OVERSAMPLING` | Density of the period grid of the search; higher is slower. |
| `CPUS` | Processes to use. Each process works with one thread per numerical library (BLAS and OpenMP), so `CPUS` is the number of cores used, whatever the machine does by default. With the `tls` method the scenarios run one after another and `CPUS` is the number of threads of TLS instead. |
| `DETREND_METHOD` | Detrending applied before the search; `biweight` by default. |
| `DETREND_WS` | Window of the detrend in days; larger than the curve to detrend nothing. |

## Radial velocities

An `RV:` block runs the same analysis on radial velocities. `RV.FILE` (a csv with `bjd`, `rv` and `rv_err`) is mandatory. If the
top level `PHASES` is empty the run is RV-only and no photometry is searched.

| Property | Meaning |
|---|---|
| `RV.FILE` | The csv of measurements: columns `bjd`, `rv`, `rv_err`. Rows with missing values are dropped. |
| `RV.PHASES` | Phases injected for every period and mass. |
| `RV.MIN_PERIOD` | Shortest period of the grid, in days. |
| `RV.MAX_PERIOD` | Longest period of the grid, in days. |
| `RV.STEPS_PERIOD` | Number of periods of the grid. |
| `RV.MIN_MASS` | Smallest mass of the grid. |
| `RV.MAX_MASS` | Largest mass of the grid. |
| `RV.STEPS_MASS` | Number of masses of the grid. |
| `RV.FAP_THRESHOLD` | False alarm probability below which a peak at the injected period counts as found (0.01); above 1 disables it. |
| `RV.MIN_PERIOD_SEARCH` | Shortest period searched; defaults to the global `MIN_PERIOD_SEARCH`. |
| `RV.MAX_PERIOD_SEARCH` | Longest period searched. |
| `RV.PERIOD_MATCH_TOLERANCE` | Relative tolerance of the period; defaults to the global one. On a short baseline it can be finer than the resolution of the search. |
| `RV.RUN_LIMIT` | Search trials for each scenario. |
| `RV.SNR_THRESHOLD` | SNR threshold, computed from the square root of the periodogram power. |

## The results

In `<dir>/<TARGET without spaces>_ir_<n>/`:

| File | What it is |
|---|---|
| `a_tls_report.csv` | One row per scenario: `period`, `radius`, `epoch`, `found`, and the `snr`, `sde`, `run`, `duration_found`, `period_found`, `epoch_found` of every search trial (comma separated). |
| `a_tls_report_per_run.csv` | The same, one row per trial. |
| `inj-rec.png` | The map of the recovery over the period and radius grid. |
| `a_rv_report.csv` | RV scenarios: `period`, `mass`, `epoch`, `period_found`, `epoch_found` (a phase in radians, not an epoch), `mass_found`, `found`, `snr`, `sde`, `run`, `fap`. |
| `rv_thresholds.png`, `inj-rec-rv.png` | The thresholds and the map of the RV recovery. |

A run that is stopped keeps the rows it finished in `a_tls_report.csv`; a worker that dies (the OOM killer, for instance) stops
the run with the reason instead of waiting for ever.

## A small RV-only example

The configuration that the end-to-end test of the package runs (it needs MAST for the star; `rv.csv` has `bjd`, `rv`, `rv_err`):

```yaml
TARGET: TIC 220513363
SECTORS: [1]
AUTHOR: SPOC
EXPOSURE_TIME: 120
CPUS: 2
RV:
  FILE: rv.csv
  PHASES: 1
  MIN_PERIOD: 3.0
  MAX_PERIOD: 6.0
  STEPS_PERIOD: 3
  PERIOD_GRID_GEOM: lin
  MIN_MASS: 5.0
  MAX_MASS: 60.0
  STEPS_MASS: 3
  MASS_GRID_GEOM: lin
  MIN_PERIOD_SEARCH: 0.6
  MAX_PERIOD_SEARCH: 10
  PERIOD_MATCH_TOLERANCE: 0.02
  FAP_THRESHOLD: 0.02
  SNR_THRESHOLD: 5
  RUN_LIMIT: 2
  OVERSAMPLING: 1
```

```bash
python -m tkmatrix --properties properties.yaml --dir results
```
