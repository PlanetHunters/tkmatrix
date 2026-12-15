# Testing tkmatrix

How the tests are organised, when each kind runs in the life of a change and of a release, and what a new test has to declare. The
commands are in the "Testing" section of `AGENTS.md`; this page is the reasoning. The same strategy is used in SHERLOCK, lcbuilder,
dearwatson and the other projects of the chain.

## The two axes

Every test has a **type**, which says what it checks and decides *when* it runs, and it may have **conditions**, which say what it needs
and decide *where* it can run. They are independent: an end-to-end test can be offline, a unit test is never slow.

| Type (marker) | What it checks | Offline | Example here |
|---|---|---|---|
| `unit` (the default) | One function or class with its inputs made by the test. | yes | `test_rv_unit.py`: the injection of a radial velocity signal, the period recovery, the false alarm probability; `test_ellc_dependency.py`; `test_threads.py`: every `Pool` and `ProcessPoolExecutor` of the package has the `initializer` that leaves one thread per numerical library in each worker (an AST check, and the real workers asked how many threads they have; with the threads free by default the test fails if the initializer does nothing) |
| `integration` | Several modules together on small data, through their Python interfaces. | when the data is stored | `test_rv_integration.py` (offline: only the loading of the star is stubbed); `test_tkmatrix.py` (injection and recovery on a real star: needs MAST) |
| `e2e` | A command launched from its entrypoint and run to the end, checking that the results are consistent. | when the data is stored | `test_rv_e2e.py`: `python -m tkmatrix --properties ...` with an `RV:` block |
| `smoke` | That what the documents promise exists: every documented command answers `--help` with the documented options, and every property of the guide for users is in `properties.yaml`. | yes | `test_docs_commands.py` |
| `regression` | A result that was validated once and must not change without a decision. | yes | none yet |
| `perf` | Time and scaling of what dominates a run. Compare with an alternative measured in the same process; never assert seconds. | yes | none yet |

| Condition (marker) | Meaning |
|---|---|
| `network` | Needs MAST (the light curve and the catalog of the star, through `lcbuilder`). **Skipped, not failed, when the service cannot be reached**, with the reason in the report. |
| `slow` | More than about a minute. Keeps a test out of the fast gates, never out of the release. |

A test with no type marker is a `unit` (`conftest.py` adds it). A test that takes longer than a unit, or builds a pipeline, has to say
`integration` (or `e2e`).

## What was measured when this was set up (2026-12-06)

The tests of this repository on 2 hardware threads of the development machine, before this change (every test, no `-x`): **85 passed,
1 failed, 16 min 14 s**. The same run in the CI (4 vCPU, 2026-11-27): 84 passed, 2 failed, **26 min**: `test_inject_9_preserve` (`20 != 19`, the same failure as here) and
`test_inject_dir` (a `TimeoutError` of 600 s of MAST).

| Test | Time | Why |
|---|---|---|
| `test_tkmatrix.py::test_inject_9_preserve` | 601 s | injection, recovery and the plots on a real star, from MAST |
| `test_rv_e2e.py::test_cli_rv_and_photometry` | 213 s | the real command, with photometry |
| `test_tkmatrix.py::test_inject_one` | 92 s | injection and recovery |
| `test_tkmatrix.py::test_inject_dir` | 28 s | needs MAST |
| everything else | under 5 s each | |

Run with the sockets closed, **only `test_inject_inputs` of `test_tkmatrix.py` is offline**: the other seven download the star. That is
what decides their markers, not their names. The rest of the suite (the radial velocity unit and integration tests, the dependency
check, the new smoke and service-error tests) is offline: the 127 tests of the pull request stage took 12.7 s on 2 threads.

## The life of a change

| Stage | Runs | Where | Blocks |
|---|---|---|---|
| **While developing** | the tests of what you touch, `pytest path -n 4` | your machine | nothing |
| **Pull request and merge** | `py311-gha`: everything offline and not slow (127 tests: unit, integration, smoke), with the sockets closed, plus the build and clean installation of the package (`tools/verify_package.sh`) | GitHub Actions | the merge |
| **Every night** | `py311-nightly`: the `network` and the `slow` tests, with two retries a minute apart | GitHub Actions, scheduled | nothing, it reports |
| **Release** (`release.sh --tests`) | `py311-gha` and `py311-local` (the 9 tests of `network` or `slow`): every test, then `tools/verify_package.sh` on the package to be published | the machine of the release | the release |
| **After the release** | `tools/verify_release.sh VERSION [TIC_ID]`: the published version installed from PyPI in a clean container, its command, and with a TIC id a radial velocity run | any machine with Docker | the announcement |

`tox` alone runs `py311-gha` and `py311-local`, which is every test. Two rules make the stages worth something:

1. **The gate reports everything that fails, it does not stop at the first.** `-x` is for the loop of one developer. A release gate
   with `-x` shows one broken test per attempt, and an attempt takes a quarter of an hour.
2. **A skip is not a pass.** The report lists what was skipped and why (`-ra` is on). A release made with the network tests skipped
   because MAST was down says so, and the owner decides.

## Tests that need the network, and GitHub Actions

MAST is a shared service, the machines of GitHub Actions are shared too, and their addresses are sometimes slowed or refused. Before
this strategy the pull request workflow ran every test (26 minutes) and a timeout of MAST failed one of them. Now:

1. **The pull request gate cannot reach the network.** `py311-gha` deselects `network` and `slow` and runs with
   `--disable-socket --allow-unix-socket` (pytest-socket): a test that has no `network` marker and touches a socket fails at once with
   `SocketBlockedError` instead of hanging in the runner. The pool processes of the tests use pipes, which stay allowed.
2. **The network tests run at night and in the release, and only inform.**
3. **A service error is a skip, not a failure.** A test marked `network` that fails with an error of the network or of the service
   (connection refused, timeout, 429, 5xx, `RemoteServiceError`, a `SearchError` of lightkurve) is reported as skipped with the error
   (`tkmatrix/tests/service_errors.py`, applied in `conftest.py`). An assertion or any other error of the code still fails. If MAST cannot
   be reached at all, the test is skipped before it starts. A test that launches a command checks it with `check_command`, which
   reads the error in its output: with a plain assertion on the exit code an outage of MAST counts as a failure. A light curve whose
   download was cut is deleted from the cache, so that the retry downloads it again instead of reading the broken file.
4. **The night retries** (`--reruns 2 --reruns-delay 60`) and waits `TKMATRIX_TEST_NETWORK_DELAY` seconds (5 in the workflow, 2 by
   default) before every network test; it keeps `~/.lightkurve-cache` between nights.

## What the tests may and may not do

- Work in a temporary directory (`tmp_path`), never write into the repository, never need to run alone (they run in parallel, one file
  per worker).
- Be deterministic: seeded random numbers, no wall-clock thresholds. Never assert a number of seconds; compare with an alternative
  measured in the same process, or check a property that does not depend on the clock.
- Ask of another package only what its command promises. A test that counts the files of a directory goes stale when a stage writes
  one more or one less and nobody notices until a release: `test_inject_9_preserve` asserted that the injection directory had exactly 20
  entries and had 19 from `lcbuilder` 0.27.1 on, which kept the release gate red. **Check names, not counts** (2026-12-07: every test of the suite
  does): `injected_curves` and `assert_injected` in `test_tkmatrix.py` read the periods, radii and epochs of the curves from their names.
- Not sleep. Waiting between requests to a service is the job of the `network` marker.
- Say how many cores they use. `MATRIX` uses `cpu_count() - 1` by default, so a test that does not pass `cores` runs on every core of
  the machine, and with several workers at the same time they trample each other.

## Where things live

- `tkmatrix/tests/`: every test, one file per topic (see the table above).
- `tkmatrix/tests/test_docs_commands.py`: the smoke test of the documents.
- `tools/verify_package.sh`: builds the package, installs it in a clean environment (the radial velocity engine `ravex` is a submodule
  whose code `find_packages` does not reach, so a missing file is a real risk) and checks it. CI job `package`, and a step of
  `release.sh --tests`. `tools/verify_release.sh VERSION`: the same for the published version, from PyPI, in a clean container.
- `conftest.py` (root) defines the rules above, `pytest.ini` the markers, `tox.ini` the stages, `.github/workflows` the CI and the night.

## Open items

- Pass `cores=` in the tests that build a `MATRIX`, so that they do not take every core of the machine.
- The tests of the photometric stages need MAST for the star. A stored light curve and star (as a fixture) would let them run in the pull
  request and leave the network ones as the second, nightly check.
- No `regression` or `perf` tests yet. The pools of `MATRIX` have not been measured for the threads of the BLAS (see "Pools and threads"
  of `AGENTS.md`).
