#!/bin/bash

set -e

run_tests=false
git_tag=""
for arg in "$@"; do
  if [[ "${arg}" == "--tests" ]]; then
    run_tests=true
  elif [[ -z "${git_tag}" ]]; then
    git_tag="${arg}"
  else
    echo "Unknown argument: ${arg}" >&2
    exit 1
  fi
done
if [[ -z "${git_tag}" ]]; then
  echo "Usage: $0 VERSION [--tests]" >&2
  exit 1
fi

CONDA_EXE="${CONDA_EXE:-$(command -v conda || true)}"
if [[ -z "${CONDA_EXE}" ]]; then
  echo "Could not find conda. Set CONDA_EXE before running this script." >&2
  exit 1
fi
CONDA_PYTHON="$(dirname "${CONDA_EXE}")/python"
CONDA_BASE="$(${CONDA_EXE} info --base 2>/dev/null || \
  "${CONDA_PYTHON}" -c 'import json, subprocess, sys; print(json.loads(subprocess.check_output([sys.argv[1], "info", "--json"]))["root_prefix"])' "${CONDA_EXE}")"
export CONDA_EXE
export PATH="${CONDA_BASE}/condabin:${CONDA_BASE}/bin:${PATH}"

rm -f tests.log
rm -rf dist* .tox .pytest_cache build tkmatrix-reqs *egg-info
"${CONDA_EXE}" env remove -n tkmatrix-reqs -y 2>/dev/null || true
if [[ "${run_tests}" == true ]]; then
  # gha (offline, not slow) and local (network and slow) together are every test (docs/TESTING.md). tox-conda builds the
  # environments with conda, as tox.ini describes.
  python -m pip install -q tox-conda
  if python -m tox -r -e py311-gha,py311-local > tests.log; then
    tests_results=$(grep "congratulations" tests.log || true)
    if [[ -z "${tests_results}" ]]; then
      echo "Tests failed; release aborted." >&2
      exit 1
    fi
  else
    echo "Tests failed; release aborted." >&2
    exit 1
  fi
else
  echo "Skipping tests (use --tests to run them)."
fi

"${CONDA_EXE}" create --override-channels -c conda-forge -n tkmatrix-reqs python=3.11 -y
RELEASE_PYTHON="${CONDA_BASE}/envs/tkmatrix-reqs/bin/python"
"${RELEASE_PYTHON}" -m pip install -U pip setuptools numpy==2.1.1
sed -i '5s/.*/version = "'${git_tag}'"/' setup.py
"${RELEASE_PYTHON}" -m pip install -e .
if [[ "${run_tests}" == true && -f tools/verify_package.sh ]]; then
  # What the tests cannot see because they run on the source tree: the package that is going to be published, installed clean.
  if ! bash tools/verify_package.sh "${RELEASE_PYTHON}"; then
    echo "The built package did not verify; release aborted." >&2
    exit 1
  fi
fi
"${RELEASE_PYTHON}" -m pip list --format=freeze > requirements.txt
git add requirements.txt setup.py
git commit -m "Preparing release ${git_tag}"
git tag "${git_tag}" -m "New release"
git push
git push --tags
set +e
rm -rf tkmatrix-reqs dist* .tox .pytest_cache build *egg-info
"${CONDA_EXE}" env remove -n tkmatrix-reqs -y 2>/dev/null || true
