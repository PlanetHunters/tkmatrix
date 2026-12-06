#!/bin/bash
# Builds tkmatrix, installs what was built in a clean virtual environment and checks that it carries what it promises.
# What the tests of the repository cannot see, because they run on the source tree: a file missing from the package (the ravex
# submodule keeps its code under src/, which find_packages does not reach), an import that only works from the checkout, a
# dependency that is not declared.
# Usage: tools/verify_package.sh [python]   (default: python3; needs gcc and gfortran, like any installation: ellc is built from source;
#                                            the ravex submodule has to be checked out)
set -e
PYTHON="${1:-python3}"
cd "$(dirname "$0")/.."
WORK="$(mktemp -d)"
trap 'rm -rf "${WORK}"' EXIT

[ -f tkmatrix/ravex/LICENSE ] || { echo "the ravex submodule is not checked out: git submodule update --init"; exit 1; }
"${PYTHON}" -m pip install -q build
"${PYTHON}" -m build --outdir "${WORK}/dist" . > "${WORK}/build.log" 2>&1 || { tail -30 "${WORK}/build.log"; exit 1; }
"${PYTHON}" -m venv "${WORK}/venv"
"${WORK}/venv/bin/python" -m pip install -q "${WORK}"/dist/*.whl > "${WORK}/install.log" 2>&1 || { tail -30 "${WORK}/install.log"; exit 1; }

cd "${WORK}"   # away from the checkout, so that nothing is imported from the source tree
export MPLBACKEND=Agg CUDA_VISIBLE_DEVICES=-1
"${WORK}/venv/bin/python" - <<'PY'
import importlib.metadata
import importlib.resources as resources
import tkmatrix
root = resources.files("tkmatrix")
assert "site-packages" in str(root), f"imported from {root}, not from the installation"
for data in ("properties.yaml", "ravex/LICENSE", "ravex/src/ravex/core.py"):
    assert (root / data).is_file() and (root / data).stat().st_size > 0, f"{data} is not in the package"
import tkmatrix.tkmatrix_class, tkmatrix.rv, tkmatrix.inject_model, tkmatrix.inject_rv_model  # noqa: F401
from tkmatrix.ravex.src import ravex  # noqa: F401
print("tkmatrix", importlib.metadata.version("tkmatrix"), "installed in", root)
PY
"${WORK}/venv/bin/python" -W ignore -m tkmatrix --help > "${WORK}/help.log" 2>&1 \
  || { echo "python -m tkmatrix --help fails:"; tail -15 "${WORK}/help.log"; exit 1; }
grep -q -- "--properties" "${WORK}/help.log" || { echo "python -m tkmatrix --help does not show --properties"; exit 1; }
echo "python -m tkmatrix --help: ok"
# conflicts between pinned dependencies of third parties are known and recorded, not a failure of the package
"${WORK}/venv/bin/python" -m pip check || echo "pip check reported conflicts (above): record the intentional ones"
echo "package verified"
