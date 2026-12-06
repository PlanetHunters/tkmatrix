#!/bin/bash
# Checks a published release the way a new user gets it: from PyPI, in a clean container, with only the system tools that the
# documentation lists. Run it after every release, before announcing it.
# Usage: tools/verify_release.sh VERSION [TIC_ID]   (needs Docker and internet; takes about 10 minutes)
# With a TIC id it also runs the radial velocity stages of the command (inject and recover on a small grid) for that star,
# which needs MAST.
set -e
VERSION="${1:?Usage: $0 VERSION [TIC_ID]}"
TARGET="${2:-}"
WORK="$(mktemp -d)"
trap 'rm -rf "${WORK}"' EXIT
cat > "${WORK}/check.sh" <<INNER
set -e
export DEBIAN_FRONTEND=noninteractive MPLBACKEND=Agg CUDA_VISIBLE_DEVICES=-1
apt-get update -qq && apt-get install -y -qq gcc gfortran > /dev/null
pip install -q -U pip
pip install --no-cache-dir -q tkmatrix==${VERSION} 2>&1 | tail -3
python - <<'PY'
import importlib.metadata, importlib.resources as resources
version = importlib.metadata.version("tkmatrix")
assert version == "${VERSION}", version
root = resources.files("tkmatrix")
for data in ("properties.yaml", "ravex/LICENSE", "ravex/src/ravex/core.py"):
    assert (root / data).is_file(), data + " is not in the package"
print("installed", version)
PY
python -W ignore -m tkmatrix --help > /dev/null 2>&1 || { echo "python -m tkmatrix --help fails"; exit 1; }
echo "python -m tkmatrix --help ok"
python -m pip check || echo "pip check reported conflicts (above)"
if [ -n "${TARGET}" ]; then
  mkdir /work && cd /work
  python - <<'PY'
import numpy as np, pandas as pd, yaml
rng = np.random.default_rng(11)
time = np.sort(rng.uniform(2458000.0, 2458200.0, 60))
pd.DataFrame({"bjd": time, "rv": rng.normal(0, 1.0, 60), "rv_err": np.full(60, 1.0)}).to_csv("rv.csv", index=False)
properties = {"TARGET": "TIC ${TARGET}", "SECTORS": [1], "AUTHOR": "SPOC", "EXPOSURE_TIME": 120, "CPUS": 2,
              "RV": {"FILE": "/work/rv.csv", "PHASES": 1, "MIN_PERIOD": 3.0, "MAX_PERIOD": 6.0, "STEPS_PERIOD": 3,
                     "PERIOD_GRID_GEOM": "lin", "MIN_MASS": 5.0, "MAX_MASS": 60.0, "STEPS_MASS": 3, "MASS_GRID_GEOM": "lin",
                     "MIN_PERIOD_SEARCH": 0.6, "MAX_PERIOD_SEARCH": 10, "PERIOD_MATCH_TOLERANCE": 0.02,
                     "FAP_THRESHOLD": 0.02, "SNR_THRESHOLD": 5, "RUN_LIMIT": 2, "OVERSAMPLING": 1}}
open("p.yaml", "w").write(yaml.safe_dump(properties))
PY
  python -m tkmatrix --properties p.yaml --dir /work > run.log 2>&1 || true
  ls /work/TIC*/a_rv_report.csv > /dev/null 2>&1 || { echo "the RV-only run wrote no report:"; grep -E "Error|Traceback" -A3 run.log | tail -15; exit 1; }
  echo "RV-only run ok: a_rv_report.csv was written"
fi
INNER
docker run --rm -v "${WORK}:/check" python:3.11-slim bash /check/check.sh
echo "release ${VERSION} verified"
