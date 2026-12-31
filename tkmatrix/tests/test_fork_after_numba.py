import subprocess
import sys

# a fresh interpreter: the threading layer is fixed by the first parallel kernel that the process runs
SCRIPT = """
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import tkmatrix  # noqa: F401, selects the threading layer
import numpy as np
import wotan


def flatten(seed):
    time = np.linspace(0, 27, 20000)
    flux = 1 + np.random.default_rng(seed).normal(0, 1e-3, len(time))
    return len(wotan.flatten(time, flux, window_length=0.5, method="biweight"))


if __name__ == "__main__":
    flatten(0)
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("fork")) as executor:
        print(list(executor.map(flatten, [1])))
"""


def test_forked_workers_run_after_parallel_kernels_in_the_parent(tmp_path):
    script = tmp_path / "fork.py"
    script.write_text(SCRIPT)
    result = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stderr
    assert "[20000]" in result.stdout
