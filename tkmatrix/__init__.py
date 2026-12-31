"""Root module for the MATRIX ToolKit classes"""

import os

import numba

# wotan >= 2 and transitleastsquares >= 2 run numba kernels in parallel threads. With numba's OpenMP threading layer a
# process forked after them is terminated when it runs one, so the workers of the searches and of the recovery die. The
# workqueue layer survives the fork. It has to be chosen before the first parallel kernel runs; a choice of the user is
# respected.
os.environ.setdefault("NUMBA_THREADING_LAYER", "workqueue")
if numba.config.THREADING_LAYER == "default":
    numba.config.THREADING_LAYER = os.environ["NUMBA_THREADING_LAYER"]
