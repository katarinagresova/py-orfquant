"""Pin BLAS/OpenMP thread pools to one thread, before numpy is imported.

Imported first by :mod:`pyorfquant` so the environment is set before the first
numpy import triggers BLAS initialisation. The per-region region-scan workers
each run in their own process, so a multi-threaded BLAS would oversubscribe
cores (nested parallelism); the multitaper arrays are tiny, so single-threaded
BLAS is strictly better here. ``setdefault`` leaves any value the user set
explicitly untouched.
"""

from __future__ import annotations

import os

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_var, "1")
