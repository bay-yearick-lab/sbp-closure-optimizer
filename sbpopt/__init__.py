"""Summation-by-parts boundary closures: exact families, free-parameter search, stability checks."""
import os

# The operators here are small and dense; multithreaded BLAS only adds overhead.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

__version__ = "0.1.0"
