"""Timings for each stage of the closure pipeline (single thread).

Stages: exact rational solve of the accuracy conditions, one candidate evaluation
(closure assembly + SPD + truncation constant), the full verification of one candidate
(SBP, accuracy, energy identity, injection eigenvalues on 31/61/91 points), one search
start (two downhill-simplex phases), and interpretation of the generated Fortran block.
Writes benchmarks/results.csv.

Usage: python benchmarks/bench_pipeline.py
"""
import csv
import platform
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from sbpopt.family import build_family  # noqa: E402
from sbpopt.fortran import boundary_block  # noqa: E402
from sbpopt.search import min_norm_eig, search, truncation_constant, verify  # noqa: E402


def best_of(fn, repeat=5):
    ts = []
    for _ in range(repeat):
        t = time.perf_counter()
        fn()
        ts.append(time.perf_counter() - t)
    return min(ts)


def main():
    rows = []
    for p in (2, 3, 4):
        label = f"SBP({2 * p},{2 * p - 1}) restricted"
        t_fam = best_of(lambda: build_family(p, "restricted"))
        fam = build_family(p, "restricted")
        th = np.zeros(fam.n_free)
        t_eval = best_of(lambda: (truncation_constant(fam.closure(th)), min_norm_eig(fam.closure(th))), 50)
        t_ver = best_of(lambda: verify(th, fam.closure(th)))
        rows += [(label, "exact family solve", len(fam.unknowns), f"{t_fam * 1e3:.2f}"),
                 (label, "candidate objective evaluation", fam.n_free, f"{t_eval * 1e6 / 1e3:.3f}"),
                 (label, "full candidate verification", fam.n_free, f"{t_ver * 1e3:.2f}")]
        if p < 4:
            t = time.perf_counter()
            search(fam, starts=8)
            rows.append((label, "search, per start (mean of 8)", fam.n_free,
                         f"{(time.perf_counter() - t) / 8 * 1e3:.0f}"))
    t_f = best_of(lambda: boundary_block(0.0, -1.0, 1.0))
    rows.append(("SBP(4,3) restricted", "interpret generated Fortran block", 701, f"{t_f * 1e3:.2f}"))
    with open(ROOT / "benchmarks" / "results.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["family", "stage", "size", "time_ms"])
        w.writerows(rows)
    print(f"{platform.processor() or platform.machine()}, Python {platform.python_version()}, numpy {np.__version__}")
    for r in rows:
        print(f"{r[0]:22s} {r[1]:36s} size {r[2]:4d}  {r[3]:>8s} ms")


if __name__ == "__main__":
    main()
