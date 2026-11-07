"""Search the free parameters of the restricted SBP(4,3) and SBP(6,5) families.

Writes the best verified closure of each order to closures/<name>_optimized_{H,Q}.csv
and a per-candidate table to analysis/results/search_<order>.csv.

Usage: python analysis/search_free_parameters.py [--starts 40]
"""
import argparse
import csv
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from sbpopt.family import build_family  # noqa: E402
from sbpopt.operators import load_closure  # noqa: E402
from sbpopt.search import search, truncation_constant, write_closure  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--starts", type=int, default=40)
    args = ap.parse_args()
    out = ROOT / "analysis" / "results"
    out.mkdir(parents=True, exist_ok=True)
    for p, name in [(2, "sbp43_restricted"), (3, "sbp65_restricted")]:
        fam = build_family(p, "restricted")
        ref = load_closure(name)
        t0 = time.perf_counter()
        cands = search(fam, starts=args.starts)
        wall = time.perf_counter() - t0
        stable = [c for c in cands if c.stable]
        with open(out / f"search_{name}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["truncation_constant", "lambda_min_H0", "cond_H0", "max_re_lambda",
                        "sbp_residual", "accuracy_residual", "energy_residual", "stable"]
                       + [f"theta{i}" for i in range(fam.n_free)])
            for c in cands:
                w.writerow([f"{c.truncation:.6e}", f"{c.lambda_min:.6f}", f"{c.cond_H0:.2f}", f"{c.max_re:.3e}",
                            f"{c.sbp_res:.1e}", f"{c.acc_res:.1e}", f"{c.energy_res:.1e}", int(c.stable)]
                           + [f"{t:.10f}" for t in c.theta])
        best = stable[0]
        write_closure(best.closure, ROOT / "closures" / f"{name}_optimized")
        print(f"{name}: {fam.n_free} free parameters, {len(stable)}/{len(cands)} verified stable candidates "
              f"from {args.starts} starts in {wall:.0f} s; truncation constant "
              f"{truncation_constant(ref):.4f} (reference) -> {best.truncation:.4f} (optimized), "
              f"cond(H0) {best.cond_H0:.1f}")


if __name__ == "__main__":
    main()
