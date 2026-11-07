"""L-infinity convergence of D1 applied to f(x) = exp(sin 8x + cos 8x) on [0, 1].

Writes analysis/results/convergence.csv (closure, N, error) and prints observed orders.

Usage: python analysis/convergence.py
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from sbpopt.operators import CATALOG, convergence, load_closure, observed_order  # noqa: E402


def main():
    out = ROOT / "analysis" / "results"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "convergence.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["closure", "n_points", "linf_error"])
        for name in CATALOG:
            n, e = convergence(load_closure(name))
            for ni, ei in zip(n, e):
                w.writerow([name, ni, f"{ei:.6e}"])
            print(f"{name:28s} error at N={n[-1]}: {e[-1]:.3e}   observed order {observed_order(n, e):.2f}")


if __name__ == "__main__":
    main()
