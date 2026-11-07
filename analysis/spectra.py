"""Injection eigenvalue analysis of every closure in closures/.

For u_t + u_x = 0 with injected inflow data, writes the eigenvalues of -D~ on
N + 1 = 31, 61, 91 points to analysis/results/spectra.csv and prints max Re(lambda).

Usage: python analysis/spectra.py
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from sbpopt.operators import CATALOG, load_closure  # noqa: E402
from sbpopt.stability import injection_spectrum, spectral_radius  # noqa: E402

SIZES = (31, 61, 91)


def main():
    out = ROOT / "analysis" / "results"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "spectra.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["closure", "n_points", "re_lambda", "im_lambda"])
        print(f"{'closure':28s} " + " ".join(f"maxRe N+1={n:<3d}" for n in SIZES) + "  dx*rho(D~)")
        for name in CATALOG:
            cl = load_closure(name)
            row = []
            for n in SIZES:
                ev = injection_spectrum(cl, n)
                row.append(ev.real.max())
                for lam in ev:
                    w.writerow([name, n, f"{lam.real:.12e}", f"{lam.imag:.12e}"])
            print(f"{name:28s} " + " ".join(f"{v:15.3e}" for v in row) + f"  {spectral_radius(cl):10.4f}")


if __name__ == "__main__":
    main()
