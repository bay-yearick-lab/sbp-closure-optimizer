"""Build the README figures (hero banner and result cards) from the closures in closures/.

Usage: python tools/make_readme_assets.py
Every plotted quantity is computed here from the closure CSVs; the stable-closure counts
of the compressible Euler search are the only typed-in numbers (STABLE_COUNTS).
"""
import os
import sys
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from sbpopt.operators import convergence, load_closure  # noqa: E402
from sbpopt.search import truncation_constant  # noqa: E402
from sbpopt.stability import energy_history, injection_spectrum  # noqa: E402

STYLE = ROOT.parent / "_style" / "lab.mplstyle"
if STYLE.exists():
    plt.style.use(str(STYLE))
OUT = ROOT / "assets"
OUT.mkdir(exist_ok=True)
INK, TEAL, AMBER, SLATE, CORAL, GRAY = "#1B2A41", "#0F9D8A", "#F2A541", "#3D5A80", "#E07A5F", "#8D99AE"

# Stable closures found by the nonlinear search on the 2-D compressible Euler test suite.
STABLE_COUNTS = {"SBP(4,3)": 105, "SBP(6,5)": 6}

N_SPEC = 61
stable65, full65 = load_closure("sbp65_restricted"), load_closure("sbp65_full")
ev_s, ev_f = injection_spectrum(stable65, N_SPEC), injection_spectrum(full65, N_SPEC)

# ------------------------------------------------------------------ hero banner
fig = plt.figure(figsize=(8, 2.8), dpi=200)
fig.patch.set_facecolor(INK)
ax = fig.add_axes([0.63, 0.17, 0.34, 0.74])
ax.set_facecolor(INK)
for s in ax.spines.values():
    s.set_color("#5B6B82")
ax.grid(color="#2C3E57", lw=0.6)
ax.axvspan(0, 1.0, color=CORAL, alpha=0.10, lw=0)
ax.axvline(0, color="#C9D3E0", lw=0.8)
ax.scatter(ev_f.real, ev_f.imag, s=9, color=AMBER, lw=0, label="full norm: Re $\\lambda$ > 0")
ax.scatter(ev_s.real, ev_s.imag, s=9, color=TEAL, lw=0, label="restricted norm: Re $\\lambda$ $\\leq$ 0")
ax.set_xlim(-10, 1.0)
ax.tick_params(colors="#C9D3E0", labelsize=6.5)
ax.set_xlabel("Re $\\lambda$", color="#C9D3E0", fontsize=7.5)
ax.set_ylabel("Im $\\lambda$", color="#C9D3E0", fontsize=7.5)
ax.legend(loc="lower left", fontsize=6.2, labelcolor="#E6E9EF", markerscale=1.4, handletextpad=0.2)
ax.set_title(f"SBP(6,5) injection spectra, N+1 = {N_SPEC}", color="#E6E9EF", fontsize=7.5, fontweight="bold")
t = fig.add_axes([0, 0, 0.6, 1])
t.axis("off")
t.set_xlim(0, 1)
t.set_ylim(0, 1)
t.text(0.06, 0.76, "sbp-closure-optimizer", color="white", fontsize=17, fontweight="bold", family="DejaVu Sans Mono")
t.text(0.06, 0.61, "Symbolic generation and nonlinear search of high-order\nsummation-by-parts boundary closures",
       color="#C9D3E0", fontsize=10.5, va="top", linespacing=1.4)
t.text(0.06, 0.38, "105 stable SBP(4,3) and 6 stable SBP(6,5) closures\n"
                   "for the compressible Euler equations,\n"
                   "run to t = 1000 on grids up to 401 x 201",
       color=TEAL, fontsize=9, va="top", linespacing=1.5)
t.text(0.06, 0.07, "Yong Yi Bay", color=GRAY, fontsize=9)
plt.rcParams["savefig.bbox"] = "standard"
fig.savefig(OUT / "hero.png", dpi=200, facecolor=INK)
plt.close(fig)
plt.rcParams["savefig.bbox"] = "tight"

# ------------------------------------------------------------------ card 1: stable closures by order
fig, ax = plt.subplots(figsize=(8, 3.4))
names = list(STABLE_COUNTS)
vals = [STABLE_COUNTS[k] for k in names]
bars = ax.barh(names[::-1], vals[::-1], color=TEAL, height=0.55, zorder=3)
for b, v in zip(bars, vals[::-1]):
    ax.text(v + 1.5, b.get_y() + b.get_height() / 2, str(v), va="center", fontsize=13, fontweight="bold", color=INK)
ax.set_xlim(0, 125)
ax.set_xlabel("stable closures found by the free-parameter search")
ax.grid(axis="y", visible=False)
ax.set_title("105 stable SBP(4,3) and 6 stable SBP(6,5) boundary closures", fontsize=13)
ax.text(0.99, 0.06, "Screening: 2-D Euler Gaussian pulse (to 361 x 361) and inviscid vortex\n"
                    "transport (51 x 26 to 401 x 201, CFL 0.1 and 0.8, t = 1000)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8.5, color=GRAY)
fig.tight_layout()
fig.savefig(OUT / "card_stable_counts.png", dpi=200)
plt.close(fig)

# ------------------------------------------------------------------ card 2: spectra and energy
fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.6), gridspec_kw=dict(width_ratios=[1, 1.1]))
a.axvspan(0, 1.0, color=CORAL, alpha=0.08, lw=0)
a.axvline(0, color=INK, lw=0.8)
a.scatter(ev_f.real, ev_f.imag, s=12, color=AMBER, lw=0, label=f"full norm, max Re = {ev_f.real.max():.2f}")
a.scatter(ev_s.real, ev_s.imag, s=12, color=TEAL, lw=0, label=f"restricted, max Re = {ev_s.real.max():.1e}")
a.set_xlim(-10, 1.0)
a.set_xlabel("Re $\\lambda$")
a.set_ylabel("Im $\\lambda$")
a.set_title(f"Eigenvalues of $-\\tilde D_1$, N+1 = {N_SPEC}", fontsize=11.5)
a.legend(fontsize=8, loc="lower left")
times = np.linspace(0.0, 20.0, 401)
for cl, col, lab in [(full65, AMBER, "full norm"), (stable65, TEAL, "restricted norm")]:
    b.semilogy(times, energy_history(cl, N_SPEC, times), color=col, lw=2.2, label=lab)
b.set_xlabel("t")
b.set_ylabel("$\\|\\tilde u(t)\\|_{\\tilde H} \\,/\\, \\|\\tilde u(0)\\|_{\\tilde H}$")
b.set_title("Discrete energy, zero inflow data", fontsize=11.5)
b.legend(fontsize=9, loc="center left")
fig.suptitle("SBP(6,5) with injected boundary data: restricted norm is energy-stable, full norm is not",
             fontweight="bold", color=INK, fontsize=12.5)
fig.tight_layout()
fig.savefig(OUT / "card_spectra_energy.png", dpi=200)
plt.close(fig)

# ------------------------------------------------------------------ card 3: search result
fig, ax = plt.subplots(figsize=(8, 3.8))
sizes = np.array([51, 76, 101, 151, 201, 301, 401, 601, 801])
ratios = {}
for base, mk in [("sbp43_restricted", "o"), ("sbp65_restricted", "s")]:
    ref, opt = load_closure(base), load_closure(base + "_optimized")
    _, e_ref = convergence(ref, sizes)
    _, e_opt = convergence(opt, sizes)
    ratios[ref.label] = e_ref[sizes == 401][0] / e_opt[sizes == 401][0]
    lab = ref.label.split()[0]
    ax.loglog(sizes, e_ref, mk + "--", color=AMBER, lw=1.6, ms=5, mfc="white",
              label=f"{lab} symbolic default, E = {truncation_constant(ref):.3f}")
    ax.loglog(sizes, e_opt, mk + "-", color=TEAL, lw=2.2, ms=5,
              label=f"{lab} optimized, E = {truncation_constant(opt):.3f}")
ax.set_xticks([51, 101, 201, 401, 801])
ax.set_xticklabels(["51", "101", "201", "401", "801"])
ax.minorticks_off()
ax.set_xlabel("grid points N")
ax.set_ylabel("$L_\\infty$ error of $D_1 f$")
ax.legend(fontsize=8.5, ncol=2, loc="lower left")
r43 = ratios["SBP(4,3) restricted"]
ax.set_title(f"Free-parameter search lowers the SBP(4,3) boundary error {r43:.1f}x at N = 401", fontsize=12.5)
ax.text(0.99, 0.97, "E: leading boundary truncation constant\nall closures: SPD restricted norm, Re $\\lambda \\leq 0$",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.5, color=GRAY)
fig.tight_layout()
fig.savefig(OUT / "card_search.png", dpi=200)
plt.close(fig)
print("wrote", sorted(p.name for p in OUT.glob("*.png")))
