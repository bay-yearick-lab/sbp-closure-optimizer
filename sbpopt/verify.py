"""One-command verification: ``python -m sbpopt.verify``.

Checks every closure in closures/ (SBP identity, SPD norm, boundary accuracy, injection
eigenvalues, energy identity, convergence rate), the exact free-parameter count of each
family, the generated Fortran subroutine, and the optimized closures from the search.
"""
from __future__ import annotations

import time

import numpy as np

from .family import build_family
from .fortran import boundary_block, family_fit
from .operators import CATALOG, accuracy_residuals, convergence, load_closure, observed_order, sbp_residual
from .search import search, truncation_constant
from .stability import energy_identity_residual, is_spd, max_real_part


def main() -> None:
    t0 = time.perf_counter()
    print("Closure catalog (injection eigenvalue test on N+1 = 31, 61, 91 points)")
    print(f"{'closure':28s} {'SBP res':>8s} {'SPD':>4s} {'acc res':>8s} {'max Re(lam)':>12s} "
          f"{'energy res':>10s} {'L_inf order':>11s} {'E_trunc':>8s}  verdict")
    for name in CATALOG:
        cl = load_closure(name)
        n, e = convergence(cl)
        mre = max_real_part(cl)
        print(f"{name:28s} {sbp_residual(cl):8.1e} {str(is_spd(cl.H0)):>4s} "
              f"{accuracy_residuals(cl)[:2 * cl.p].max():8.1e} {mre:12.3e} "
              f"{energy_identity_residual(cl):10.1e} {observed_order(n, e):11.2f} "
              f"{truncation_constant(cl):8.4f}  {'stable' if mre <= 1e-10 else 'UNSTABLE'}")

    print("\nExact free-parameter count of each closure family (rational arithmetic)")
    for p in (2, 3, 4):
        for form in ("full", "restricted"):
            fam = build_family(p, form)
            print(f"  SBP({2 * p},{2 * p - 1}) {form:10s} r = {fam.r}: {len(fam.unknowns)} unknowns, "
                  f"{fam.n_free} free parameters")

    print("\nGenerated Fortran (fortran/dirichlet_sbp43r.f90) vs linear restricted SBP(4,3) family")
    fam = build_family(2, "restricted")
    x = np.arange(1.0, 8.0)
    for a in [(0.0, -1.0, 1.0), (0.1, -0.5, 0.8)]:
        B = boundary_block(*a)
        acc = max(np.abs(B @ x**k - (k * x[:5] ** (k - 1) if k else 0.0)).max() for k in range(4))
        fit, mism = family_fit(B, fam)
        print(f"  (a0, a1, a2) = {a}: accuracy residual {acc:.1e}, family match {mism:.1e}, "
              f"H0 SPD {is_spd(fit.H0)}")

    print("\nOptimized vs reference restricted closures (L_inf error of D1 f, N = 401)")
    for ref_name in ("sbp43_restricted", "sbp65_restricted"):
        ref, opt = load_closure(ref_name), load_closure(ref_name + "_optimized")
        e_ref = convergence(ref, (401,))[1][0]
        e_opt = convergence(opt, (401,))[1][0]
        print(f"  {ref.label}: E_trunc {truncation_constant(ref):.4f} -> {truncation_constant(opt):.4f}, "
              f"error {e_ref:.3e} -> {e_opt:.3e} ({e_ref / e_opt:.1f}x lower), "
              f"max Re(lam) {max_real_part(opt):.2e}")
    print("\nFresh free-parameter search, restricted SBP(4,3), 8 random starts")
    t1 = time.perf_counter()
    cands = search(fam, starts=8)
    best = cands[0]
    print(f"  {sum(c.stable for c in cands)}/{len(cands)} candidates verified stable in "
          f"{time.perf_counter() - t1:.1f} s; best E_trunc {best.truncation:.4f}, "
          f"cond(H0) {best.cond_H0:.1f}, max Re(lam) {best.max_re:.2e}")
    print(f"\nverify finished in {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()
