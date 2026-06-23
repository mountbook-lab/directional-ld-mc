#!/usr/bin/env python3
"""03 - Gaussian curvature via the Brioschi formula.

Verifies:
  * closed-form curvature on the symmetry axis (M=D=0):
        K(s) = 1/4 + (2s-1)^2 / (4 s (1-s));
  * constant curvature K = 1/4 on the s = 1/2 leaf;
  * positivity of K in tested interior regions.

The full symbolic K is large; we lambdify the metric components and their
partials and assemble the Brioschi determinants numerically (md_leaf.brioschi_numeric).

Run from the repository root:
    python fisher_geometry/03_brioschi_curvature.py
"""
import numpy as np
import sympy as sp
import md_leaf as L


def main():
    K = L.brioschi_numeric()
    cf = sp.lambdify((L.s,), L.closed_form_axis_curvature(), "numpy")

    print("Symmetry-axis curvature  K(s, 0, 0)  vs  closed form 1/4+(2s-1)^2/(4s(1-s)):")
    err = 0.0
    for sv in np.linspace(0.15, 0.85, 15):
        kn, kc = K(sv, 0.0, 0.0), float(cf(sv))
        err = max(err, abs(kn - kc))
    print(f"  max |Brioschi - closed form| over s in [0.15,0.85] = {err:.3e}")
    assert err < 1e-9, "axis curvature does not match closed form"
    print("  [OK] axis curvature matches closed form")

    print("\ns = 1/2 leaf curvature (should be constant 1/4):")
    vals = [K(0.5, Mv, Dv)
            for Mv in (-0.2, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2)
            for Dv in (-0.06, -0.03, 0.0, 0.03, 0.06, 0.1)
            if L.feasible(0.5, Mv, Dv)]
    print(f"  K range over {len(vals)} feasible points: [{min(vals):.6f}, {max(vals):.6f}]")
    assert max(abs(v - 0.25) for v in vals) < 1e-6, "s=1/2 leaf is not constant K=1/4"
    print("  [OK] constant curvature K = 1/4 on the s = 1/2 leaf")

    print("\nInterior positivity (several s):")
    mn = min(K(sv, Mv, Dv)
             for sv in (0.25, 0.4, 0.5, 0.6, 0.75)
             for Mv in (-0.1, 0.0, 0.1)
             for Dv in (-0.02, 0.0, 0.03)
             if L.feasible(sv, Mv, Dv))
    print(f"  min K on tested interior grid = {mn:.4f}")
    assert mn > 0, "curvature not positive on tested interior grid"
    print("  [OK] curvature positive on tested interior grid")
    print("\n[done] 03_brioschi_curvature")


if __name__ == "__main__":
    main()
