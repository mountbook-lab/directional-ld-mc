#!/usr/bin/env python3
"""02 - Induced Fisher metric components g_MM, g_MD, g_DD (symbolic).

Computes g_ij = sum_h (d_i x_h)(d_j x_h)/x_h on the (M, D) leaf and verifies:
  * local anisotropy at (s,M,D)=(1/2,0,0):  g_MM=2, g_MD=0, g_DD=16;
  * exact orthogonality g_MD=0 along M=0 and along D=0.

Run from the repository root:
    python fisher_geometry/02_metric_components_sympy.py
"""
import sympy as sp
import md_leaf as L


def main():
    gMM, gMD, gDD = L.metric_components()
    print("Induced Fisher metric components (functions of s, M, D):")
    print(f"  g_MM = {gMM}")
    print(f"  g_MD = {gMD}")
    print(f"  g_DD = {gDD}")

    sub = {L.s: sp.Rational(1, 2), L.M: 0, L.D: 0}
    vMM, vMD, vDD = gMM.subs(sub), gMD.subs(sub), gDD.subs(sub)
    print(f"\nAt (s,M,D)=(1/2,0,0):  g_MM={vMM}, g_MD={vMD}, g_DD={vDD}")
    assert (vMM, vMD, vDD) == (2, 0, 16), "anisotropy target g_MM=2,g_MD=0,g_DD=16 failed"
    print("  [OK] local anisotropy g_MM=2, g_MD=0, g_DD=16")

    onM0 = sp.simplify(gMD.subs(L.M, 0))
    onD0 = sp.simplify(gMD.subs(L.D, 0))
    print(f"\nOrthogonality:  g_MD|_(M=0) = {onM0},  g_MD|_(D=0) = {onD0}")
    assert onM0 == 0 and onD0 == 0, "orthogonality along axes failed"
    print("  [OK] g_MD vanishes along M=0 and along D=0")
    print("\n[done] 02_metric_components_sympy")


if __name__ == "__main__":
    main()
