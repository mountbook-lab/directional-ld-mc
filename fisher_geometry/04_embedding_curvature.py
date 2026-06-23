#!/usr/bin/env python3
"""04 - Gaussian curvature via the square-root embedding (independent route).

The map phi_h = 2*sqrt(x_h) sends the leaf into R^4 (onto a sphere of radius 2,
since sum_h phi_h^2 = 4). Its first fundamental form equals the Fisher metric;
its Gaussian curvature is computed here from the second fundamental form using
the Gauss equation for a surface in R^4 (codimension 2):

    K = ( <II_MM, II_DD> - <II_MD, II_MD> ) / (E G - F^2),

where II_** are the normal components of phi_** (projection off the tangent
plane spanned by phi_M, phi_D). This is an independent cross-check of the
Brioschi result in 03.

Run from the repository root:
    python fisher_geometry/04_embedding_curvature.py
"""
import numpy as np
import sympy as sp
import md_leaf as L


def _derivative_funcs():
    xs = L.freqs_list()
    deriv = {
        "x": xs,
        "xM": [sp.diff(x, L.M) for x in xs],
        "xD": [sp.diff(x, L.D) for x in xs],
        "xMM": [sp.diff(x, L.M, 2) for x in xs],
        "xMD": [sp.diff(x, L.M, L.D) for x in xs],
        "xDD": [sp.diff(x, L.D, 2) for x in xs],
    }
    return {k: sp.lambdify((L.s, L.M, L.D), v, "numpy") for k, v in deriv.items()}


def embedding_curvature(funcs, sv, Mv, Dv):
    x = np.array(funcs["x"](sv, Mv, Dv), float)
    xM = np.array(funcs["xM"](sv, Mv, Dv), float)
    xD = np.array(funcs["xD"](sv, Mv, Dv), float)
    xMM = np.array(funcs["xMM"](sv, Mv, Dv), float)
    xMD = np.array(funcs["xMD"](sv, Mv, Dv), float)
    xDD = np.array(funcs["xDD"](sv, Mv, Dv), float)
    rt = np.sqrt(x)
    # phi = 2 sqrt(x); first/second derivatives
    phiM = xM / rt
    phiD = xD / rt
    phiMM = xMM / rt - 0.5 * xM**2 / x**1.5
    phiMD = xMD / rt - 0.5 * xM * xD / x**1.5
    phiDD = xDD / rt - 0.5 * xD**2 / x**1.5
    # first fundamental form (== Fisher metric)
    E = phiM @ phiM
    F = phiM @ phiD
    G = phiD @ phiD
    # normal projection off span{phiM, phiD}
    gram = np.array([[E, F], [F, G]])
    ginv = np.linalg.inv(gram)
    T = np.vstack([phiM, phiD])  # 2 x 4

    def normal(w):
        coeff = ginv @ (T @ w)            # tangential coordinates
        return w - coeff @ T              # normal component

    II_MM, II_MD, II_DD = normal(phiMM), normal(phiMD), normal(phiDD)
    K = (II_MM @ II_DD - II_MD @ II_MD) / (E * G - F**2)
    return K, (E, F, G)


def main():
    funcs = _derivative_funcs()
    Kb = L.brioschi_numeric()
    g = L.fisher_metric()
    gMM = sp.lambdify((L.s, L.M, L.D), g[0, 0], "numpy")
    gDD = sp.lambdify((L.s, L.M, L.D), g[1, 1], "numpy")

    print("Square-root embedding: first fundamental form == Fisher metric?")
    fmax = 0.0
    for sv, Mv, Dv in [(0.5, 0.0, 0.0), (0.4, 0.1, 0.02), (0.3, -0.05, -0.01)]:
        _, (E, F, G) = embedding_curvature(funcs, sv, Mv, Dv)
        fmax = max(fmax, abs(E - float(gMM(sv, Mv, Dv))), abs(G - float(gDD(sv, Mv, Dv))))
    print(f"  max |embedding FFF - Fisher metric| = {fmax:.3e}")
    assert fmax < 1e-8, "embedding first fundamental form != Fisher metric"
    print("  [OK] first fundamental form matches the Fisher metric")

    print("\nEmbedding curvature vs Brioschi (cross-check):")
    emax = 0.0
    for sv in (0.3, 0.4, 0.5, 0.6, 0.7):
        for Mv, Dv in [(0.0, 0.0), (0.08, 0.02), (-0.06, -0.01)]:
            if not L.feasible(sv, Mv, Dv):
                continue
            ke, _ = embedding_curvature(funcs, sv, Mv, Dv)
            kb = Kb(sv, Mv, Dv)
            emax = max(emax, abs(ke - kb))
    print(f"  max |embedding K - Brioschi K| = {emax:.3e}")
    assert emax < 1e-6, "embedding and Brioschi curvature disagree"
    print("  [OK] embedding route agrees with Brioschi route")

    ke_half, _ = embedding_curvature(funcs, 0.5, 0.1, 0.03)
    print(f"\n  embedding K at s=1/2 (M=0.1,D=0.03) = {ke_half:.6f}  (target 0.25)")
    print("\n[done] 04_embedding_curvature")


if __name__ == "__main__":
    main()
