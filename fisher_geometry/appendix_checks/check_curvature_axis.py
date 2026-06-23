#!/usr/bin/env python3
"""Appendix check: Brioschi curvature on M=D=0 equals the closed form
    K(s) = 1/4 + (2s-1)^2 / (4 s (1-s)).

Run from the repository root:
    python fisher_geometry/appendix_checks/check_curvature_axis.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import sympy as sp
import md_leaf as L


def main():
    K = L.brioschi_numeric()
    cf = sp.lambdify((L.s,), L.closed_form_axis_curvature(), "numpy")
    err = max(abs(K(sv, 0.0, 0.0) - float(cf(sv))) for sv in np.linspace(0.1, 0.9, 25))
    print(f"max |Brioschi - closed form| on the axis = {err:.3e}")
    assert err < 1e-9, "axis curvature does not match closed form"
    print("[OK] K(s,0,0) == 1/4 + (2s-1)^2/(4 s (1-s))")


if __name__ == "__main__":
    main()
