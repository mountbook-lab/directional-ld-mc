#!/usr/bin/env python3
"""Appendix check: g_MD vanishes along M=0 and along D=0 (orthogonal axes).

Run from the repository root:
    python fisher_geometry/appendix_checks/check_orthogonality_axes.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import sympy as sp
import md_leaf as L


def main():
    _, gMD, _ = L.metric_components()
    onM0 = sp.simplify(gMD.subs(L.M, 0))
    onD0 = sp.simplify(gMD.subs(L.D, 0))
    print(f"g_MD|_(M=0) = {onM0}")
    print(f"g_MD|_(D=0) = {onD0}")
    assert onM0 == 0 and onD0 == 0, "orthogonality along axes failed"
    print("[OK] g_MD = 0 along M=0 and along D=0")


if __name__ == "__main__":
    main()
