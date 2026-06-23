#!/usr/bin/env python3
"""Appendix check: the induced Fisher metric is symmetric (g_MD == g_DM).

Run from the repository root:
    python fisher_geometry/appendix_checks/check_metric_symmetry.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import sympy as sp
import md_leaf as L


def main():
    g = L.fisher_metric()
    diff = sp.simplify(g[0, 1] - g[1, 0])
    print(f"g_MD - g_DM = {diff}")
    assert diff == 0, "Fisher metric is not symmetric"
    print("[OK] metric symmetric (g_MD == g_DM)")


if __name__ == "__main__":
    main()
