#!/usr/bin/env python3
"""Appendix check: the s=1/2 leaf has constant Gaussian curvature K = 1/4.

Run from the repository root:
    python fisher_geometry/appendix_checks/check_s_half_constant_curvature.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import md_leaf as L


def main():
    K = L.brioschi_numeric()
    vals = [K(0.5, Mv, Dv)
            for Mv in (-0.25, -0.15, -0.05, 0.0, 0.05, 0.15, 0.25)
            for Dv in (-0.08, -0.04, 0.0, 0.04, 0.08, 0.12)
            if L.feasible(0.5, Mv, Dv)]
    dev = max(abs(v - 0.25) for v in vals)
    print(f"K range on s=1/2 leaf over {len(vals)} points: "
          f"[{min(vals):.6f}, {max(vals):.6f}]  max|K-1/4|={dev:.2e}")
    assert dev < 1e-6, "s=1/2 leaf is not constant K=1/4"
    print("[OK] constant curvature K = 1/4 on the s = 1/2 leaf")


if __name__ == "__main__":
    main()
