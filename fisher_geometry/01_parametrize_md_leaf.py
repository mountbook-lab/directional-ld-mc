#!/usr/bin/env python3
"""01 - Parametrize the fixed-frequency (M, D) leaf and verify the simplex identity.

Prints the four haplotype frequencies as functions of (s, M, D), checks that
they sum to 1 identically, and evaluates them at a few representative points.

Run from the repository root:
    python fisher_geometry/01_parametrize_md_leaf.py
"""
import sympy as sp
import md_leaf as L


def main():
    x = L.haplotype_freqs()
    print("Haplotype frequencies on the (M, D) leaf:")
    for k in ("11", "10", "01", "00"):
        print(f"  x{k} = {x[k]}")

    total = sp.simplify(sum(L.freqs_list()))
    print(f"\nsum_h x_h = {total}")
    assert total == 1, "haplotype frequencies must sum to 1"
    print("  [OK] simplex identity sum_h x_h == 1")

    print("\nNumeric checks:")
    for sv, Mv, Dv in [(0.5, 0.0, 0.0), (0.3, 0.1, 0.02), (0.2, -0.05, -0.01)]:
        xs = L.numeric_freqs(sv, Mv, Dv)
        ok = L.feasible(sv, Mv, Dv)
        print(f"  (s,M,D)=({sv},{Mv},{Dv}) -> {[round(float(v),4) for v in xs]} "
              f"sum={float(sum(xs)):.6f} feasible={ok}")
    print("\n[done] 01_parametrize_md_leaf")


if __name__ == "__main__":
    main()
