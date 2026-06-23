#!/usr/bin/env python3
"""Lightweight sweep: recombination rate r vs persistence of STRICT topology.

From a nested start (rare A inside common B, x_Ab = 0) run T generations at a
range of recombination rates and report the final fraction of replicates still
STRICT (formation/persistence at low r; peeling/breakdown at high r).

Run from the repository root:
    python dynamic_topology/parameter_sweeps/sweep_recombination.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from wf_engine import wf_step, observables, carrier_class, TWO_N_DEFAULT


def final_strict(r, twoN=TWO_N_DEFAULT, T=720, reps=300, seed=1):
    eps = 1.0 / twoN
    rng = np.random.default_rng(seed)
    X = np.tile(np.array([0.15, 0.0, 0.35, 0.50]), (reps, 1))
    for _ in range(T):
        X = wf_step(X, twoN, rng, r=r, mu=1e-4)
    ob = observables(X, eps)
    cls = carrier_class(X, eps)
    seg = ob["seg"]
    sf = np.mean(cls[seg] == "STRICT_A_in_B") if seg.any() else np.nan
    return sf, float(np.nanmean(ob["Dp"][seg])), float(np.nanmean(ob["r2"][seg]))


def main():
    print(f"{'r':>10} {'STRICT_frac':>12} {'mean|Dp|':>10} {'mean r2':>9}")
    for r in [0.0, 1e-4, 1e-3, 1e-2, 5e-2, 1e-1, 5e-1]:
        sf, dp, r2 = final_strict(r)
        print(f"{r:10.4g} {sf:12.3f} {dp:10.3f} {r2:9.3f}")
    print("[done] sweep_recombination")


if __name__ == "__main__":
    main()
