#!/usr/bin/env python3
"""Lightweight sweep: selection s_AB vs visibility (r^2) at fixed STRICT topology.

On the nested face under LOW recombination, directional selection on the AB
thread moves r^2 (visibility) while STRICT inclusion / |D'| are preserved. This
is the Mode-2 visibility knob; the sweep reports final r^2 and |D'| vs s_AB.

Run from the repository root:
    python dynamic_topology/parameter_sweeps/sweep_selection.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from wf_engine import wf_step, observables, TWO_N_DEFAULT


def final_state(s_AB, twoN=TWO_N_DEFAULT, T=400, reps=300, seed=3):
    eps = 1.0 / twoN
    rng = np.random.default_rng(seed)
    X = np.tile(np.array([0.15, 0.0, 0.35, 0.50]), (reps, 1))
    for _ in range(T):
        X = wf_step(X, twoN, rng, r=1e-4, s_AB=s_AB)
    ob = observables(X, eps)
    seg = ob["seg"]
    return (float(np.nanmean(ob["r2"][seg])), float(np.nanmean(ob["Dp"][seg])),
            float(np.nanmean(ob["pA"][seg])))


def main():
    print(f"{'s_AB':>8} {'mean r2':>9} {'mean|Dp|':>10} {'mean p_A':>9}")
    for s in [0.0, 0.01, 0.02, 0.03, 0.05, 0.1]:
        r2, dp, pa = final_state(s)
        print(f"{s:8.3f} {r2:9.3f} {dp:10.3f} {pa:9.3f}")
    print("note: |D'| stays high (topology held) while r^2 moves with s (visibility).")
    print("[done] sweep_selection")


if __name__ == "__main__":
    main()
