#!/usr/bin/env python3
"""Lightweight control: population size 2N (bottleneck severity) vs drift outcome.

Pure-drift control (no recombination/selection/mutation) from the nested start.
Smaller 2N = stronger drift = faster loss of the focal allele and noisier
topology; this sweep reports the segregating fraction and final STRICT fraction.

Run from the repository root:
    python dynamic_topology/parameter_sweeps/bottleneck_control.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from wf_engine import wf_step, observables, carrier_class


def run(twoN, T=720, reps=400, seed=4):
    eps = 1.0 / twoN
    rng = np.random.default_rng(seed)
    X = np.tile(np.array([0.15, 0.0, 0.35, 0.50]), (reps, 1))
    for _ in range(T):
        X = wf_step(X, twoN, rng)  # pure drift
    ob = observables(X, eps)
    seg = ob["seg"]
    seg_frac = float(np.mean(seg))
    cls = carrier_class(X, eps)
    strict = float(np.mean(cls[seg] == "STRICT_A_in_B")) if seg.any() else np.nan
    return seg_frac, strict


def main():
    print(f"{'2N':>8} {'seg_frac':>10} {'STRICT_frac':>12}")
    for twoN in [200, 500, 1000, 2000, 4000, 10000]:
        sf, st = run(twoN)
        print(f"{twoN:8d} {sf:10.3f} {st:12.3f}")
    print("[done] bottleneck_control")


if __name__ == "__main__":
    main()
