#!/usr/bin/env python3
"""Lightweight sweep: mutation rate mu vs carrier-set class outcome.

Higher class-regeneration (mutation) rates repopulate absent haplotypes and can
pull STRICT inclusion toward PARTIAL. Reports the final class mix vs mu.

Run from the repository root:
    python dynamic_topology/parameter_sweeps/sweep_mutation.py
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from collections import Counter
from wf_engine import wf_step, observables, carrier_class, TWO_N_DEFAULT


def final_classes(mu, twoN=TWO_N_DEFAULT, T=720, reps=300, seed=2):
    eps = 1.0 / twoN
    rng = np.random.default_rng(seed)
    X = np.tile(np.array([0.15, 0.0, 0.35, 0.50]), (reps, 1))
    for _ in range(T):
        X = wf_step(X, twoN, rng, r=1e-3, mu=mu)
    ob = observables(X, eps)
    seg = ob["seg"]
    cls = carrier_class(X, eps)[seg]
    c = Counter(cls.tolist())
    n = max(len(cls), 1)
    return {k: c.get(k, 0) / n for k in
            ("STRICT_A_in_B", "PARTIAL", "DISJOINT", "IDENTICAL", "STRICT_B_in_A")}


def main():
    keys = ("STRICT_A_in_B", "PARTIAL", "DISJOINT", "IDENTICAL")
    print(f"{'mu':>10} " + " ".join(f"{k:>14}" for k in keys))
    for mu in [0.0, 1e-5, 1e-4, 1e-3, 5e-3]:
        f = final_classes(mu)
        print(f"{mu:10.4g} " + " ".join(f"{f[k]:14.3f}" for k in keys))
    print("[done] sweep_mutation")


if __name__ == "__main__":
    main()
