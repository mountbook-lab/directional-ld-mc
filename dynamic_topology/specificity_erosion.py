#!/usr/bin/env python3
"""
Specificity erosion WITHIN STRICT carrier-set topology.

Start ON the nested face (STRICT A subset B: x_Ab = 0, |D'| = 1, P(B|A) = 1) with
a rare focal allele A nested inside a common partner B. Apply partner-allele
EXPANSION (admixture that adds the aB haplotype) under LOW recombination.

The STRICT inclusion is preserved (x_Ab stays ~ 0, so |D'| = 1 and P(B|A) = 1),
but the partner carrier set B grows, so the tag specificity P(A|B) = x_AB / p_B
falls. Topology intact, specificity lost.

The default example reproduces the manuscript-scale erosion: starting from a
nested allele with P(A|B) ~ 0.73, the tag specificity decays to ~ 0.10 over
T = 720 generations while |D'| and P(B|A) stay ~ 1 and the STRICT class is held.
(The initial frequencies and admixture rate are an illustrative parameterization
chosen to land on those manuscript values; the qualitative behaviour - STRICT
preserved, P(A|B) falling - is robust across nearby settings, see the
parameter_sweeps/ admixture knob.)

Defaults: 2N = 4000, T = 720 generations, absence threshold eps = 1/(2N).

Run from the repository root:
    python dynamic_topology/specificity_erosion.py
"""
import os
import numpy as np
from wf_engine import wf_step, observables, carrier_class, TWO_N_DEFAULT

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs", "dynamic_topology")


def run(twoN=TWO_N_DEFAULT, T=720, m_aB=0.0016, r=1e-5, seed=7, reps=400):
    eps = 1.0 / twoN
    rng = np.random.default_rng(seed)
    # rare A fully nested in common B, with initial tag specificity
    # P(A|B) = x_AB / p_B = 0.15 / 0.205 ~ 0.73 (x = [AB, Ab, aB, ab])
    x0 = np.array([0.15, 0.0, 0.055, 0.795])
    X = np.tile(x0, (reps, 1))
    traj = []
    for t in range(T + 1):
        ob = observables(X, eps)
        cls = carrier_class(X, eps)
        seg = ob["seg"]
        strict_frac = np.mean(cls[seg] == "STRICT_A_in_B") if seg.any() else np.nan
        traj.append(dict(t=t,
                         pB=np.nanmean(ob["pB"][seg]),
                         PAB=np.nanmean(ob["PAB"][seg]),
                         PBA=np.nanmean(ob["PBA"][seg]),
                         Dp=np.nanmean(ob["Dp"][seg]),
                         r2=np.nanmean(ob["r2"][seg]),
                         strict_frac=strict_frac))
        if t < T:
            X = wf_step(X, twoN, rng, r=r, m_aB=m_aB)
    return traj


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    traj = run()
    print(f"{'gen':>5} {'p_B':>7} {'P(A|B)':>8} {'P(B|A)':>8} {'|D'+chr(39)+'|':>7} {'r2':>7} {'STRICT%':>8}")
    for row in traj[::120]:
        print(f"{row['t']:5d} {row['pB']:7.3f} {row['PAB']:8.3f} {row['PBA']:8.3f} "
              f"{row['Dp']:7.3f} {row['r2']:7.3f} {row['strict_frac']*100:7.1f}%")

    t = [r["t"] for r in traj]
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.2))
        ax.plot(t, [r["PAB"] for r in traj], label="P(A|B) tag specificity", color="#c0392b")
        ax.plot(t, [r["PBA"] for r in traj], label="P(B|A)  (inclusion)", color="#2f6fb3")
        ax.plot(t, [r["Dp"] for r in traj], label="|D'|  (topology)", color="#27ae60", ls="--")
        ax.plot(t, [r["r2"] for r in traj], label="r^2  (visibility)", color="0.5", ls=":")
        ax.set_xlabel("generation"); ax.set_ylabel("value"); ax.set_ylim(-0.02, 1.05)
        ax.set_title("Specificity erosion within STRICT topology")
        ax.legend(fontsize=8)
        fig.tight_layout()
        out = os.path.join(OUTDIR, "specificity_erosion.png")
        fig.savefig(out, dpi=140)
        print(f"\nwrote {os.path.relpath(out)}")
    except Exception as e:  # plotting is optional
        print(f"(plot skipped: {e})")
    print("[done] specificity_erosion")


if __name__ == "__main__":
    main()
