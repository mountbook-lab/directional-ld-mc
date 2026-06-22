"""
Mode 3 (Breaking): start ON the nested face (STRICT A subset B, x_Ab = 0,
|D'| = 1) and apply a recombination/gene-conversion PULSE that introduces
the forbidden haplotype Ab -> |D'| drops below 1, STRICT -> PARTIAL.
  3a: recombination pulse = true topology break (P(B|A) drops). Phase
      diagram over (r_pulse x T_pulse); reversibility after pulse.
  3b: partner-allele expansion (admixture adding aB) = specificity erosion
      WITHIN STRICT: P(A|B) drops while |D'| and P(B|A) are held at 1.
      This is the honest mapping of the European P(INS|proxy) 0.74->0.28 event.
"""
import os
import numpy as np
from wf_engine import vec_multinomial
os.makedirs("figures", exist_ok=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(99)

TWO_N = 4000
T = 720
EPS = 0.5 / TWO_N
R_BASE = 1e-5
MU = 0.0




def step(X, r, mu=0.0, m_aB=0.0):
    # recombination
    D = X[:, 0] * X[:, 3] - X[:, 1] * X[:, 2]
    X = X.copy()
    X[:, 0] -= r * D; X[:, 3] -= r * D; X[:, 1] += r * D; X[:, 2] += r * D
    np.clip(X, 0.0, None, out=X); X /= X.sum(1, keepdims=True)
    # admixture: fraction m of population replaced by aB migrants (proxy w/o INS)
    if m_aB > 0.0:
        X = (1 - m_aB) * X
        X[:, 2] += m_aB
        X /= X.sum(1, keepdims=True)
    return vec_multinomial(TWO_N, X, rng) / TWO_N


def obs(X):
    AB, Ab, aB, ab = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    pA, pB = AB + Ab, AB + aB
    qA, qB = 1 - pA, 1 - pB
    D = AB - pA * pB
    Dmax = np.where(D >= 0, np.minimum(pA * qB, qA * pB),
                    np.minimum(pA * pB, qA * qB))
    Dp = np.where(Dmax > 1e-12, np.abs(D) / Dmax, np.nan)
    PBA = np.where(pA > EPS, AB / np.clip(pA, 1e-12, None), np.nan)
    PAB = np.where(pB > EPS, AB / np.clip(pB, 1e-12, None), np.nan)
    seg = (pA > EPS) & (pA < 1 - EPS)
    strict = (Ab < EPS) & (AB > EPS)
    return Dp, PBA, PAB, Ab, seg, strict


def init_nested(R, pA0=0.10, pB0=0.30):
    X = np.zeros((R, 4))
    X[:, 0] = pA0; X[:, 1] = 0.0; X[:, 2] = pB0 - pA0; X[:, 3] = 1 - pB0
    return X


# ---------- 3a: recombination pulse, trajectories ----------
R = 500; t0 = 200; Tp = 100
pulses = [0.0, 1e-2, 1e-1, 5e-1]
traj = {}
for rp in pulses:
    X = init_nested(R)
    Dp_t = np.zeros(T + 1); PBA_t = np.zeros(T + 1); Ab_t = np.zeros(T + 1)
    for t in range(T + 1):
        Dp, PBA, PAB, Ab, seg, strict = obs(X)
        Dp_t[t] = np.nanmean(Dp[seg]); PBA_t[t] = np.nanmean(PBA[seg]); Ab_t[t] = Ab.mean()
        if t < T:
            r = rp if (t0 <= t < t0 + Tp) else R_BASE
            X = step(X, r)
    traj[rp] = (Dp_t, PBA_t, Ab_t)

print("3a recombination pulse (Tp=100):")
print(f"{'r_pulse':>8} {'D′ pre':>7} {'D′ end-pulse':>12} {'D′ T':>7} {'PARTIAL@T':>10}")
for rp in pulses:
    Dp_t, PBA_t, Ab_t = traj[rp]
    # PARTIAL fraction at T
    X = init_nested(R)
    for t in range(T):
        r = rp if (t0 <= t < t0 + Tp) else R_BASE
        X = step(X, r)
    _, _, _, Ab, seg, strict = obs(X)
    partial = ((~strict) & seg).sum() / max(seg.sum(), 1)
    print(f"{rp:>8.0e} {Dp_t[t0-1]:>7.3f} {Dp_t[t0+Tp]:>12.3f} {Dp_t[T]:>7.3f} {partial:>10.3f}")

# ---------- 3a: phase diagram (r_pulse x T_pulse) -> mean |D'| at T ----------
Rp = 300
rp_grid = [1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1]
Tp_grid = [10, 30, 100, 300]
heat = np.zeros((len(Tp_grid), len(rp_grid)))
for i, Tp_ in enumerate(Tp_grid):
    for j, rp in enumerate(rp_grid):
        X = init_nested(Rp)
        for t in range(T):
            r = rp if (t0 <= t < t0 + Tp_) else R_BASE
            X = step(X, r)
        Dp, PBA, PAB, Ab, seg, strict = obs(X)
        heat[i, j] = np.nanmean(Dp[seg])

# ---------- 3b: specificity erosion (European anchor) ----------
# start at P(A|B)=0.74 (x_AB=0.10, x_aB=0.035), admixture adds aB -> P(A|B) falls
R2 = 500
Xb = np.zeros((R2, 4)); Xb[:, 0] = 0.10; Xb[:, 2] = 0.035; Xb[:, 3] = 1 - 0.135
m = 0.004; tA0 = 200; TpA = 300
PAB_t = np.zeros(T + 1); Dp2_t = np.zeros(T + 1); PBA2_t = np.zeros(T + 1)
X = Xb.copy()
for t in range(T + 1):
    Dp, PBA, PAB, Ab, seg, strict = obs(X)
    PAB_t[t] = np.nanmean(PAB[seg]); Dp2_t[t] = np.nanmean(Dp[seg]); PBA2_t[t] = np.nanmean(PBA[seg])
    if t < T:
        mm = m if (tA0 <= t < tA0 + TpA) else 0.0
        X = step(X, R_BASE, m_aB=mm)
print("\n3b specificity erosion (admixture adds aB; STRICT must hold):")
print(f"  P(A|B): start={PAB_t[tA0]:.3f}  end={PAB_t[T]:.3f}   (European: 0.74 -> 0.28)")
print(f"  |D′| held: start={Dp2_t[tA0]:.3f} end={Dp2_t[T]:.3f}   P(B|A): start={PBA2_t[tA0]:.3f} end={PBA2_t[T]:.3f}")

# ---------- figure ----------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cmap = plt.cm.plasma(np.linspace(0, 0.85, len(pulses)))

ax[0].axvspan(t0, t0 + Tp, color="orange", alpha=0.15)
for c, rp in zip(cmap, pulses):
    Dp_t, PBA_t, Ab_t = traj[rp]
    ax[0].plot(Dp_t, color=c, label=f"r_pulse={rp:g}")
ax[0].set_title("3a: |D′| under recombination pulse (shaded)")
ax[0].set_xlabel("generation"); ax[0].set_ylabel("|D′|")
ax[0].set_ylim(0, 1.05); ax[0].legend(fontsize=8)

im = ax[1].imshow(heat, origin="lower", aspect="auto", cmap="viridis_r",
                  vmin=0, vmax=1,
                  extent=[-0.5, len(rp_grid) - 0.5, -0.5, len(Tp_grid) - 0.5])
ax[1].set_xticks(range(len(rp_grid))); ax[1].set_xticklabels([f"{x:g}" for x in rp_grid], rotation=45)
ax[1].set_yticks(range(len(Tp_grid))); ax[1].set_yticklabels(Tp_grid)
ax[1].set_title("3a: mean |D′| at T (break phase diagram)")
ax[1].set_xlabel("r_pulse"); ax[1].set_ylabel("pulse duration (gen)")
fig.colorbar(im, ax=ax[1], fraction=0.046, pad=0.04, label="|D′| (low = broken)")

ax[2].axvspan(tA0, tA0 + TpA, color="steelblue", alpha=0.12)
ax[2].plot(PAB_t, color="firebrick", lw=2, label="P(A|B)=P(INS|proxy)")
ax[2].plot(Dp2_t, color="black", lw=1.4, label="|D′|")
ax[2].plot(PBA2_t, color="grey", lw=1.2, ls=":", label="P(B|A)=P(proxy|INS)")
ax[2].axhline(0.74, color="firebrick", ls=":", lw=0.7); ax[2].axhline(0.28, color="firebrick", ls=":", lw=0.7)
ax[2].set_title("3b: specificity erosion (European anchor)")
ax[2].set_xlabel("generation"); ax[2].set_ylabel("value")
ax[2].set_ylim(0, 1.05); ax[2].legend(fontsize=8)

plt.tight_layout()
plt.savefig("figures/mode3_breaking.png", dpi=130)
print("\nsaved figure")
