"""
Mode 2 (Visibility change): start ON the nested face (x_Ab = 0, A subset B,
|D'| = 1) and apply selection / drift / bottleneck while recombination is
LOW (face preserved). Show that r^2 and signed-r move (visibility) while
|D'| and P(B|A) are invariant (topology), and recover the |s| detection
threshold to cross-check the aDNA 5-thread model (expected ~0.03).
"""
import os
import numpy as np
from wf_engine import vec_multinomial
os.makedirs("figures", exist_ok=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(7)

TWO_N = 4000
T = 720
R = 500
pA0, pB0 = 0.05, 0.30
EPS = 0.5 / TWO_N
R_LOW = 1e-5        # preserved-face regime (from Mode 1)
MU = 0.0
s_list = [-0.05, -0.03, -0.01, 0.0, 0.01, 0.03, 0.05]




def step(X, r, mu, s_AB, twoN):
    if s_AB != 0.0:
        X = X * np.array([1 + s_AB, 1.0, 1.0, 1.0])
        X /= X.sum(1, keepdims=True)
    D = X[:, 0] * X[:, 3] - X[:, 1] * X[:, 2]
    X = X.copy()
    X[:, 0] -= r * D; X[:, 3] -= r * D
    X[:, 1] += r * D; X[:, 2] += r * D
    np.clip(X, 0.0, None, out=X)
    X /= X.sum(1, keepdims=True)
    if mu > 0.0:
        Xm = X.reshape(-1, 2, 2)
        M = np.array([[1 - mu, mu], [mu, 1 - mu]])
        Xm = np.einsum("ia,rij,jb->rab", M, Xm, M)
        X = Xm.reshape(-1, 4); X /= X.sum(1, keepdims=True)
    return vec_multinomial(twoN, X, rng) / twoN


def obs(X):
    AB, Ab, aB, ab = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    pA, pB = AB + Ab, AB + aB
    qA, qB = 1 - pA, 1 - pB
    D = AB - pA * pB
    den = np.sqrt(np.clip(pA * qA * pB * qB, 1e-12, None))
    signed_r = D / den
    r2 = signed_r ** 2
    Dmax = np.where(D >= 0, np.minimum(pA * qB, qA * pB),
                    np.minimum(pA * pB, qA * qB))
    Dp = np.where(Dmax > 1e-12, np.abs(D) / Dmax, np.nan)
    PBA = np.where(pA > EPS, AB / np.clip(pA, 1e-12, None), np.nan)
    seg = (pA > EPS) & (pA < 1 - EPS)
    return pA, r2, signed_r, Dp, PBA, seg


def init_nested():
    X = np.zeros((R, 4))
    X[:, 0] = pA0; X[:, 1] = 0.0
    X[:, 2] = pB0 - pA0; X[:, 3] = 1 - pB0
    return X


def run(s, r=R_LOW, mu=MU, btl=False):
    X = init_nested()
    pA_all = np.zeros((T + 1, R))
    r2_all = np.zeros((T + 1, R))
    Dp_m = np.zeros(T + 1); PBA_m = np.zeros(T + 1)
    for t in range(T + 1):
        pA, r2, sr, Dp, PBA, seg = obs(X)
        pA_all[t] = pA; r2_all[t] = r2
        Dp_m[t]  = np.nanmean(Dp[seg]) if seg.any() else np.nan
        PBA_m[t] = np.nanmean(PBA[seg]) if seg.any() else np.nan
        if t < T:
            twoN = 200 if (btl and 100 <= t < 130) else TWO_N
            X = step(X, r, mu, s, twoN)
    pA, r2, sr, Dp, PBA, seg = obs(X)
    extinct = (pA <= EPS).mean()
    return dict(pA_all=pA_all, r2_all=r2_all, Dp_m=Dp_m, PBA_m=PBA_m,
                extinct=extinct, final_r2=np.nanmean(r2[seg]) if seg.any() else np.nan)


res = {s: run(s) for s in s_list}

# drift envelope from s=0 (5-95 percentile of pA per generation)
pA0arr = res[0.0]["pA_all"]
env_lo = np.percentile(pA0arr, 5, axis=1)
env_hi = np.percentile(pA0arr, 95, axis=1)

print(f"{'s':>6} {'extinct':>8} {'final r²':>9} {'meanD′(T)':>10} {'P(B|A)(T)':>10} "
      f"{'detect@100':>11} {'detect@200':>11} {'first_exit':>11}")
for s in s_list:
    r = res[s]
    pa = r["pA_all"]
    # detection: fraction of reps outside s=0 envelope (one-sided by sign of s)
    if s > 0:
        d100 = (pa[100] > env_hi[100]).mean(); d200 = (pa[200] > env_hi[200]).mean()
        exit_gen = np.argmax(np.nanmean(pa, axis=1) > env_hi)
    elif s < 0:
        d100 = (pa[100] < env_lo[100]).mean(); d200 = (pa[200] < env_lo[200]).mean()
        exit_gen = np.argmax(np.nanmean(pa, axis=1) < env_lo)
    else:
        d100 = d200 = 0.0; exit_gen = 0
    exit_gen = exit_gen if exit_gen > 0 else -1
    print(f"{s:>6.2f} {r['extinct']:>8.2f} {r['final_r2']:>9.3f} "
          f"{r['Dp_m'][T]:>10.3f} {r['PBA_m'][T]:>10.3f} "
          f"{d100:>11.2f} {d200:>11.2f} {exit_gen:>11d}")

# ---- figure ----
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cmap = plt.cm.coolwarm(np.linspace(0, 1, len(s_list)))

# A: r^2 trajectories with s=0 envelope
r2env_lo = np.percentile(res[0.0]["r2_all"], 5, axis=1)
r2env_hi = np.percentile(res[0.0]["r2_all"], 95, axis=1)
ax[0].fill_between(range(T + 1), r2env_lo, r2env_hi, color="grey", alpha=0.3,
                   label="drift 5–95% (s=0)")
for c, s in zip(cmap, s_list):
    ax[0].plot(np.nanmean(res[s]["r2_all"], axis=1), color=c, label=f"s={s:+.2f}")
ax[0].set_title("Visibility: mean r²(A,B) over time")
ax[0].set_xlabel("generation"); ax[0].set_ylabel("r²")
ax[0].set_ylim(0, 1.0); ax[0].legend(fontsize=7, ncol=2)

# B: topology invariance (|D'| and P(B|A))
for c, s in zip(cmap, s_list):
    ax[1].plot(res[s]["Dp_m"], color=c, lw=1.4)
    ax[1].plot(res[s]["PBA_m"], color=c, lw=1.0, ls=":")
ax[1].set_title("Topology: |D′| (solid) & P(B|A) (dotted)")
ax[1].set_xlabel("generation"); ax[1].set_ylabel("value")
ax[1].set_ylim(0, 1.05)
ax[1].text(0.5, 0.08, "invariant under selection while A segregates",
           transform=ax[1].transAxes, fontsize=8, ha="center")

# C: detection threshold vs |s|
g_marks = [50, 100, 200]
for g, mk in zip(g_marks, ["o", "s", "^"]):
    fr = []
    for s in s_list:
        pa = res[s]["pA_all"]
        if s > 0:   fr.append((pa[g] > env_hi[g]).mean())
        elif s < 0: fr.append((pa[g] < env_lo[g]).mean())
        else:       fr.append(0.0)
    ax[2].plot(s_list, fr, marker=mk, label=f"gen {g}")
ax[2].axvline(0.03, color="k", ls=":", lw=0.8)
ax[2].axvline(-0.03, color="k", ls=":", lw=0.8)
ax[2].set_title("Detection: frac of reps outside drift envelope")
ax[2].set_xlabel("selection coefficient s"); ax[2].set_ylabel("detected fraction")
ax[2].set_ylim(-0.02, 1.02); ax[2].legend(fontsize=8)

plt.tight_layout()
plt.savefig("figures/mode2_visibility.png", dpi=130)
print("\nsaved figure")

# bottleneck cross-check (variance inflation without directional trend)
print("\nBottleneck (Ne=100, gen100-130) vs drift, s=0:")
bd = run(0.0, btl=True); nd = res[0.0]
print(f"  pA SD at T:  drift={nd['pA_all'][T].std():.3f}  bottleneck={bd['pA_all'][T].std():.3f}")
print(f"  meanD′ at T: drift={nd['Dp_m'][T]:.3f}  bottleneck={bd['Dp_m'][T]:.3f}")
