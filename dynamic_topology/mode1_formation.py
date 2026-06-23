"""
Mode 1 (Formation / persistence of carrier-set topology)
2-locus 4-haplotype Wright-Fisher on the Fisher haplotype simplex.

Primary protocol (1b): a rare focal allele A is BORN nested on a common
partner background B (x_Ab = 0  ->  A subset B, |D'| = 1, low r^2).
Question: does it STAY nested (low recombination) or get peeled off
(high recombination), under neutrality?

Defaults: Ne = 2000 diploid (2N = 4000), neutral, mu swept as an
explicit class-regeneration rate, T = 720 gen (18 kyr at 25 yr/gen).
"""
import os
import numpy as np
from wf_engine import vec_multinomial
os.makedirs("figures", exist_ok=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(12345)

TWO_N = 4000          # 2N haplotypes (N = 2000 diploid)
T = 720               # generations
R = 500               # replicates per cell
pA0 = 0.05            # rare focal allele (born entirely on B background)
pB0 = 0.30            # common partner
EPS = 0.5 / TWO_N     # "absent" threshold (zero copies)

r_list  = [0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.5]
mu_list = [0.0, 1e-5, 1e-4]

M2 = lambda mu: np.array([[1 - mu, mu], [mu, 1 - mu]])




def step(X, r, mu, s_AB=0.0):
    # selection on AB thread (off by default)
    if s_AB != 0.0:
        w = np.array([1 + s_AB, 1.0, 1.0, 1.0])
        X = X * w
        X /= X.sum(1, keepdims=True)
    # recombination
    D = X[:, 0] * X[:, 3] - X[:, 1] * X[:, 2]
    X = X.copy()
    X[:, 0] -= r * D; X[:, 3] -= r * D
    X[:, 1] += r * D; X[:, 2] += r * D
    np.clip(X, 0.0, None, out=X)
    X /= X.sum(1, keepdims=True)
    # mutation (per-locus symmetric): X' = M^T X M, indices [A/a][B/b]
    if mu > 0.0:
        Xm = X.reshape(-1, 2, 2)
        M = M2(mu)
        Xm = np.einsum("ia,rij,jb->rab", M, Xm, M)
        X = Xm.reshape(-1, 4)
        X /= X.sum(1, keepdims=True)
    # drift
    return vec_multinomial(TWO_N, X, rng) / TWO_N


def obs(X):
    AB, Ab, aB, ab = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    pA, pB = AB + Ab, AB + aB
    qA, qB = 1 - pA, 1 - pB
    D = AB - pA * pB
    den = np.sqrt(np.clip(pA * qA * pB * qB, 1e-12, None))
    r2 = (D / den) ** 2
    Dmax = np.where(D >= 0, np.minimum(pA * qB, qA * pB),
                    np.minimum(pA * pB, qA * qB))
    Dp = np.where(Dmax > 1e-12, np.abs(D) / Dmax, 0.0)
    seg = (pA > EPS) & (pA < 1 - EPS)          # A still segregating
    nested = (Ab < EPS) & (AB > EPS)            # STRICT A subset B
    return pA, r2, Dp, seg, nested


def init_nested():
    X = np.zeros((R, 4))
    X[:, 0] = pA0                 # AB  (all A on B background)
    X[:, 1] = 0.0                 # Ab  (none -> nested)
    X[:, 2] = pB0 - pA0           # aB
    X[:, 3] = 1 - pB0             # ab
    return X


def init_LE():
    X = np.zeros((R, 4))
    X[:, 0] = pA0 * pB0
    X[:, 1] = pA0 * (1 - pB0)
    X[:, 2] = (1 - pA0) * pB0
    X[:, 3] = (1 - pA0) * (1 - pB0)
    return X


def run(r, mu, init):
    X = init()
    Dp_t = np.zeros(T + 1)
    nest_t = np.zeros(T + 1)
    for t in range(T + 1):
        pA, r2, Dp, seg, nested = obs(X)
        s = seg.sum()
        Dp_t[t]   = Dp[seg].mean() if s > 0 else np.nan
        nest_t[t] = (nested & seg).sum() / s if s > 0 else np.nan
        if t < T:
            X = step(X, r, mu)
    pA, r2, Dp, seg, nested = obs(X)
    s = seg.sum()
    final = dict(
        surv=s / R,
        nested_frac=(nested & seg).sum() / s if s > 0 else np.nan,
        mean_Dp=Dp[seg].mean() if s > 0 else np.nan,
        mean_r2=r2[seg].mean() if s > 0 else np.nan,
        r2_surv=r2[seg], Dp_surv=Dp[seg],
    )
    return Dp_t, nest_t, final


# ---- primary grid (1b: born nested) ----
print(f"{'r':>8} {'mu':>8} {'surv':>6} {'nested@T':>9} {'meanD′':>7} {'mean r²':>8}")
results = {}
for mu in mu_list:
    for r in r_list:
        Dp_t, nest_t, fin = run(r, mu, init_nested)
        results[(r, mu)] = (Dp_t, nest_t, fin)
        print(f"{r:>8.0e} {mu:>8.0e} {fin['surv']:>6.2f} "
              f"{fin['nested_frac']:>9.3f} {fin['mean_Dp']:>7.3f} {fin['mean_r2']:>8.3f}")

# ---- LE-start control (1a) at mu = 1e-5 ----
print("\nLE-start control (mu=1e-5): fraction reaching |D'|=1 face")
for r in r_list:
    Dp_t, nest_t, fin = run(r, 1e-5, init_LE)
    onface = (fin['Dp_surv'] > 0.999).mean()
    print(f"  r={r:>8.0e}  |D'|=1 frac={onface:>5.3f}  meanD′={fin['mean_Dp']:>5.3f}")

# ---- figure ----
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cmap = plt.cm.viridis(np.linspace(0, 0.9, len(r_list)))

mu_show = 1e-5
for c, r in zip(cmap, r_list):
    Dp_t, nest_t, fin = results[(r, mu_show)]
    ax[0].plot(Dp_t, color=c, label=f"r={r:g}")
ax[0].set_title(f"Mean |D′| of survivors over time (μ={mu_show:g})")
ax[0].set_xlabel("generation"); ax[0].set_ylabel("|D′|")
ax[0].set_ylim(0, 1.02); ax[0].legend(fontsize=8)

for mu, ls in zip(mu_list, ["-", "--", ":"]):
    xs = [np.log10(r) if r > 0 else -6.0 for r in r_list]
    ys = [results[(r, mu)][2]["nested_frac"] for r in r_list]
    ax[1].plot(xs, ys, ls, marker="o", label=f"μ={mu:g}")
ax[1].set_title("Nested fraction at gen 720 (STRICT A⊂B)")
ax[1].set_xlabel("log10 r  (0 plotted at -6)")
ax[1].set_ylabel("fraction of survivors nested")
ax[1].set_ylim(-0.02, 1.02); ax[1].legend(fontsize=8)

for c, r in zip(cmap, r_list):
    fin = results[(r, mu_show)][2]
    ax[2].scatter(fin["r2_surv"], fin["Dp_surv"], s=6, alpha=0.25, color=c)
ax[2].set_title(f"Survivors at gen 720 on (r², |D′|)  (μ={mu_show:g})")
ax[2].set_xlabel("r²"); ax[2].set_ylabel("|D′|")
ax[2].set_xlim(-0.02, 1.02); ax[2].set_ylim(-0.02, 1.02)
ax[2].axhline(1.0, color="grey", lw=0.6, ls=":")

plt.tight_layout()
plt.savefig("figures/mode1_formation.png", dpi=130)
print("\nsaved figure")
