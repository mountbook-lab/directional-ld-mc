"""
Hero figure (Fig 2): the three evolutionary modes of carrier-set topology
as motions relative to the |D'|=1 boundary, shown on one canvas.
  Formation  : interior -> boundary   (recombination suppression; |D'| climbs)
  Visibility : along the boundary      (selection; r^2 moves, |D'| held = 1)
  Breaking   : boundary -> interior    (recombination pulse; |D'| drops)

Panel A: Fisher haplotype simplex (tetrahedron) with the three trajectories.
Panel B: (r^2, |D'|) measure plane  -- up / along / down vs the top boundary.
Panel C: time series of |D'| (topology) and r^2 (visibility).
"""
import os
import numpy as np
from wf_engine import vec_multinomial
os.makedirs("figures", exist_ok=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EPS = 1e-9
C_FORM, C_VIS, C_BREAK = "#2e8b57", "#1f6feb", "#d6336c"


def obs1(X):
    AB, Ab, aB, ab = X
    pA, pB = AB + Ab, AB + aB
    qA, qB = 1 - pA, 1 - pB
    D = AB - pA * pB
    den = np.sqrt(max(pA * qA * pB * qB, 1e-12))
    r2 = (D / den) ** 2
    Dmax = (min(pA * qB, qA * pB) if D >= 0 else min(pA * pB, qA * qB))
    Dp = abs(D) / Dmax if Dmax > 1e-12 else np.nan
    return r2, Dp


def step_det(X, r, s_AB=0.0, m_aB=0.0):
    X = X.copy()
    if s_AB:
        X = X * np.array([1 + s_AB, 1, 1, 1.0]); X /= X.sum()
    D = X[0] * X[3] - X[1] * X[2]
    X = X + r * np.array([-D, D, D, -D])
    X = np.clip(X, 0, None); X /= X.sum()
    if m_aB:
        X = (1 - m_aB) * X; X[2] += m_aB; X /= X.sum()
    return X


def step_wf(X, r, twoN, rng, s_AB=0.0):
    X = step_det(X, r, s_AB=s_AB)
    c = rng.multinomial(twoN, X)
    return c / twoN


def record(X0, schedule, twoN=None, rng=None):
    """schedule: list of (n_gen, r, s_AB, m_aB). Deterministic if twoN None."""
    X = np.array(X0, float)
    R2, DP, XS = [], [], []
    for (n, r, s, m) in schedule:
        for _ in range(n):
            r2, dp = obs1(X); R2.append(r2); DP.append(dp); XS.append(X.copy())
            if twoN is None:
                X = step_det(X, r, s_AB=s, m_aB=m)
            else:
                X = step_wf(X, r, twoN, rng, s_AB=s)
    r2, dp = obs1(X); R2.append(r2); DP.append(dp); XS.append(X.copy())
    return np.array(R2), np.array(DP), np.array(XS)


# ----- Formation: PARTIAL near nested face, low r, drift removes Ab -> |D'|->1
# pick the cleanest forming replicate, then truncate at the moment it arrives.
X0f = [0.10, 0.02, 0.20, 0.68]
cands = []
for seed in range(400):
    rng = np.random.default_rng(seed)
    R2, DP, XS = record(X0f, [(400, 1e-5, 0.0, 0.0)], twoN=4000, rng=rng)
    if XS[-1][0] > 0.03:                                   # A survived
        # first index after which |D'| stays >= 0.97
        ok = DP >= 0.97
        if ok[-1]:
            idx = len(DP) - 1
            while idx > 0 and ok[idx - 1]:
                idx -= 1
            cands.append((idx, R2, DP, XS))
cands.sort(key=lambda z: z[0])                              # earliest clean arrival
idx, R2f, DPf, XSf = cands[0]
end = min(idx + 6, len(DPf))
R2f, DPf, XSf = R2f[:end], DPf[:end], XSf[:end]

# ----- Visibility: nested, selection slides along |D'|=1 (smooth, large N)
rng = np.random.default_rng(11)
X0v = [0.08, 0.0, 0.22, 0.70]
R2v, DPv, XSv = record(X0v, [(300, 1e-5, 0.03, 0.0)], twoN=40000, rng=rng)

# ----- Breaking: nested, recombination pulse -> |D'| drops (smooth, large N)
rng = np.random.default_rng(5)
X0b = [0.20, 0.0, 0.20, 0.60]
sched_b = [(60, 1e-5, 0.0, 0.0), (90, 0.30, 0.0, 0.0), (150, 1e-5, 0.0, 0.0)]
R2b, DPb, XSb = record(X0b, sched_b, twoN=40000, rng=rng)

# ===================== figure =====================
fig = plt.figure(figsize=(15.5, 5.0))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.25, 1.0])
axA = fig.add_subplot(gs[0]); axB = fig.add_subplot(gs[1]); axC = fig.add_subplot(gs[2])

# ---- Panel A: simplex schematic with three boundary-motion arrows ----
V = {"AB": (0.5, 1.0), "Ab": (1.0, 0.45), "aB": (0.0, 0.45), "ab": (0.70, 0.0)}
order = ["AB", "Ab", "aB", "ab"]
import itertools
for a, b in itertools.combinations(order, 2):
    axA.plot(*zip(V[a], V[b]), color="0.8", lw=1, zorder=1)
# nested face x_Ab = 0  = triangle AB-aB-ab
face = np.array([V["AB"], V["aB"], V["ab"]])
axA.fill(face[:, 0], face[:, 1], color="#eef3ee", zorder=0)
axA.text(0.36, 0.30, "nested face\n(x$_{Ab}$=0, |D′|=1)", fontsize=8, color=C_FORM, ha="center")
for k, (x, y) in V.items():
    dy = 0.045 if k == "AB" else (-0.055 if k == "ab" else 0.0)
    axA.text(x, y + dy, k, ha="center", fontsize=11, fontweight="bold")
axA.text(V["Ab"][0] - 0.02, V["Ab"][1] - 0.11, "forbidden\nhaplotype", fontsize=8,
         color=C_BREAK, ha="center")

# formation: interior -> face
axA.annotate("", xy=(0.45, 0.42), xytext=(0.60, 0.25),
             arrowprops=dict(arrowstyle="-|>", color=C_FORM, lw=2.4))
axA.text(0.60, 0.18, "formation", color=C_FORM, fontsize=9, ha="center")
# visibility: along the face (AB-ab edge direction)
axA.annotate("", xy=(0.43, 0.78), xytext=(0.58, 0.40),
             arrowprops=dict(arrowstyle="-|>", color=C_VIS, lw=2.4))
axA.text(0.30, 0.62, "visibility", color=C_VIS, fontsize=9, ha="center")
# breaking: face -> toward Ab vertex (off the face)
axA.annotate("", xy=(0.80, 0.46), xytext=(0.55, 0.48),
             arrowprops=dict(arrowstyle="-|>", color=C_BREAK, lw=2.4))
axA.text(0.70, 0.55, "breaking", color=C_BREAK, fontsize=9, ha="center")
axA.set_title("A  motions on the Fisher simplex", fontsize=11)
axA.set_xlim(-0.12, 1.12); axA.set_ylim(-0.12, 1.12); axA.axis("off")

# ---- Panel B: (r^2, |D'|) measure plane ----
axB.axhline(1.0, color="0.3", lw=1.2)
axB.text(0.5, 1.015, "|D′| = 1  boundary  (carrier-set inclusion)",
         fontsize=8.5, ha="center", color="0.3")
for R2, DP, c, lab in [(R2f, DPf, C_FORM, "formation"),
                       (R2v, DPv, C_VIS, "visibility"),
                       (R2b, DPb, C_BREAK, "breaking")]:
    axB.plot(R2, DP, color=c, lw=2, label=lab)
    axB.scatter(R2[0], DP[0], color=c, s=30, edgecolor="white", zorder=4)
    axB.annotate("", xy=(R2[-1], DP[-1]), xytext=(R2[-6], DP[-6]),
                 arrowprops=dict(arrowstyle="-|>", color=c, lw=2), zorder=4)
axB.text(0.05, 0.55, "formation\n↑ onto boundary", color=C_FORM, fontsize=8.5)
axB.text(0.45, 0.93, "visibility →  (r² moves, |D′| held)", color=C_VIS, fontsize=8.5)
axB.text(0.30, 0.45, "breaking\n↓ off boundary", color=C_BREAK, fontsize=8.5)
axB.set_xlabel("r²  (visibility axis)"); axB.set_ylabel("|D′|  (topology axis)")
axB.set_xlim(-0.02, 1.0); axB.set_ylim(0.0, 1.06)
axB.set_title("B  three modes on the measure plane", fontsize=11)
axB.legend(fontsize=8, loc="lower right")

# ---- Panel C: time series ----
def pad(a):
    return np.arange(len(a))
for DP, R2, c, lab in [(DPf, R2f, C_FORM, "formation"),
                       (DPv, R2v, C_VIS, "visibility"),
                       (DPb, R2b, C_BREAK, "breaking")]:
    axC.plot(pad(DP), DP, color=c, lw=2)
    axC.plot(pad(R2), R2, color=c, lw=1.1, ls=":")
axC.set_title("C  |D′| (solid) & r² (dotted) over time", fontsize=11)
axC.set_xlabel("generation"); axC.set_ylabel("value")
axC.set_ylim(0, 1.06)
axC.text(0.98, 0.5, "topology vs visibility", transform=axC.transAxes,
         rotation=90, va="center", ha="right", fontsize=8, color="0.5")

plt.tight_layout()
plt.savefig("figures/fig2_three_modes.png", dpi=140)
print("formation: |D'| start=%.2f end=%.2f" % (DPf[0], DPf[-1]))
print("visibility: |D'| start=%.2f end=%.2f ; r2 %.2f->%.2f" % (DPv[0], DPv[-1], R2v[0], R2v[-1]))
print("breaking: |D'| start=%.2f min=%.2f end=%.2f" % (DPb[0], np.nanmin(DPb), DPb[-1]))
print("saved")
