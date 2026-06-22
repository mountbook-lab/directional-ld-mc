"""
Shared two-locus, four-haplotype Wright-Fisher engine on the Fisher haplotype
simplex.  This is the common core behind the three "carrier-set topology" mode
scripts (mode1_formation.py, mode2_visibility.py, mode3_breaking.py) and the
hero-figure generator (fig2_three_modes.py).

State vector convention (rows sum to 1, last axis length 4):
    x = [x_AB, x_Ab, x_aB, x_ab]

One generation updates in the order
    selection -> recombination -> mutation -> admixture -> multinomial drift
(any component is skipped when its parameter is 0, so each mode activates only
the knobs it needs).  Defaults: 2N = 4000 (N = 2000 diploid).

The drift step (`vec_multinomial`) is the single stochastic operation; the mode
scripts pass in their own seeded `numpy.random.Generator`, so importing this
module does not change any random stream relative to the original self-contained
scripts.
"""
import numpy as np

TWO_N_DEFAULT = 4000


# ---------------------------------------------------------------- drift core --
def vec_multinomial(n, P, rng):
    """Vectorized multinomial draw via conditional binomials.

    P: (R, 4) array, rows sum to 1.  Returns integer counts (R, 4) summing to n.
    Draws are made with `rng` in column order 0,1,2 (column 3 is the remainder),
    identical to the per-script implementations this replaces.
    """
    P = np.asarray(P, float)
    R_ = P.shape[0]
    counts = np.zeros((R_, 4), dtype=np.int64)
    remaining = np.full(R_, n, dtype=np.int64)
    p_rem = np.ones(R_)
    for k in range(3):
        pk = np.clip(P[:, k] / np.clip(p_rem, 1e-12, None), 0.0, 1.0)
        ck = rng.binomial(remaining, pk)
        counts[:, k] = ck
        remaining -= ck
        p_rem -= P[:, k]
    counts[:, 3] = remaining
    return counts


# ----------------------------------------------------- deterministic forces --
def select_AB(X, s_AB):
    """Multiplicative directional selection on the AB thread (w_AB = 1 + s)."""
    if s_AB == 0.0:
        return X
    X = X * np.array([1 + s_AB, 1.0, 1.0, 1.0])
    return X / X.sum(-1, keepdims=True)


def recombine(X, r):
    """Move mass +/- r*D between coupling (AB, ab) and repulsion (Ab, aB)."""
    X = X.copy()
    D = X[..., 0] * X[..., 3] - X[..., 1] * X[..., 2]
    X[..., 0] -= r * D
    X[..., 3] -= r * D
    X[..., 1] += r * D
    X[..., 2] += r * D
    np.clip(X, 0.0, None, out=X)
    return X / X.sum(-1, keepdims=True)


def mutate(X, mu):
    """Per-locus symmetric mutation at rate mu (regenerates absent classes)."""
    if mu <= 0.0:
        return X
    M = np.array([[1 - mu, mu], [mu, 1 - mu]])
    Xm = X.reshape(-1, 2, 2)
    Xm = np.einsum("ia,rij,jb->rab", M, Xm, M)
    X = Xm.reshape(X.shape)
    return X / X.sum(-1, keepdims=True)


def admix_aB(X, m_aB):
    """Replace a fraction m_aB of the population by aB migrants."""
    if m_aB <= 0.0:
        return X
    X = (1 - m_aB) * X
    X[..., 2] += m_aB
    return X / X.sum(-1, keepdims=True)


def wf_step(X, twoN, rng, r=0.0, mu=0.0, s_AB=0.0, m_aB=0.0):
    """One canonical generation: selection -> recombination -> mutation ->
    admixture -> multinomial drift.  Returns post-drift frequencies (R, 4)."""
    X = select_AB(X, s_AB)
    X = recombine(X, r)
    X = mutate(X, mu)
    X = admix_aB(X, m_aB)
    return vec_multinomial(twoN, X, rng) / twoN


# ------------------------------------------------------------- observables --
def observables(X, eps):
    """Return a dict of standard LD quantities for a (R, 4) frequency array.

    Keys: pA, pB, D, signed_r, r2, Dp(|D'|), PBA=P(B|A), PAB=P(A|B), M, C,
    seg (A still segregating), strict (STRICT A in B, i.e. x_Ab absent).
    """
    AB, Ab, aB, ab = X[..., 0], X[..., 1], X[..., 2], X[..., 3]
    pA, pB = AB + Ab, AB + aB
    qA, qB = 1 - pA, 1 - pB
    D = AB - pA * pB
    den = np.sqrt(np.clip(pA * qA * pB * qB, 1e-12, None))
    signed_r = D / den
    Dmax = np.where(D >= 0, np.minimum(pA * qB, qA * pB),
                    np.minimum(pA * pB, qA * qB))
    Dp = np.where(Dmax > 1e-12, np.abs(D) / Dmax, np.nan)
    PBA = np.where(pA > eps, AB / np.clip(pA, 1e-12, None), np.nan)
    PAB = np.where(pB > eps, AB / np.clip(pB, 1e-12, None), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        C = D * (1.0 / np.clip(pB, 1e-12, None) - 1.0 / np.clip(pA, 1e-12, None))
    return dict(pA=pA, pB=pB, D=D, signed_r=signed_r, r2=signed_r ** 2,
                Dp=Dp, PBA=PBA, PAB=PAB, M=pA - pB, C=C,
                seg=(pA > eps) & (pA < 1 - eps),
                strict=(Ab < eps) & (AB > eps))


def carrier_class(X, eps):
    """Pre-registered carrier-set class from the present/absent pattern.

    A-carriers = {AB, Ab}; B-carriers = {AB, aB}.  Inclusion holds when the
    'one-without-the-other' class is absent (frequency < eps).
    Returns an array of strings per row.
    """
    AB, Ab, aB, ab = X[..., 0], X[..., 1], X[..., 2], X[..., 3]
    out = np.empty(X.shape[0], dtype=object)
    AB0, Ab0, aB0 = AB < eps, Ab < eps, aB < eps
    out[:] = "PARTIAL"
    out[AB0] = "DISJOINT"
    out[Ab0 & aB0] = "IDENTICAL"
    out[Ab0 & ~aB0] = "STRICT_A_in_B"
    out[aB0 & ~Ab0] = "STRICT_B_in_A"
    return out
