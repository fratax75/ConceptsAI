"""The interpolation of least oscillation reaches the law of the samples (SI, "The law of the samples", paragraph
"The interpolation of least oscillation").

One dimension, a periodic box of length L = 1, a target of the Matern family of smoothness nu and correlation length ell,
drawn as a Gaussian field with the spectrum S(k) ~ (2 nu/ell^2 + k^2)^-(nu + 1/2), normalised to unit variance, on the
modes k_j = 2 pi j, |j| <= J. The fixed points are the B points of a grid of spacing h = 1/B. On the grid the mode j and
its aliases j + B l take the same values, so the fixed points fix the aliased sums s_q = sum_l F_{q + B l}, one for each
mode q of the cell of Nyquist, B numbers. Among the functions with these sums, the one of least energy of its derivatives
of order m, E_m = sum_j |k_j|^{2m} |P_j|^2, gives each alias the share |k_j|^{-2m} / sum_l |k_{q+Bl}|^{-2m} of the sum.
Its error is eps = sum_j |P_j - F_j|^2 (mean square over the box, by Parseval), and the tail is T = sum over the modes
beyond the cell of |F_j|^2. The script reports eps/T, the exponent of eps against B (the law says 2 nu in one dimension),
and the same for the band-limited interpolant (m -> infinity: all of the sum on the lowest alias), whose expected error
is 2T (the tail folded into the cell, and the tail left out).

Run: python3 check_least_oscillation.py > check_least_oscillation_results.txt
"""
import numpy as np

rng = np.random.default_rng(0)
J = 2 ** 13                      # modes |j| <= J
j = np.arange(-J, J + 1)
k = 2 * np.pi * j
ell = 0.02

def target(nu):
    """A real Gaussian field of the Matern family, unit variance, as its Fourier coefficients on the modes j."""
    S = (2 * nu / ell ** 2 + k ** 2) ** (-(nu + 0.5))
    S /= S.sum()
    a = rng.normal(size=k.size) + 1j * rng.normal(size=k.size)
    F = np.sqrt(S / 2) * a
    F = (F + np.conj(F[::-1])) / np.sqrt(2)      # Hermitian: a real field
    F[J] = np.sqrt(S[J]) * rng.normal()           # the constant mode is real
    return F, S

def least_oscillation(F, B, m):
    """The interpolant of least energy of its derivatives of order m through the B grid points: its Fourier coefficients."""
    q = (j + B // 2) % B - B // 2                  # the mode of the cell that j aliases to, -B/2 <= q < B/2
    s = np.zeros(B, dtype=complex)
    np.add.at(s, q + B // 2, F)                     # the aliased sums, fixed by the grid values
    if np.isinf(m):
        # the band-limited interpolant: the lowest |k| among the aliases of q takes all of the sum
        order = np.lexsort((np.abs(j), q))                     # by q, then by |j|
        first = np.ones(j.size, dtype=bool)
        first[1:] = q[order][1:] != q[order][:-1]
        w = np.zeros(j.size)
        w[order[first]] = 1.0
        W = np.ones(B)
    else:
        with np.errstate(divide="ignore"):
            w = np.where(k == 0, np.inf, np.abs(k) ** (-2.0 * m))
        W = np.zeros(B)
        np.add.at(W, q + B // 2, np.where(np.isinf(w), 0, w))
        # the constant mode: all of its sum to itself
        W[B // 2] = 1.0
        w = np.where(np.isinf(w), 1.0, w)
        w = np.where((q == 0) & (j != 0), 0.0, w)
    return s[q + B // 2] * w / W[q + B // 2]

def run(nu, m, Bs, ntrials=20):
    rows = []
    for B in Bs:
        e, t = [], []
        for _ in range(ntrials):
            F, S = target(nu)
            P = least_oscillation(F, B, m)
            inside = (j >= -B // 2) & (j < B // 2)
            eps = np.sum(np.abs(P - F) ** 2)
            T = np.sum(np.abs(F[~inside]) ** 2)
            e.append(eps); t.append(T)
        rows.append((B, np.mean(e), np.mean(t)))
    return rows

Bs = [16, 32, 64, 128, 256, 512]
for nu in (1.5, 2.5):
    for m in (1, 2, 4, np.inf):
        rows = run(nu, m, Bs)
        logB = np.log([r[0] for r in rows]); loge = np.log([r[1] for r in rows]); logt = np.log([r[2] for r in rows])
        slope_e = np.polyfit(logB[2:], loge[2:], 1)[0]
        slope_t = np.polyfit(logB[2:], logt[2:], 1)[0]
        print(f"nu = {nu}, m = {m}: the law says the exponent 2 nu = {2 * nu}")
        print("   B      error eps      tail T     eps/T")
        for B, e, t in rows:
            print(f"{B:5d}   {e:.3e}   {t:.3e}   {e / t:6.3f}")
        print(f"   exponent of eps against B (B >= 64): {-slope_e:.2f};  of the tail: {-slope_t:.2f}")
        print()
