"""
check_held_record_width.py -- a record that is held, equation check section 4, 2026-12-02.
(1) Near the best frame, ell = ell_max - kappa (s - s*)^2 / 2; in the limit where one sample changes the probability by little, L = D p^2 + ell is a harmonic oscillator and the
    posterior psi_0^2 has the variance sqrt(D / (2 kappa)), independent of the number of samples. Checked on a grid against the leading eigenfunction of L, and of the exact S.
(2) With D = 0 the same record repeated T times gives the posterior e^{T ell} / norm, of variance 1/(T kappa): it narrows without end.
(3) The same record repeated, the frame allowed to walk: the posterior of the middle sample of T samples, by forward and backward passes, against psi_0^2, for T = 10, 100, 1000.
Usage: python3 check_held_record_width.py
"""
import numpy as np
out = []; a = 0.02; s = np.arange(-6, 6, a); M = len(s); P2 = (np.eye(M, k=1) + np.eye(M, k=-1) - 2 * np.eye(M)) / a ** 2
def var(p): p = p / p.sum(); m = (p * s).sum(); return (p * (s - m) ** 2).sum()
for D, kappa in ((0.01, 1.0), (0.04, 1.0), (0.01, 4.0)):
    ell = -0.5 * kappa * s ** 2; v, w = np.linalg.eigh(D * P2 + np.diag(ell)); psi = w[:, -1]
    d = (s[:, None] - s[None, :]); K = np.exp(-d ** 2 / (4 * D)); K /= K.sum(0, keepdims=True); h = np.exp(ell / 2); vs, ws = np.linalg.eigh(h[:, None] * K * h[None, :]); psiS = ws[:, -1]
    out.append(f"(1) D = {D}, kappa = {kappa}: variance of psi_0^2 from L {var(psi ** 2):.4f}, from the exact S {var(psiS ** 2):.4f}, formula sqrt(D/2kappa) = {np.sqrt(D / (2 * kappa)):.4f}")
    rows = []
    for T in (10, 100, 1000):
        rows.append(f"T = {T}: D = 0 gives {var(np.exp(T * (ell - ell.max()))):.5f} (1/(T kappa) = {1 / (T * kappa):.5f}); the walk gives ")
        f = [np.ones(M) / M]
        for t in range(T): x = np.exp(ell) * (K @ f[-1]); f.append(x / x.sum())
        b = np.ones(M)
        for t in range(T, T // 2, -1): b = K.T @ (np.exp(ell) * b); b /= b.sum()
        rows[-1] += f"{var(f[T // 2] * b):.4f}"
    out.append("    (2)-(3) " + "; ".join(rows))
open("check_held_record_width_results.txt", "w").write("\n".join(out)); print("\n".join(out))
