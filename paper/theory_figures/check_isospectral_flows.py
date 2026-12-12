"""
check_isospectral_flows.py -- the equation of motion of the invariants, equation check section 7, 2026-12-03.

Leading term L = D d^2/ds^2 + ell (one frame parameter), q = ell/D. Periodic grid, spectral derivatives, dense matrices.
(1) WHICH TRANSFORMATIONS KEEP THE FORM. L(a) = e^{aM} L e^{-aM} has the eigenvalues of L for any M. It is again "step + record", D d^2 + (a function of s), only for some M:
    off-diagonal part of L(a) - D d^2 for M = p (shift), M = s p + p s (dilation), M = p^3 (third order, fixed), M = B = 4p^3 + 6 q p + 3 q' (third order built from the record: KdV).
    For B, the flow is infinitesimal (B depends on the record): the check is that [B, L] is a multiplication, and equals D (q''' + 6 q q').
(2) RECORDS WITH THE SAME INVARIANTS. Reflectionless records with two structures, kappa_1 = 1, kappa_2 = 0.6, at positions x_1, x_2:
    ell = 2 D d^2/ds^2 ln det(1 + A), A_mn = c_m c_n e^{-(kappa_m + kappa_n)s}/(kappa_m + kappa_n), c_n^2 = 2 kappa_n e^{2 kappa_n x_n}.
    Eigenvalues D kappa_n^2 whatever x_1, x_2, the two structures overlapping or not; the same for two Gaussian bumps (not reflectionless) depends on the separation.
(3) HELLMANN-FEYNMAN: the evidence is flat along these directions, int psi_n^2 d ell/d x_i = 0, while the posterior psi_0^2 moves.
(4) THE KdV FLOW MOVES THE STRUCTURES AT DIFFERENT SPEEDS: q''' + 6 q q' = sum_n c_n dq/dx_n, fit; expected |c_n| = 4 kappa_n^2.
(5) TRACE IDENTITY: ell = 4 D sum_n kappa_n psi_n^2 (normalised eigenfunctions): the record of the reflectionless case is the sum of the posteriors of its structures.
(6) THE EXACT OPERATOR: S_eps = e^{eps ell/2} e^{eps D d^2} e^{eps ell/2}, ln(eigenvalues)/eps against separation, eps = 1, 0.3, 0.1: the invariance holds in the limit of small samples.
Usage: python3 check_isospectral_flows.py
"""
import numpy as np
from scipy.linalg import expm, eigh
from scipy.sparse.linalg import LinearOperator, eigsh
out = []
D = 1.0; k1, k2 = 1.0, 0.6

def grid(N, Lbox):
    s = np.linspace(-Lbox / 2, Lbox / 2, N, endpoint=False); k = 2 * np.pi * np.fft.fftfreq(N, d=Lbox / N); return s, k
def dmat(N, Lbox, order):
    s, k = grid(N, Lbox); F = np.fft.fft(np.eye(N), axis=0); return np.real(np.fft.ifft(((1j * k) ** order)[:, None] * F, axis=0))
def reflectionless(s, xs, ks, D):
    ks = np.array(ks); xs = np.array(xs); c = np.sqrt(2 * ks * np.exp(2 * ks * xs)); N = len(ks)
    # tau = det(1 + A) as a sum of exponentials, derivatives exact
    from itertools import combinations
    tau = np.zeros_like(s); t1 = np.zeros_like(s); t2 = np.zeros_like(s)
    for r in range(N + 1):
        for sub in combinations(range(N), r):
            if r == 0: coef, rate = 1.0, 0.0
            else:
                sub = list(sub); Am = np.array([[c[m] * c[n] / (ks[m] + ks[n]) for n in sub] for m in sub]); coef = np.linalg.det(Am); rate = 2 * ks[sub].sum()
            e = coef * np.exp(-rate * s); tau += e; t1 += -rate * e; t2 += rate ** 2 * e
    return 2 * D * (t2 / tau - (t1 / tau) ** 2)

# (1) which transformations keep the form.
# (1a) any conjugation keeps the eigenvalues (small dense grid, odd number of points so that the odd derivatives are exactly antisymmetric).
N, Lbox = 255, 40.0; s, _ = grid(N, Lbox); P = dmat(N, Lbox, 1); P2 = dmat(N, Lbox, 2); P3 = dmat(N, Lbox, 3)
ell = reflectionless(s, [-3.0, 3.0], [k1, k2], D); q = ell / D; L = D * P2 + np.diag(ell); ev0 = np.sort(np.linalg.eigvalsh(L))[-2:]
Ms = (("shift, M = p", P), ("dilation, M = s p + p s", np.diag(s) @ P + P @ np.diag(s)), ("third order with constant coefficient, M = p^3", P3),
      ("third order built from the record (KdV), M = B = 4p^3 + 3(q p + p q)", 4 * P3 + 3 * (np.diag(q) @ P + P @ np.diag(q))))
for name, M in Ms:
    La = expm(0.02 * M) @ L @ expm(-0.02 * M); eva = np.sort(np.linalg.eigvals(La).real)[-2:]
    out.append(f"(1a) {name}: antisymmetric to {np.abs(M + M.T).max():.0e}; carried by a = 0.02, the two largest eigenvalues {ev0.round(8)} -> {eva.round(8)}")
# (1b) is [M, L] a multiplication, so that L(a) stays "step + record"? Applied to two test functions on a fine grid: a multiplication gives the same ([M,L] f)/f for both.
N, Lbox = 4095, 60.0; s, kk = grid(N, Lbox)
d = lambda f, o: np.real(np.fft.ifft((1j * kk) ** o * np.fft.fft(f)))
ell = reflectionless(s, [-3.0, 3.0], [k1, k2], D); q = ell / D
Lf = lambda f: D * d(f, 2) + ell * f
ops = (("shift, M = p", lambda f: d(f, 1)), ("dilation, M = s p + p s", lambda f: s * d(f, 1) + d(s * f, 1)), ("third order with constant coefficient, M = p^3", lambda f: d(f, 3)),
       ("KdV, M = B = 4p^3 + 3(q p + p q)", lambda f: 4 * d(f, 3) + 3 * (q * d(f, 1) + d(q * f, 1))))
f1 = np.exp(-s ** 2 / 50); f2 = np.exp(-s ** 2 / 50) * (1 + 0.5 * np.sin(1.3 * s)); core = np.abs(s) < 8
for name, M in ops:
    r1 = (M(Lf(f1)) - Lf(M(f1))) / f1; r2 = (M(Lf(f2)) - Lf(M(f2))) / f2; scale = np.abs(r1[core]).max()
    line = f"(1b) {name}: ([M,L]f)/f for two test functions differs by {np.abs(r1 - r2)[core].max() / scale:.1e} (relative)"
    if "shift" in name: line += f"; against ell': {np.abs(r1 - d(ell, 1))[core].max():.1e}"
    if "KdV" in name: line += f"; against D (q''' + 6 q q'), the KdV equation for the record: {np.abs(r1 - D * (d(q, 3) + 6 * q * d(q, 1)))[core].max():.1e} (largest value {np.abs(r1[core]).max():.2f})"
    out.append(line)
# (2)-(5) records with the same invariants
N, Lbox = 1024, 80.0; s, kk = grid(N, Lbox); h = Lbox / N; P2big = dmat(N, Lbox, 2); Fm = np.fft.fft(np.eye(N), axis=0)
def top(ell, n=3):
    v, w = eigh(D * P2big + np.diag(ell)); return v[::-1][:n], w[:, ::-1][:, :n] / np.sqrt(h)
out.append(f"(2) reflectionless, kappa = ({k1}, {k2}), D = {D}: expected eigenvalues D kappa^2 = {D * k1 ** 2:.6f}, {D * k2 ** 2:.6f}")
gauss = lambda s, xs: 2.0 * np.exp(-0.5 * (s - xs[0]) ** 2) + 1.2 * np.exp(-0.5 * (s - xs[1]) ** 2)
for sep in (12.0, 4.0, 1.0, 0.0):
    xs = [-sep / 2, sep / 2]; ell = reflectionless(s, xs, [k1, k2], D); v, w = top(ell)
    eps = 1e-4; dl1 = (reflectionless(s, [xs[0] + eps, xs[1]], [k1, k2], D) - reflectionless(s, [xs[0] - eps, xs[1]], [k1, k2], D)) / (2 * eps)
    hf = [(w[:, n] ** 2 * dl1).sum() * h for n in range(2)]
    tr = 4 * D * (k1 * w[:, 0] ** 2 + k2 * w[:, 1] ** 2)
    p0 = w[:, 0] ** 2; c0 = (s * p0).sum() * h
    vg, wg = top(gauss(s, xs)); dg = (gauss(s, [xs[0] + eps, xs[1]]) - gauss(s, [xs[0] - eps, xs[1]])) / (2 * eps); hfg = (wg[:, 0] ** 2 * dg).sum() * h
    out.append(f"(2)(3)(5) separation {sep:4.1f}: reflectionless eigenvalues {v[0]:.6f}, {v[1]:.6f} (third {v[2]:.1e}, the edge); d lambda_n/d x_1 by Hellmann-Feynman {hf[0]:.1e}, {hf[1]:.1e}; "
               f"centre of psi_0^2 {c0:+.3f}; trace identity, largest |ell - 4D sum kappa_n psi_n^2| {np.abs(ell - tr).max():.1e} (ell up to {ell.max():.2f}) || two Gaussian bumps: eigenvalues {vg[0]:.5f}, {vg[1]:.5f}; d lambda_0/d x_1 {hfg:.1e}")
# (5b) the conserved quantities of KdV are functions of the invariants: int ell = 4 D sum kappa_n, int ell^2 = (16/3) D^2 sum kappa_n^3 (reflectionless)
for sep in (12.0, 0.0):
    ell = reflectionless(s, [-sep / 2, sep / 2], [k1, k2], D)
    out.append(f"(5b) separation {sep}: int ell = {ell.sum() * h:.6f} (4 D sum kappa = {4 * D * (k1 + k2):.6f}); int ell^2 = {(ell ** 2).sum() * h:.6f} ((16/3) D^2 sum kappa^3 = {16 / 3 * D ** 2 * (k1 ** 3 + k2 ** 3):.6f})")
# (4) the KdV flow moves the structures at different speeds
xs = [-2.0, 2.0]; ell = reflectionless(s, xs, [k1, k2], D); q = ell / D
dq = lambda f, o: np.real(np.fft.ifft((1j * kk) ** o * np.fft.fft(f)))
flow = dq(q, 3) + 6 * q * dq(q, 1); eps = 1e-4
g1 = (reflectionless(s, [xs[0] + eps, xs[1]], [k1, k2], D) - reflectionless(s, [xs[0] - eps, xs[1]], [k1, k2], D)) / (2 * eps * D)
g2 = (reflectionless(s, [xs[0], xs[1] + eps], [k1, k2], D) - reflectionless(s, [xs[0], xs[1] - eps], [k1, k2], D)) / (2 * eps * D)
cf, *_ = np.linalg.lstsq(np.stack([g1, g2], 1), flow, rcond=None); res = np.linalg.norm(np.stack([g1, g2], 1) @ cf - flow) / np.linalg.norm(flow)
sh, *_ = np.linalg.lstsq(np.stack([g1, g2], 1), -dq(q, 1), rcond=None)
out.append(f"(4) structures at -2, +2 (overlapping): KdV flow = {cf[0]:+.5f} d/dx_1 {cf[1]:+.5f} d/dx_2, residual {res:.1e}; 4 kappa_n^2 = {4 * k1 ** 2:.5f}, {4 * k2 ** 2:.5f}; "
           f"the shift for comparison: {sh[0]:+.5f}, {sh[1]:+.5f}")
# (6) the exact operator
out.append("(6) exact S_eps = e^{eps ell/2} e^{eps D d^2} e^{eps ell/2}, reflectionless record: ln(eigenvalues)/eps, at separations 12, 4, 1, 0")
for e in (1.0, 0.3, 0.1):
    row = []
    for sep in (12.0, 4.0, 1.0, 0.0):
        ell = reflectionless(s, [-sep / 2, sep / 2], [k1, k2], D); half = np.exp(e * ell / 2); prop = np.exp(-e * D * kk ** 2)
        K = np.real(np.fft.ifft(prop[:, None] * Fm, axis=0)); Sm = half[:, None] * K * half[None, :]
        v = eigh((Sm + Sm.T) / 2, eigvals_only=True)[::-1][:2]; row.append(np.log(v) / e)
    row = np.array(row)
    out.append(f"    eps = {e}: lambda_0 {', '.join(f'{x:.5f}' for x in row[:, 0])} (spread {np.ptp(row[:, 0]):.1e}); lambda_1 {', '.join(f'{x:.5f}' for x in row[:, 1])} (spread {np.ptp(row[:, 1]):.1e})")
open("check_isospectral_flows_results.txt", "w").write("\n".join(out)); print("\n".join(out))

# (7) the eigenfunctions of a reflectionless record in closed form (Kay-Moses): psi_n(s) = sum_m [(1 + A)^{-1}]_{nm} c_m e^{-kappa_m s}, normalised
out7 = []
ks = np.array([k1, k2])
for sep in (6.0, 0.0):
    xs = np.array([-sep / 2, sep / 2]); c = np.sqrt(2 * ks * np.exp(2 * ks * xs)); ell = reflectionless(s, xs, ks, D); v, w = top(ell, 2)
    E = c[None, :] * np.exp(-np.outer(s, ks))                                       # c_m e^{-kappa_m s}
    Am = (c[:, None] * c[None, :])[None, :, :] * np.exp(-np.add.outer(ks, ks)[None, :, :] * s[:, None, None]) / np.add.outer(ks, ks)[None, :, :]
    psi = np.linalg.solve(np.eye(2)[None, :, :] + Am, E[:, :, None])[:, :, 0]      # rows: s, columns: n
    res = []
    for m in range(2):
        a_ = psi[:, m]; b_ = w[:, m]; res.append((abs((a_ * b_).sum() * h) , (a_ ** 2).sum() * h))
    out7.append(f"(7) separation {sep}: closed-form psi_n against the numerical eigenfunctions: overlaps {res[0][0]:.8f}, {res[1][0]:.8f}; norms {res[0][1]:.8f}, {res[1][1]:.8f}")
open("check_isospectral_flows_results.txt", "a").write("\n" + "\n".join(out7)); print("\n".join(out7))
