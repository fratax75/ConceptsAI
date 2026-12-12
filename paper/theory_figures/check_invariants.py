"""
check_invariants.py -- the invariants of Eq. 27, equation check section 5, 2026-12-02.
The operator of a held record S = e^{ell/2} K e^{ell/2}, K the Gaussian step of variance 2D per frame coordinate; lambda_n = log of its eigenvalues.
(1) S(a) = e^{aM} S e^{-aM} for M a shift of the frame (ring): eigenvalues against those of S; the leading eigenfunction against psi_0 shifted.
    For M a dilation of the frame (not an isometry of the step): eigenvalues of the operator with the dilated record and the same D, against S; and with D dilated too.
(2) Two frame parameters, isotropic step (D1 = D2): a record and the same record rotated by 30 degrees: leading eigenvalues. Anisotropic step (D1 = 4 D2): the same.
(3) A record that moves at a constant speed v per sample (a held shape that travels): the evidence per sample against lambda_0 - v^2/(4D); exact on a line for a Gaussian step.
(4) How lambda_0 grows with the strength of the record, ell = gamma z: convex; slope = the average of z over psi_0^2 (Eq. 26); weak record on a line, lambda_0 ~ (gamma Z)^2/(4D),
    Z = integral of z; strong record, lambda_0 ~ gamma z_max - sqrt(D gamma |z''| / 2) (the zero-point of a harmonic well).
(5) Weak records in two and three frame parameters: in 2-D lambda_0 falls as exp(-c/gamma) (a bound state at any strength, exponentially weak); in 3-D (radial, s-wave)
    there is a threshold strength below which no bound state exists.
(6) Along the stream: (1/t) ln p(z_{1:t}) against lambda_0, and the approach as e^{-(lambda_0 - lambda_1) t}.
Usage: python3 check_invariants.py
"""
import numpy as np
out = []
def gauss_K(x, D):                                                   # columns normalised: K[s', s] = p_xi(s' - s) on a grid x (line, no wrap)
    d = x[:, None] - x[None, :]; K = np.exp(-d ** 2 / (4 * D)); return K / (np.sqrt(4 * np.pi * D) / (x[1] - x[0]))
def lam_S(ell, K):
    h = np.exp(ell / 2); v = np.linalg.eigvalsh(h[:, None] * K * h[None, :]); return np.log(np.sort(v)[::-1])
# (1) shift on a ring, and dilation
M = 120; xr = np.arange(M); dr = (xr[:, None] - xr[None, :] + M // 2) % M - M // 2; Kr = np.exp(-dr ** 2 / (4 * 4.0)); Kr /= Kr.sum(0, keepdims=True)
z = 2 * np.exp(-0.5 * ((xr - 40) / 5) ** 2) + 1.2 * np.exp(-0.5 * ((xr - 80) / 3) ** 2); ell = 0.4 * z
l0 = lam_S(ell, Kr); l1 = lam_S(np.roll(ell, 17), Kr)
h = np.exp(ell / 2); w = np.linalg.eigh(h[:, None] * Kr * h[None, :])[1][:, -1]; h1 = np.exp(np.roll(ell, 17) / 2); w1 = np.linalg.eigh(h1[:, None] * Kr * h1[None, :])[1][:, -1]
out.append(f"(1) shift by 17 frames: largest difference of the first five lambda {np.max(np.abs(l0[:5] - l1[:5])):.1e}; psi_0 of the shifted record against psi_0 shifted {np.max(np.abs(np.abs(w1) - np.roll(np.abs(w), 17))):.1e}")
x = np.linspace(-30, 30, 601); zl = 2 * np.exp(-0.5 * (x / 2.0) ** 2); D = 0.5
a0 = lam_S(0.5 * zl, gauss_K(x, D))[0]; zd = 2 * np.exp(-0.5 * (x / 3.0) ** 2)                    # dilated by 1.5
a1 = lam_S(0.5 * zd, gauss_K(x, D))[0]; a2 = lam_S(0.5 * zd, gauss_K(x, D * 1.5 ** 2))[0]
out.append(f"(1) dilation by 1.5 (not an isometry of the step): lambda_0 {a0:.5f} for the record, {a1:.5f} for the dilated record with the same D, {a2:.5f} with D dilated too")
# (2) rotations in two frame parameters
g = np.linspace(-8, 8, 41); X, Y = np.meshgrid(g, g, indexing='ij'); P = np.stack([X.ravel(), Y.ravel()], 1)
def rec2(theta):
    c, s = np.cos(theta), np.sin(theta); u = c * P[:, 0] + s * P[:, 1]; v = -s * P[:, 0] + c * P[:, 1]
    return 0.6 * (2.5 * np.exp(-0.5 * ((u - 2) ** 2 / 4 + v ** 2 / 0.8)))
def K2(D1, D2):
    dx = P[:, None, 0] - P[None, :, 0]; dy = P[:, None, 1] - P[None, :, 1]; K = np.exp(-dx ** 2 / (4 * D1) - dy ** 2 / (4 * D2)); return K / K.sum(0, keepdims=True).mean()
for D1, D2, tag in ((0.3, 0.3, "isotropic step"), (1.2, 0.3, "anisotropic step, D1 = 4 D2")):
    Kk = K2(D1, D2); la = lam_S(rec2(0.0), Kk)[0]; lb = lam_S(rec2(np.pi / 6), Kk)[0]
    out.append(f"(2) {tag}: lambda_0 of a record {la:.5f}, of the record rotated by 30 degrees {lb:.5f}")
# (3) a record moving at speed v per sample: comoving operator e^{ell} K_v, K_v the step with mean -v
x = np.linspace(-40, 40, 801); dx = x[1] - x[0]; D = 1.0; ell = 1.0 * np.exp(-0.5 * (x / 2.0) ** 2); lam_still = lam_S(ell, gauss_K(x, D))[0]
for v in (0.5, 1.0, 1.5):
    d = x[:, None] - x[None, :] + v; Kv = np.exp(-d ** 2 / (4 * D)) / (np.sqrt(4 * np.pi * D) / dx)
    lv = np.log(np.max(np.real(np.linalg.eigvals(np.exp(ell)[:, None] * Kv))))
    out.append(f"(3) speed {v}: evidence per sample {lv:.5f}; lambda_0 - v^2/4D = {lam_still - v ** 2 / (4 * D):.5f}")
# (4) growth with the strength: the exact S on a line, and its leading term L = D p^2 + ell with absorbing ends far away (tridiagonal)
from scipy.linalg import eigh_tridiagonal
import scipy.sparse as sp, scipy.sparse.linalg as spl
def lam_L1(ell, dx, D):                                              # top eigenvalue of D d^2/dx^2 + ell, absorbing ends
    n = len(ell); return eigh_tridiagonal(-2 * D / dx ** 2 + ell, np.full(n - 1, D / dx ** 2), select='i', select_range=(n - 1, n - 1))[0][0]
x = np.linspace(-60, 60, 1201); D = 1.0; z = np.exp(-0.5 * (x / 2.0) ** 2); Z = z.sum() * (x[1] - x[0]); K = gauss_K(x, D)
xb = np.linspace(-800, 800, 32001); zb = np.exp(-0.5 * (xb / 2.0) ** 2)
for gm in (0.02, 0.05, 0.1, 1.0, 2.0, 10.0):
    out.append(f"(4) gamma = {gm}: lambda_0 of S {lam_S(gm * z, K)[0]:.5f}, of L {lam_L1(gm * zb, xb[1] - xb[0], D):.5f}; weak-record formula (gamma Z)^2/4D = {(gm * Z) ** 2 / (4 * D):.5f}; "
               f"strong-record formula gamma - sqrt(D gamma/8) = {gm - np.sqrt(D * gm / 8):.5f}")
gg = np.linspace(0.2, 3, 15); ll = np.array([lam_S(gm * z, K)[0] for gm in gg]); sec = np.diff(ll, 2)
h_ = np.exp(1.0 * z / 2); w = np.linalg.eigh(h_[:, None] * K * h_[None, :])[1][:, -1]; slope_hf = (w ** 2 * z).sum()
fd = (lam_S(1.0001 * z, K)[0] - lam_S(0.9999 * z, K)[0]) / 0.0002
out.append(f"(4) convex in gamma: smallest second difference {sec.min():.2e} (> 0); slope at gamma = 1: finite difference {fd:.6f}, average of z over psi_0^2 {slope_hf:.6f}")
# (5) two and three frame parameters, weak records, the leading term L with absorbing ends far away
n2 = 301; r2 = np.linspace(-75, 75, n2); h2 = r2[1] - r2[0]
L1 = sp.diags([np.full(n2 - 1, 1.0), np.full(n2, -2.0), np.full(n2 - 1, 1.0)], [-1, 0, 1]) / h2 ** 2; I = sp.identity(n2)
Lap2 = sp.kron(L1, I) + sp.kron(I, L1); X2, Y2 = np.meshgrid(r2, r2, indexing='ij'); z2 = np.exp(-0.5 * (X2 ** 2 + Y2 ** 2) / 4.0).ravel()
rows = []
for gm in (0.15, 0.2, 0.3, 0.5):
    e0 = spl.eigsh(1.0 * Lap2 + sp.diags(gm * z2), k=1, which='LA')[0][0]; rows.append((gm, e0))
    out.append(f"(5) two frame parameters, gamma = {gm}: lambda_0 = {e0:.3e}; ln lambda_0 = {np.log(e0) if e0 > 0 else float('nan'):.3f}; 1/gamma = {1 / gm:.2f}")
g_ = np.array([r[0] for r in rows if r[1] > 0]); e_ = np.array([r[1] for r in rows if r[1] > 0])
out.append(f"(5) two frame parameters: slope of ln lambda_0 against 1/gamma {np.polyfit(1 / g_, np.log(e_), 1)[0]:.3f} (weak-binding theory, -4 pi D / (gamma Z_2) with Z_2 = 8 pi: -0.5)")
rr = np.linspace(0.02, 400, 20000); drr = rr[1] - rr[0]; z3 = np.exp(-0.5 * rr ** 2 / 4.0)                    # radial, u = r psi, u(0) = 0, absorbing far end
for gm in (0.2, 0.3, 0.35, 0.4, 0.6):
    n = len(rr); e0 = eigh_tridiagonal(-2 / drr ** 2 + gm * z3, np.full(n - 1, 1 / drr ** 2), select='i', select_range=(n - 1, n - 1))[0][0]
    out.append(f"(5) three frame parameters (radial), gamma = {gm}: lambda_0 = {e0:.2e}" + ("  -> no bound state (edge of the continuum, ~0-)" if e0 < 1e-5 else "  -> bound"))
# (5b) the weak limits approached: one frame parameter, a long line; two, a larger plane
xb = np.linspace(-3000, 3000, 120001); dxb = xb[1] - xb[0]; zb = np.exp(-0.5 * (xb / 2.0) ** 2); Zb = zb.sum() * dxb
for gm in (0.005, 0.01, 0.02, 0.05):
    e = lam_L1(gm * zb, dxb, 1.0); out.append(f"(5b) one frame parameter, gamma = {gm}: lambda_0 of L / ((gamma Z)^2/4D) = {e / ((gm * Zb) ** 2 / 4):.3f}")
n2 = 401; r2 = np.linspace(-150, 150, n2); h2 = r2[1] - r2[0]
L1 = sp.diags([np.full(n2 - 1, 1.0), np.full(n2, -2.0), np.full(n2 - 1, 1.0)], [-1, 0, 1]) / h2 ** 2; I = sp.identity(n2)
Lap2 = sp.kron(L1, I) + sp.kron(I, L1); X2, Y2 = np.meshgrid(r2, r2, indexing='ij'); z2 = np.exp(-0.5 * (X2 ** 2 + Y2 ** 2) / 4.0).ravel()
res = [(gm, spl.eigsh(Lap2 + sp.diags(gm * z2), k=1, which='LA')[0][0]) for gm in (0.1, 0.12, 0.15, 0.2)]
sl = [(np.log(res[i + 1][1]) - np.log(res[i][1])) / (1 / res[i + 1][0] - 1 / res[i][0]) for i in range(len(res) - 1)]
out.append("(5b) two frame parameters: local slopes of ln lambda_0 against 1/gamma, from gamma = 0.2 down to 0.1: " + ", ".join(f"{x:.3f}" for x in sl[::-1]) + " (theory -0.5)")
# (6) along the stream
x = np.linspace(-20, 20, 401); K = gauss_K(x, 1.0); ell = 1.0 * np.exp(-0.5 * (x / 2.0) ** 2); lam = lam_S(ell, K)
p = np.ones(len(x)) / len(x); L = 0.0; rows = []
for t in range(1, 201):
    p = np.exp(ell) * (K @ p); n = p.sum(); L += np.log(n); p /= n
    if t in (10, 50, 200): rows.append(f"t = {t}: (1/t) ln p(z_1:t) = {L / t:.5f}, last increment {np.log(n):.6f}")
out.append(f"(6) lambda_0 = {lam[0]:.6f}, lambda_1 = {lam[1]:.6f}; " + "; ".join(rows))
open("check_invariants_results.txt", "w").write("\n".join(out)); print("\n".join(out))
