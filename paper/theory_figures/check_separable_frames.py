"""
check_separable_frames.py -- several frame parameters, independent coordinates and mean field; equation check section 7 (continued), 2026-12-03.

(A) SEPARABLE RECORD, EXACT. With the step diagonal (always possible: the principal axes of D) and a record that is a sum, ell = ell_x(x) + ell_y(y), the exact
    S = e^{ell/2} e^{D p^2} e^{ell/2} is the product S_x (x) S_y: its eigenvalues are the products, its eigenfunctions the products. Checked on a small grid with the exact operator.
(B) ONE STRUCTURE, NOT SEPARABLE. L = D (p_x^2 + p_y^2) + ell, a structure in two frame parameters, against: the harmonic approximation in its normal modes,
    and the mean field (Hartree): the best product f(u) g(v), each the leading eigenfunction of a one-parameter problem with the record averaged over the other,
    in the original axes and in the normal axes. The mean field gives a lower bound on lambda_0 (Rayleigh). Records: a tilted Gaussian bump, a curved (banana) structure.
(C) TWO STRUCTURES IN TWO FRAME PARAMETERS. Eigenvalues against the distance between them, and their change when one structure moves sideways by a little:
    the frames of the two structures are independent up to a coupling that falls exponentially with the distance (no exact flat directions in two frame parameters).
(D) ONE PARAMETER, THE ANALYTIC GUESS. A Gaussian bump fitted by the Poschl-Teller well D nu(nu+1) kappa^2 / cosh^2(kappa s), matching height and curvature
    (reflectionless when nu is an integer): lambda_0 = D kappa^2 nu^2 and psi_0 ~ cosh^{-nu}(kappa s), against the exact.
Usage: python3 check_separable_frames.py
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import expm, eigh
out = []

def lap1(n, h):
    return sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1]) / h ** 2
def top2d(ell2, D, h, k=2):
    n = ell2.shape[0]; I = sp.identity(n); L1 = lap1(n, h)
    L = D * (sp.kron(L1, I) + sp.kron(I, L1)) + sp.diags(ell2.ravel())
    v, w = eigsh(L.tocsc(), k=k, sigma=ell2.max() + 0.5, which="LM"); i = np.argsort(v)[::-1]
    return v[i], w[:, i]
def top1d(ell1, D, h):
    n = len(ell1); v, w = eigh((D * lap1(n, h) + sp.diags(ell1)).toarray()); return v[-1], w[:, -1] / np.sqrt(h)

# (A) separable record, exact operator
n, h, D = 41, 0.4, 0.3; x = (np.arange(n) - n // 2) * h
lx = 1.5 * np.exp(-0.5 * (x / 1.2) ** 2); ly = 1.0 * np.exp(-0.5 * ((x - 1) / 0.8) ** 2) + 0.6 * np.exp(-0.5 * ((x + 3) / 0.8) ** 2)
K = expm(D * lap1(n, h).toarray())
Sx = np.diag(np.exp(lx / 2)) @ K @ np.diag(np.exp(lx / 2)); Sy = np.diag(np.exp(ly / 2)) @ K @ np.diag(np.exp(ly / 2))
ell2 = (lx[:, None] + ly[None, :]).ravel(); K2 = np.kron(K, K); S2 = np.diag(np.exp(ell2 / 2)) @ K2 @ np.diag(np.exp(ell2 / 2))
e2 = np.sort(np.linalg.eigvalsh(S2))[::-1][:4]; ex = np.sort(np.linalg.eigvalsh(Sx))[::-1]; ey = np.sort(np.linalg.eigvalsh(Sy))[::-1]
prods = np.sort(np.outer(ex[:3], ey[:3]).ravel())[::-1][:4]
out.append(f"(A) separable record, exact S on a 41 x 41 grid: four largest eigenvalues {e2.round(8)}; products of the one-parameter ones {prods.round(8)}; largest difference {np.abs(e2 - prods).max():.1e}")

# (B) one structure, not separable
n, Lb, D = 161, 20.0, 0.5; h = Lb / (n - 1); g = (np.arange(n) - n // 2) * h; X, Y = np.meshgrid(g, g, indexing="ij")
def hartree(ell2, D, h, iters=60):
    gy = np.exp(-g ** 2); gy /= np.sqrt((gy ** 2).sum() * h)
    for _ in range(iters):
        lf, f = top1d((ell2 * gy[None, :] ** 2).sum(1) * h, D, h); f *= np.sign(f.sum())
        lg, gy = top1d((ell2 * f[:, None] ** 2).sum(0) * h, D, h); gy *= np.sign(gy.sum())
    Psi = np.outer(f, gy); n_ = len(f); I = sp.identity(n_); L1 = lap1(n_, h)
    LP = (D * (sp.kron(L1, I) + sp.kron(I, L1)) @ Psi.ravel()).reshape(Psi.shape) + ell2 * Psi
    return (Psi * LP).sum() * h ** 2 / ((Psi ** 2).sum() * h ** 2), Psi
th = np.deg2rad(35); A = 2.0; s1, s2 = 1.0, 2.5
for name, rec in (("tilted Gaussian bump (widths 1, 2.5, axes at 35 degrees)", lambda u, v: A * np.exp(-0.5 * (u ** 2 / s1 ** 2 + v ** 2 / s2 ** 2))),
                  ("curved structure (banana)", lambda u, v: A * np.exp(-0.5 * ((v - 0.35 * u ** 2) ** 2 / 0.6 ** 2 + u ** 2 / 2.5 ** 2)))):
    U = np.cos(th) * X + np.sin(th) * Y; V = -np.sin(th) * X + np.cos(th) * Y
    ell_xy = rec(U, V); ell_uv = rec(X, Y)          # the same record, in the original axes and in its own axes
    lam, w = top2d(ell_xy, D, h); psi0 = w[:, 0].reshape(n, n) / h; psi0 *= np.sign(psi0.sum())
    mf_xy, P_xy = hartree(ell_xy, D, h); mf_uv, P_uv = hartree(ell_uv, D, h)
    lam_uv, w_uv = top2d(ell_uv, D, h); psi_uv = w_uv[:, 0].reshape(n, n) / h; psi_uv *= np.sign(psi_uv.sum())
    ov = lambda P, Q: abs((P * Q).sum()) / np.sqrt((P ** 2).sum() * (Q ** 2).sum())
    line = (f"(B) {name}, D = {D}: exact lambda_0 {lam[0]:.5f} (lambda_1 {lam[1]:.5f}); mean field in the original axes {mf_xy:.5f} (overlap with psi_0 {ov(P_xy, psi0):.4f}); "
            f"in the axes of the structure {mf_uv:.5f} (overlap {ov(P_uv, psi_uv):.4f})")
    if "Gaussian" in name:
        lam_h = A - np.sqrt(D * A / s1 ** 2 / 2) - np.sqrt(D * A / s2 ** 2 / 2)
        line += f"; harmonic in the normal modes {lam_h:.5f}"
    out.append(line)

# (C) two structures in two frame parameters
D = 0.5; bump = lambda cx, cy, a, w: a * np.exp(-0.5 * ((X - cx) ** 2 + (Y - cy) ** 2) / w ** 2)
for d in (8.0, 5.0, 3.0, 1.5):
    c1 = np.array([-d / 2 * 0.8, -d / 2 * 0.6]); c2 = -c1                         # along a diagonal, not along an axis
    rec = lambda dy: bump(*c1, 2.0, 1.0) + bump(c2[0], c2[1] + dy, 1.6, 1.0)
    lam, _ = top2d(rec(0.0), D, h); lp, _ = top2d(rec(0.05), D, h); lm, _ = top2d(rec(-0.05), D, h)
    dl = (lp - lm) / 0.1
    out.append(f"(C) two structures at distance {d}: lambda_0 {lam[0]:.6f}, lambda_1 {lam[1]:.6f}; change when the second moves sideways: d lambda_0/da {dl[0]:.1e}, d lambda_1/da {dl[1]:.1e}")

# (D) one parameter: the Poschl-Teller guess for a Gaussian bump
n1, L1b = 2001, 40.0; h1 = L1b / (n1 - 1); s = (np.arange(n1) - n1 // 2) * h1
for D in (0.1, 0.5, 2.0):
    A, w = 2.0, 1.0; ell = A * np.exp(-0.5 * (s / w) ** 2); lam, psi = top1d(ell, D, h1); psi *= np.sign(psi.sum())
    kap2 = (A / w ** 2) / (2 * A); nu = 0.5 * (-1 + np.sqrt(1 + 4 * A / (D * kap2)))           # height A = D nu(nu+1) kappa^2, curvature A/w^2 = 2 A kappa^2
    lam_pt = D * kap2 * nu ** 2; g_ = np.cosh(np.sqrt(kap2) * s) ** (-nu); g_ /= np.sqrt((g_ ** 2).sum() * h1)
    lam_h = A - np.sqrt(D * A / w ** 2 / 2)
    out.append(f"(D) Gaussian bump, height {A}, width {w}, D = {D}: exact lambda_0 {lam:.5f}; Poschl-Teller (nu = {nu:.2f}) {lam_pt:.5f}, overlap of cosh^-nu with psi_0 {(g_ * psi).sum() * h1:.5f}; harmonic {lam_h:.5f}")
open("check_separable_frames_results.txt", "w").write("\n".join(out)); print("\n".join(out))

# (E) the trace representation for a record that is not reflectionless: ell against 4 D sum_n kappa_n psi_n^2 (kappa_n = sqrt(lambda_n / D), lambda_n > 0),
#     as D -> 0 (the semi-classical signal analysis of Laleg-Kirati, Crepeau and Sorine, with h^2 = D)
out2 = []
for D in (2.0, 0.5, 0.1, 0.02, 0.005):
    ell = 2.0 * np.exp(-0.5 * s ** 2) + 1.2 * np.exp(-0.5 * ((s - 2.5) / 0.7) ** 2)
    v, w = eigh((D * lap1(n1, h1) + sp.diags(ell)).toarray()); keep = v > 0; w = w[:, keep] / np.sqrt(h1)
    rep = 4 * D * (np.sqrt(v[keep] / D)[None, :] * w ** 2).sum(1)
    out2.append(f"(E) two overlapping bumps, D = {D}: {keep.sum()} eigenvalues above the edge; largest |ell - 4D sum kappa_n psi_n^2| {np.abs(ell - rep).max():.3f}, relative L2 {np.linalg.norm(ell - rep) / np.linalg.norm(ell):.3f}")
open("check_separable_frames_results.txt", "a").write("\n" + "\n".join(out2)); print("\n".join(out2))
