"""
check_mean_fields.py -- mean fields beyond Hartree, equation check section 9, 2026-12-03.

Leading term L = D (p_1^2 + p_2^2) + ell, two frame parameters, a curved structure (the hardest case for Hartree), in its own axes.
(1) EXACT FACTORISATION (the chain rule p(s1, s2) = p(s1) p(s2 | s1) for the amplitudes): psi_0 = chi(s1) Phi(s2 | s1), int Phi^2 ds2 = 1. Then chi is exactly the leading
    eigenfunction of the one-parameter operator D p_1^2 + ell_eff(s1), with
      ell_eff(s1) = int ell Phi^2 ds2 - D int (d Phi/d s2)^2 ds2 - D int (d Phi/d s1)^2 ds2,
    i.e. the conditional mean of the record, minus D/4 the Fisher information of the conditional in s2, minus D/4 that of its dependence on s1. Checked: the eigenvalue is lambda_0,
    the eigenfunction is chi = sqrt of the marginal, and its centre the exact centre of the marginal.
(2) THE APPROXIMATIONS OF IT, all lower bounds on lambda_0 (each is the Rayleigh quotient of a trial function):
    Hartree (Phi independent of s1); Born-Oppenheimer (Phi(.|s1) the leading eigenfunction of D p_2^2 + ell(s1, .) at fixed s1, with its correction -D int (d Phi/d s1)^2);
    and the product basis (configuration interaction): L in the span of the products of the K leading one-parameter functions of the mean field, K = 1 (Hartree), 2, 3, 5, 8.
(3) WHERE THE EVIDENCE GOES: lambda_0 = <ell> - (D/4) I, I = I_1 + I_2 the Fisher information of the joint posterior in the two coordinates; marginal informations J_1, J_2 <= I_1, I_2
    (a marginal is a reduction of the data), the difference being the information carried by the dependence between the coordinates.
(4) A COMMON POTENTIAL FOR SEVERAL STRUCTURES (the Kohn-Sham loop): one frame parameter, ell <- sum_n g_n psi_n^2 iterated from two Gaussian bumps, g = (4, 2.4), D = 1:
    the fixed point is the record without reflection with kappa_n = g_n / 4D (eigenvalues D kappa_n^2 = 1, 0.36), whatever the places.
Usage: python3 check_mean_fields.py
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
out = []
n, Lb, D = 161, 20.0, 0.5; h = Lb / (n - 1); g = (np.arange(n) - n // 2) * h; U, V = np.meshgrid(g, g, indexing="ij")
L1 = (sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1]) / h ** 2).toarray(); I = np.eye(n)
d1 = lambda F: np.gradient(F, h, axis=0); d2 = lambda F: np.gradient(F, h, axis=1)
def top1(ell1, k=1):
    v, w = eigh(D * L1 + np.diag(ell1)); return v[::-1][:k], w[:, ::-1][:, :k] / np.sqrt(h)
def full(ell2):
    L = D * (sp.kron(sp.csr_matrix(L1), sp.identity(n)) + sp.kron(sp.identity(n), sp.csr_matrix(L1))) + sp.diags(ell2.ravel())
    v, w = eigsh(L.tocsc(), k=1, sigma=ell2.max() + 0.5, which="LM"); psi = w[:, 0].reshape(n, n) / h; return v[0], psi * np.sign(psi.sum()), L
def rq(Psi, L): x = Psi.ravel(); return x @ (L @ x) / (x @ x)
for name, ell in (("curved structure", 2.0 * np.exp(-0.5 * ((V - 0.35 * U ** 2) ** 2 / 0.6 ** 2 + U ** 2 / 2.5 ** 2))),
                  ("tilted ellipse (in the axes of the frame, not its own)", 2.0 * np.exp(-0.5 * ((np.cos(0.6) * U + np.sin(0.6) * V) ** 2 / 1.0 + (-np.sin(0.6) * U + np.cos(0.6) * V) ** 2 / 2.5 ** 2)))):
    lam0, psi0, L = full(ell)
    # (1) exact factorisation, s1 = first coordinate
    p = psi0 ** 2; m1 = p.sum(1) * h; chi = np.sqrt(m1); Phi = psi0 / chi[:, None]
    ell_eff = (ell * Phi ** 2).sum(1) * h - D * (d2(Phi) ** 2).sum(1) * h - D * (d1(Phi) ** 2).sum(1) * h
    mu, w = top1(ell_eff); c = w[:, 0] * np.sign(w[:, 0].sum())
    out.append(f"{name}, D = {D}: exact lambda_0 {lam0:.5f}")
    out.append(f"  (1) exact factorisation: leading eigenvalue of D p1^2 + ell_eff {mu[0]:.5f}; its eigenfunction against sqrt(marginal): overlap {(c * chi).sum() * h / np.sqrt((chi ** 2).sum() * h):.6f}; "
               f"the three terms of ell_eff at s1 = 0: conditional mean {((ell * Phi ** 2).sum(1) * h)[n // 2]:.4f}, -D int (dPhi/ds2)^2 {(-D * (d2(Phi) ** 2).sum(1) * h)[n // 2]:.4f}, -D int (dPhi/ds1)^2 {(-D * (d1(Phi) ** 2).sum(1) * h)[n // 2]:.4f}")
    # (2a) Hartree
    gy = np.exp(-g ** 2); gy /= np.sqrt((gy ** 2).sum() * h)
    for _ in range(80):
        _, f = top1((ell * gy[None, :] ** 2).sum(1) * h); f = f[:, 0] * np.sign(f[:, 0].sum())
        _, gy = top1((ell * f[:, None] ** 2).sum(0) * h); gy = gy[:, 0] * np.sign(gy[:, 0].sum())
    lam_H = rq(np.outer(f, gy), L)
    # (2b) Born-Oppenheimer: Phi(.|s1) the leading eigenfunction at fixed s1
    eps = np.zeros(n); PhiBO = np.zeros((n, n))
    for i in range(n):
        e, ww = top1(ell[i, :]); eps[i] = e[0]; ph = ww[:, 0]; PhiBO[i] = ph * np.sign(ph.sum())
    ell_BO = eps - D * (d1(PhiBO) ** 2).sum(1) * h
    muBO, wBO = top1(ell_BO); chiBO = wBO[:, 0] * np.sign(wBO[:, 0].sum()); lam_BO = rq(chiBO[:, None] * PhiBO, L)
    # (2c) product basis from the final mean-field one-parameter operators
    _, Fb = top1((ell * gy[None, :] ** 2).sum(1) * h, 8); _, Gb = top1((ell * f[:, None] ** 2).sum(0) * h, 8)
    ci = []
    for K in (1, 2, 3, 5, 8):
        B = np.stack([np.outer(Fb[:, i], Gb[:, j]).ravel() for i in range(K) for j in range(K)], 1)
        Q, _ = np.linalg.qr(B); T = Q.T @ (L @ Q); ci.append(np.linalg.eigvalsh((T + T.T) / 2)[-1])
    out.append(f"  (2) lower bounds: Hartree {lam_H:.5f}; Born-Oppenheimer {lam_BO:.5f} (its one-parameter eigenvalue {muBO[0]:.5f}); "
               f"product basis K = 1, 2, 3, 5, 8: {', '.join(f'{x:.5f}' for x in ci)}")
    # (3) where the evidence goes
    fd = lambda F, ax: np.diff(F, axis=ax, prepend=0, append=0) / h          # forward differences with the ends of the grid: sum of squares = -<F|Lap|F> exactly
    I1 = (fd(psi0, 0) ** 2).sum() * h * h * 4; I2 = (fd(psi0, 1) ** 2).sum() * h * h * 4
    m2 = p.sum(0) * h; J1 = 4 * (fd(np.sqrt(m1), 0) ** 2).sum() * h; J2 = 4 * (fd(np.sqrt(m2), 0) ** 2).sum() * h
    avg = (ell * p).sum() * h * h
    out.append(f"  (3) <ell> = {avg:.5f}, (D/4) I = {D / 4 * (I1 + I2):.5f}, difference {avg - D / 4 * (I1 + I2):.5f} = lambda_0; Fisher of the joint (I1, I2) = ({I1:.3f}, {I2:.3f}), "
               f"of the marginals (J1, J2) = ({J1:.3f}, {J2:.3f}): the dependence carries {I1 + I2 - J1 - J2:.3f}")
# (4) a common potential for several structures
n1, L1b, D = 1601, 60.0, 1.0; h1 = L1b / (n1 - 1); s = (np.arange(n1) - n1 // 2) * h1
Lap = (sp.diags([np.ones(n1 - 1), -2 * np.ones(n1), np.ones(n1 - 1)], [-1, 0, 1]) / h1 ** 2)
gn = np.array([4.0, 2.4]); ell = 1.5 * np.exp(-0.5 * (s + 5) ** 2) + 1.0 * np.exp(-0.5 * (s - 5) ** 2)
for it in range(400):
    v, w = eigsh((D * Lap + sp.diags(ell)).tocsc(), k=2, sigma=ell.max() + 0.5, which="LM"); i_ = np.argsort(v)[::-1]; v, w = v[i_], w[:, i_] / np.sqrt(h1)
    new = (gn[None, :] * w ** 2).sum(1); delta = np.abs(new - ell).max(); ell = 0.5 * ell + 0.5 * new
    if delta < 1e-10: break
v3, _ = eigsh((D * Lap + sp.diags(ell)).tocsc(), k=3, sigma=ell.max() + 0.5, which="LM")
cs = [(s * w[:, k] ** 2).sum() * h1 for k in range(2)]
out.append(f"(4) common potential ell = sum_n g_n psi_n^2, g = {gn.tolist()}, D = {D}: {it + 1} iterations, last change {delta:.1e}; eigenvalues {np.sort(v3)[::-1].round(6)} "
           f"(record without reflection, kappa_n = g_n/4D: {D * (gn[0] / 4 / D) ** 2:.4f}, {D * (gn[1] / 4 / D) ** 2:.4f}, and nothing else bound); centres of psi_n^2 {cs[0]:.3f}, {cs[1]:.3f}; "
           f"int ell = {ell.sum() * h1:.5f} (4D sum kappa = {gn.sum():.5f})")
open("check_mean_fields_results.txt", "w").write("\n".join(out)); print("\n".join(out))
