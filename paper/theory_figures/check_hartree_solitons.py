"""
check_hartree_solitons.py -- the mean field of Hartree with each factor read as solitons (equation check section 15, part 2), 2026-12-03.
L = D (p_u^2 + p_v^2) + ell, D = 0.5, on a grid of 121 x 121 over [-12, 12]^2, two structures that are not Gaussian:
  (i) a product of a flat top in u (0.25 (1 + tanh(u + 3)) (1 - tanh(u - 3))) and a skewed profile in v ((v + 2)^2 e^{-(v + 2)/1.2}, peak 1), height 2;
  (ii) the curved structure of section 9 (a banana, 2 exp(-((v - 0.35 u^2)^2 / 0.72 + u^2 / 12.5))).
The mean field of Eq. 37 is solved by turns, in the axes of the structure. Each averaged record bar-ell_a is then written as a record without reflection at the same D, Eq. 34 with
beta^2 = D, plus a base: the kappa_n started from the eigenvalues of D p_a^2 + bar-ell_a above the base, kappa_n = sqrt((mu_n - c0)/D), the places from the centres of the eigenfunctions,
then fitted (least squares); its leading eigenfunction is then in closed form (Kay and Moses). Compared, for lambda_0 (each a lower bound, a Rayleigh quotient) and the overlap with psi_0:
  exact; Hartree with each factor the numerical eigenfunction; Hartree with each factor the closed form of the fitted solitons (N = 1 to 6); Hartree with each factor a well of
  Poschl and Teller fitted by height and curvature (the single-level guess of section 8).
Usage: python3 check_hartree_solitons.py
"""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from scipy.optimize import least_squares
from scipy.special import logsumexp
from itertools import combinations
out = []
n, Lb, D = 121, 24.0, 0.5; h = Lb / (n - 1); g = (np.arange(n) - n // 2) * h; U, V = np.meshgrid(g, g, indexing="ij")
L1 = (sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1]) / h ** 2).toarray()
Lop = D * (sp.kron(sp.csr_matrix(L1), sp.identity(n)) + sp.kron(sp.identity(n), sp.csr_matrix(L1)))
def exact(ell):
    v, w = eigsh((Lop + sp.diags(ell.ravel())).tocsc(), k=1, sigma=ell.max() + 0.5, which="LM"); psi = w[:, 0].reshape(n, n); return v[0], psi * np.sign(psi.sum())
def rq(Psi, ell):
    x = Psi.ravel(); return x @ ((Lop + sp.diags(ell.ravel())) @ x) / (x @ x)
def ov(P, Q): return abs((P * Q).sum()) / np.sqrt((P ** 2).sum() * (Q ** 2).sum())
def top1(e1, k=1):
    v, w = eigh(D * L1 + np.diag(e1)); return v[::-1][:k], w[:, ::-1][:, :k] / np.sqrt(h)
def solitons(p, Ns, s):
    ks = np.exp(p[:Ns]); xs = p[Ns:2 * Ns]; c0 = p[-1]; c = np.sqrt(2 * ks) * np.exp(ks * xs); logs, rates = [], []
    for r in range(Ns + 1):
        for sub in combinations(range(Ns), r):
            if r == 0: logs.append(0.0); rates.append(0.0); continue
            sub = list(sub); Am = np.array([[c[a] * c[b] / (ks[a] + ks[b]) for b in sub] for a in sub]); sg, ld = np.linalg.slogdet(Am)
            logs.append(ld if sg > 0 else -1e3); rates.append(2 * ks[sub].sum())
    logs = np.array(logs); rates = np.array(rates); lt = logs[:, None] - rates[:, None] * s[None, :]; w = np.exp(lt - logsumexp(lt, 0))
    m1 = (w * rates[:, None]).sum(0); m2 = (w * rates[:, None] ** 2).sum(0)
    return c0 + 2 * D * (m2 - m1 ** 2), ks, xs, c
def soliton_ground(p, Ns, s):
    _, ks, xs, c = solitons(p, Ns, s)
    A = (c[None, :, None] * c[None, None, :]) * np.exp(-(ks[None, :, None] + ks[None, None, :]) * s[:, None, None]) / (ks[:, None] + ks[None, :])[None]
    E = c[None, :] * np.exp(-np.outer(s, ks)); psi = np.linalg.solve(np.eye(Ns)[None] + A, E[:, :, None])[:, :, 0]
    j = int(np.argmax(ks)); f = psi[:, j]; return f * np.sign(f.sum())
def fit_solitons(e1, Ns):
    c0 = 0.5 * (e1[0] + e1[-1]); mu, W = top1(e1, Ns); mu = np.maximum(mu - c0, 1e-4)
    ks0 = np.sqrt(mu / D); xs0 = np.array([(g * W[:, i] ** 2).sum() * h for i in range(Ns)])
    p0 = np.concatenate([np.log(ks0), xs0, [c0]])
    fit = least_squares(lambda q: solitons(q, Ns, g)[0] - e1, p0, max_nfev=400)
    return fit.x, np.sqrt(np.mean(fit.fun ** 2))
def hartree(ell, iters=80):
    gy = np.exp(-g ** 2); gy /= np.sqrt((gy ** 2).sum() * h)
    for _ in range(iters):
        _, f = top1((ell * gy[None, :] ** 2).sum(1) * h); f = f[:, 0] * np.sign(f[:, 0].sum())
        _, gy = top1((ell * f[:, None] ** 2).sum(0) * h); gy = gy[:, 0] * np.sign(gy[:, 0].sum())
    return f, gy, (ell * gy[None, :] ** 2).sum(1) * h, (ell * f[:, None] ** 2).sum(0) * h
def pt_ground(e1):
    c0 = 0.5 * (e1[0] + e1[-1]); i = int(np.argmax(e1)); hgt = e1[i] - c0; curv = -(e1[i + 1] - 2 * e1[i] + e1[i - 1]) / h ** 2
    k2 = curv / (2 * hgt); nu = 0.5 * (-1 + np.sqrt(1 + 4 * hgt / (D * k2))); f = np.cosh(np.sqrt(k2) * (g - g[i])) ** (-nu); return f
flat = 0.25 * (1 + np.tanh(U + 3)) * (1 - np.tanh(U - 3)); vv = np.clip(V + 2, 0, None); skew = vv ** 2 * np.exp(-vv / 1.2) / ((2.4) ** 2 * np.exp(-2))
for name, ell in (("(i) flat top x skewed, height 2", 2.0 * flat * skew), ("(ii) curved", 2.0 * np.exp(-0.5 * ((V - 0.35 * U ** 2) ** 2 / 0.6 ** 2 + U ** 2 / 2.5 ** 2)))):
    lam0, psi0 = exact(ell); f, gy, eu, ev = hartree(ell)
    out.append(f"{name}, D = {D}: exact lambda_0 {lam0:.5f}")
    out.append(f"   Hartree, numerical factors: {rq(np.outer(f, gy), ell):.5f}, overlap {ov(np.outer(f, gy), psi0):.4f}")
    fp, gp = pt_ground(eu), pt_ground(ev)
    out.append(f"   Hartree, Poschl-Teller factors (one level): {rq(np.outer(fp, gp), ell):.5f}, overlap {ov(np.outer(fp, gp), psi0):.4f}")
    for Ns in range(1, 7):
        pu, ru = fit_solitons(eu, Ns); pv, rv = fit_solitons(ev, Ns)
        fs, gs = soliton_ground(pu, Ns, g), soliton_ground(pv, Ns, g)
        out.append(f"   Hartree, soliton factors N = {Ns}: {rq(np.outer(fs, gs), ell):.5f}, overlap {ov(np.outer(fs, gs), psi0):.4f}; fit of the averaged records, rms {ru:.4f} (u), {rv:.4f} (v); "
                   f"kappa (u) {np.round(np.sort(np.exp(pu[:Ns]))[::-1], 3).tolist()}")
    print("\n".join(out[-9:]))
open("check_hartree_solitons_results.txt", "w").write("\n".join(out))
