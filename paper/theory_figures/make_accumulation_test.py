"""
Building on what has been learned (Section 4.2): after one practice, new responses are learned from a handful of samples of training and no new practice, and a response that depends on two
concepts at once is learned from the two as they stand.

Ring of M = 200 pixels, two components with Gaussian footprints of width 4 at pixels 50 and 150, each of energy 100 (units of the variance of the background), contexts of random sign and modulus
1 + 0.2 n, two frames, the shifts s1 and s2 of the two footprints, independent, N(0, 4^2) rounded to the grid, white background of unit variance; the generator of the frames (the shift) known.
PRACTICE, once: 6000 records without response. The two footprints do not overlap, so the posterior factorises over the two frames, and each footprint is learned by the game on its half of the
ring (ten iterations from the leading eigenvector of the covariance of that half).
TRAINING, three times, each on n new records with response, with NO further practice; every record is read through its posteriors over the two frames, computed with the footprints of practice:
  A  a rotation on frame 1:      F = sin(2 pi s1 / 16 + 0.7)                 (n = 32, the first response)
  B  a new response on frame 1:  F = 0.5 + 0.12 s1, the orbit of a generator whose square vanishes; the class of the law (rotation, or linear) is chosen by the fit with the penalty of the number
     of its unknowns (n ln(J/n) + k ln n, a stand-in for the evidence's own penalty), J the expected squared error below
  C  a response of BOTH frames:  F = sin(2 pi s1 / 16 + 2 pi s2 / 12 + 0.3), the orbit of two commuting rotations: unknowns om1, om2 and c (four numbers)
each with an error of standard deviation 0.05. A law is fitted by the least expected squared error over the posteriors, J = min_c sum_t <(F_t - c.f(s))^2>_t, which for a rotation needs only the
characteristic functions of the posteriors, phi_t(om) = <e^{i om s}>_t, at om and 2 om (a grid of 400 frequencies, or 80 x 80 for C). The answer to a new record is c.<f(s)> over its posteriors.
The predictor of Section 3 for comparison: Gaussian-process regression (Matern 5/2, constants by the evidence) of F on the frames read, the means of the posteriors, on the same n samples.
Measured on 3000 new records: the error relative to the variance of the response, median of five draws of the n samples, for n = 3 to 64; the floor (the true law through the same posteriors);
for B the share of the draws in which the right class is chosen. Output: accumulation_results.txt.
Usage: python3 make_accumulation_test.py
"""
import numpy as np, warnings
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel, WhiteKernel
warnings.filterwarnings("ignore")
M = 200; a = 4.0; E = 100.0; pix = np.arange(M); grid = np.arange(-24, 25); out = []; so = 0.05
def bump(c0):
    d = (pix - c0 + M / 2) % M - M / 2; w = np.exp(-0.5 * d ** 2 / a ** 2); return w * np.sqrt(E) / np.linalg.norm(w)
wt = [bump(50), bump(150)]; masks = [(pix < 100).astype(float), (pix >= 100).astype(float)]
resp = {"A": lambda s1, s2: np.sin(2 * np.pi * s1 / 16 + 0.7), "B": lambda s1, s2: 0.5 + 0.12 * s1, "C": lambda s1, s2: np.sin(2 * np.pi * s1 / 16 + 2 * np.pi * s2 / 12 + 0.3)}
def stream(B, rng):
    x = rng.choice([-1.0, 1.0], (B, 2)) * (1 + 0.2 * rng.standard_normal((B, 2))); s = np.rint(4.0 * rng.standard_normal((B, 2))).astype(int)
    Z = rng.standard_normal((B, M))
    for c in range(2): Z += np.stack([np.roll(wt[c], k) * x[t, c] for t, k in enumerate(s[:, c])])
    return Z, s
def posterior(Z, w):
    n2 = w @ w; U = Z @ np.stack([np.roll(w, k) for k in grid]).T; lp = U ** 2 / (2 * (1 + n2)) - 0.5 * (grid / 4.0) ** 2
    post = np.exp(lp - lp.max(1, keepdims=True)); return post / post.sum(1, keepdims=True), U / (1 + n2)
def game(Z, nit=10):
    ev, V = np.linalg.eigh(Z.T @ Z / len(Z)); w = V[:, -1] * np.sqrt(max(ev[-1] - 1, 1e-6))
    for _ in range(nit):
        post, xhat = posterior(Z, w); n2 = w @ w; den = (post * (xhat ** 2 + 1 / (1 + n2))).sum(); num = np.zeros(M)
        for j, k in enumerate(grid): num += (post[:, j] * xhat[:, j]) @ np.roll(Z, -k, axis=1)
        w = num / den
    return w
rng = np.random.default_rng(21); Zu, _ = stream(6000, rng); w = [game(Zu * masks[c]) for c in range(2)]                      # PRACTICE, once
out.append("practice: agreement of the two footprints with the true ones " + ", ".join(f"{abs(w[c] @ wt[c]) / (np.linalg.norm(w[c]) * np.linalg.norm(wt[c])):.4f}" for c in range(2)))
posts = lambda Z: [posterior(Z * masks[c], w[c])[0] for c in range(2)]
phi = lambda post, om: post @ np.exp(1j * np.outer(grid, np.atleast_1d(om)))                                                 # characteristic functions of the posteriors, (samples, frequencies)
def fit_rot(chi1, chi2, F):                                                                                                   # chi(m) = <e^{i m theta}>, arrays (n, ...) over the grid of frequencies
    A11 = 0.5 * (1 + chi2.real).sum(0); A22 = 0.5 * (1 - chi2.real).sum(0); A12 = 0.5 * chi2.imag.sum(0)
    b1 = np.tensordot(F, chi1.real, 1); b2 = np.tensordot(F, chi1.imag, 1); det = A11 * A22 - A12 ** 2 + 1e-12
    c1 = (A22 * b1 - A12 * b2) / det; c2 = (A11 * b2 - A12 * b1) / det; J = (F ** 2).sum() - c1 * b1 - c2 * b2
    i = np.unravel_index(np.argmin(J), J.shape); return i, c1[i], c2[i], max(J[i], 1e-12)
def fit_lin(p1, F):
    m = p1 @ grid; v = p1 @ grid ** 2; A = np.array([[len(F), m.sum()], [m.sum(), v.sum()]]); b = np.array([F.sum(), (F * m).sum()]); c = np.linalg.solve(A, b)
    return c, max((F ** 2).sum() - c @ b, 1e-12)
def gp(Xl, Fl, Xq):
    k = ConstantKernel(1.0) * Matern(length_scale=np.full(Xl.shape[1], 3.0), nu=2.5, length_scale_bounds=(0.3, 50)) + WhiteKernel(0.01, (1e-6, 1.0))
    return GaussianProcessRegressor(kernel=k, normalize_y=True, random_state=0).fit(Xl, Fl).predict(Xq)
Zq, sq = stream(3000, rng); pq = posts(Zq); mq = np.stack([pq[0] @ grid, pq[1] @ grid], 1); om1 = np.linspace(0.05, 1.2, 400); om2 = np.linspace(0.05, 1.0, 80)
S1, S2 = np.meshgrid(grid, grid, indexing="ij")
for task, ns in (("A", (32,)), ("B", (3, 4, 6, 8, 16, 32)), ("C", (4, 6, 8, 12, 16, 32, 64))):
    Fq0 = resp[task](sq[:, 0], sq[:, 1]); var = Fq0.var()
    floor = np.mean(((np.einsum("ti,tj,ij->t", pq[0], pq[1], resp[task](S1, S2))) - Fq0) ** 2) / var
    out.append(f"task {task}: floor (the true law through the posteriors of the new records) {floor:.3f} of the variance")
    for n in ns:
        el = []; ep = []; right = []
        for dr in range(5):
            r2 = np.random.default_rng(1000 * n + dr + ord(task)); Zl, sl = stream(n, r2); Fl = resp[task](sl[:, 0], sl[:, 1]) + so * r2.standard_normal(n); pl = posts(Zl)
            if task in ("A", "B"):
                i, c1, c2, Jr = fit_rot(phi(pl[0], om1), phi(pl[0], 2 * om1), Fl); pred_r = c1 * phi(pq[0], om1[i[0]]).real[:, 0] + c2 * phi(pq[0], om1[i[0]]).imag[:, 0]
                cl, Jl = fit_lin(pl[0], Fl); pred_l = cl[0] + cl[1] * (pq[0] @ grid)
                lin = n * np.log(Jl / n) + 2 * np.log(n) < n * np.log(Jr / n) + 3 * np.log(n); pred = pred_l if lin else pred_r; right.append(lin == (task == "B"))
                Xl = (pl[0] @ grid)[:, None]; Xq = mq[:, :1]
            else:
                c1l = phi(pl[0], om2)[:, :, None] * phi(pl[1], om2)[:, None, :]; c2l = phi(pl[0], 2 * om2)[:, :, None] * phi(pl[1], 2 * om2)[:, None, :]
                i, c1, c2, Jr = fit_rot(c1l, c2l, Fl); chq = phi(pq[0], om2[i[0]])[:, 0] * phi(pq[1], om2[i[1]])[:, 0]; pred = c1 * chq.real + c2 * chq.imag
                Xl = np.stack([pl[0] @ grid, pl[1] @ grid], 1); Xq = mq
            el.append(np.mean((pred - Fq0) ** 2) / var); ep.append(np.mean((gp(Xl, Fl, Xq) - Fq0) ** 2) / var)
        out.append(f"   n = {n:2d} samples of training: error of the law {np.median(el):.3f}; error of the predictor {np.median(ep):.3f}" + (f"; right class chosen in {int(np.sum(right))} of 5 draws" if task in ("A", "B") else ""))
        print(out[-1], flush=True)
open("accumulation_results.txt", "w").write("\n".join(out)); print("\n".join(l for l in out if not l.startswith("   ")))
