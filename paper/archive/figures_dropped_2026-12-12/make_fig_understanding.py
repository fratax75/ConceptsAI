"""
Fig. understanding: locating the context, record by record and pooled (Section 5 of the main text).

The data of make_dependence_test.py, response (i): a 16 x 16 grid, three independent standard Gaussian components with footprints of width 1.5, white Gaussian
background of standard deviation 0.3, B = 10000 samples, F = He_3(x1)/sqrt(6) + x2, with no dependence on component 3.
  (a) the footprints of the three components;
  (b) the significance of the mutual information of every record with the response (bins of equal probability, 20 permutations), and the mask (contour), with the
      threshold from the permuted data;
  (c) the significances of the records against the largest significances reached on permuted record sets, which set the threshold;
  (d) the mutual information with the error that remains after learning the response on component 2, read from its records.
Bottom row, the data of make_spread_test.py (same random draws): a 16 x 16 grid with unit white background and B = 5000 samples, component A with a wide, faint
footprint (width 4, amplitude a) and component B compact (width 1.5, amplitude 1), F = x_A^2 - 1 + x_B:
  (e) the footprints, for a = 0.2;
  (f) the significance of the mutual information record by record, for a = 0.2: footprint A does not appear;
  (g) the eigenvector of the whitened covariance of the records above the Marchenko-Pastur edge that matches A, for a = 0.2: footprint A recovered;
  (h) the correlation with A of the pooled direction, by the covariance and by the response, against the signal-to-noise ratio of A over all records, lambda_A,
      with the limit sqrt(M/B) below which no direction can emerge from the noise of the covariance; filled markers where A is found.
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from math import factorial
rng = np.random.default_rng(2)
n, N, B, sig, nb, R = 16, 3, 10000, 0.3, 12, 20
yy, xx = np.mgrid[0:n, 0:n]; P = np.stack([xx.ravel(), yy.ravel()], 1).astype(float)
centres = np.array([[4.0, 4.0], [11.0, 5.0], [7.5, 12.0]])
w = np.exp(-((P[:, None, :] - centres[None]) ** 2).sum(-1) / (2 * 1.5 ** 2)); M = n * n
X = rng.standard_normal((B, N)); Z = X @ w.T + sig * rng.standard_normal((B, M)); Zs = (Z - Z.mean(0)) / Z.std(0)
regions = [w[:, a] > 0.5 for a in range(N)]
He = {0: lambda u: np.ones_like(u), 1: lambda u: u}
for k in range(2, 6): He[k] = (lambda k: lambda u: u * He[k - 1](u) - (k - 1) * He[k - 2](u))(k)
F = He[3](X[:, 0]) / np.sqrt(6) + X[:, 1]
Zb = np.minimum((np.argsort(np.argsort(Zs, 0), 0) * nb) // B, nb - 1)
def mi(f):
    fb = np.minimum((np.argsort(np.argsort(f)) * nb) // len(f), nb - 1); I = np.zeros(M)
    for i in range(M):
        j = np.bincount(Zb[:, i] * nb + fb, minlength=nb * nb).reshape(nb, nb) / len(f); m = j > 0
        I[i] = np.sum(j[m] * np.log(j[m] * nb * nb))
    return I
def significance(f):
    I = mi(f); perm = np.array([mi(rng.permutation(f)) for _ in range(R)])
    s = (I - perm.mean(0)) / perm.std(0)
    nm = np.array([np.max((perm[r] - np.delete(perm, r, 0).mean(0)) / np.delete(perm, r, 0).std(0)) for r in range(R)])
    return s, nm
def order(k, f):
    Kk = He[k](Zs) / np.sqrt(factorial(k)) * f[:, None]; return Kk.sum(0) / (np.sqrt(len(f)) * Kk.std(0))
s, nullmax = significance(F); kM = nullmax.max(); mask = s > kM
z1 = order(1, F)
hier = np.array([[np.abs(order(k, F))[mask & regions[a]].max() if np.any(mask & regions[a]) else 0 for k in range(1, 6)] for a in range(2)])
# learn the response on component 2: read it from the records of the mask where the first order is significant, then the residual
sel = mask & (np.abs(z1) > 4)
xhat = Zs[:, sel] @ (Zs[:, sel].T @ F); xhat = (xhat - xhat.mean()) / xhat.std()
c = np.linalg.lstsq(np.c_[np.ones(B), xhat], F, rcond=None)[0]; resid = F - np.c_[np.ones(B), xhat] @ c
sr, nullr = significance(resid); kr = nullr.max(); maskr = sr > kr


# ---- the spread case: the loop of make_spread_test.py, with the same random draws
rng2 = np.random.default_rng(4); B2 = 5000
wA = np.exp(-((P - [7.5, 7.5]) ** 2).sum(1) / (2 * 4.0 ** 2)); wB = np.exp(-((P - [3.0, 12.0]) ** 2).sum(1) / (2 * 1.5 ** 2)); regA = (wA > 0.5) & (wB < 0.01)
def binsof(V): return np.minimum((np.argsort(np.argsort(V, 0), 0) * nb) // V.shape[0], nb - 1)
def mi_all(Vb, f):
    fb = binsof(f[:, None])[:, 0]; I = np.zeros(Vb.shape[1])
    for i in range(Vb.shape[1]):
        j = np.bincount(Vb[:, i] * nb + fb, minlength=nb * nb).reshape(nb, nb) / len(f); m = j > 0
        I[i] = np.sum(j[m] * np.log(j[m] * nb * nb))
    return I
def sig2(V, f):
    Vb = binsof(V); I = mi_all(Vb, f); perm = np.array([mi_all(Vb, rng2.permutation(f)) for _ in range(R)])
    s_ = (I - perm.mean(0)) / perm.std(0)
    nm = max(np.max((perm[r] - np.delete(perm, r, 0).mean(0)) / np.delete(perm, r, 0).std(0)) for r in range(R))
    return s_, nm
edge = (1 + np.sqrt(M / B2)) ** 2; sweep = []
for a in (0.03, 0.05, 0.08, 0.12, 0.2):
    X2 = rng2.standard_normal((B2, 2)); Z2 = np.outer(X2[:, 0], a * wA) + np.outer(X2[:, 1], wB) + rng2.standard_normal((B2, M))
    F2 = X2[:, 0] ** 2 - 1 + X2[:, 1]; lamA = a ** 2 * np.sum(wA ** 2)
    s2, k2 = sig2(Z2, F2)
    Zc = Z2 - Z2.mean(0); ev, V = np.linalg.eigh(Zc.T @ Zc / B2); o = np.argsort(ev)[::-1]; ev, V = ev[o], V[:, o]; above = np.where(ev > edge)[0]
    cA, fA, vA = 0.0, False, None
    if len(above):
        Y = Zc @ V[:, above]; sp, kp = sig2(Y, F2); corr = [abs(np.corrcoef(Y[:, k], X2[:, 0])[0, 1]) for k in range(len(above))]
        kb = int(np.argmax(corr)); cA, fA, vA = corr[kb], corr[kb] > 0.5 and sp[kb] > kp, V[:, above[kb]]
    Fc = F2 - F2.mean(); ew, Ew = np.linalg.eigh(Zc.T @ Zc / B2); Wh = Ew @ np.diag(ew ** -0.5) @ Ew.T; Uw = Zc @ Wh
    Q = (Uw * Fc[:, None]).T @ Uw / B2; eq, U = np.linalg.eigh(Q); top = np.argmax(np.abs(eq))
    nullq = [np.max(np.abs(np.linalg.eigvalsh((Uw * rng2.permutation(Fc)[:, None]).T @ Uw / B2))) for _ in range(R)]
    yq = Uw @ U[:, top]; sq, kq = sig2(yq[:, None], F2); cq = abs(np.corrcoef(yq, X2[:, 0])[0, 1])
    fq = abs(eq[top]) > max(nullq) and cq > 0.5 and sq[0] > kq
    sweep.append((a, lamA, cA, fA, cq, fq))
    if a == 0.2: s_rec, k_rec, v_found, a_maps = s2, k2, vA, a

fig, axs = plt.subplots(4, 2, figsize=(9.6, 17.2)); plt.subplots_adjust(wspace=0.38, hspace=0.42); ax = axs.ravel()
img = lambda v: v.reshape(n, n)
def footprints(axis, ws, cols, labels, pos):
    rgb = np.ones((n, n, 3))
    for wv, col in zip(ws, cols): rgb -= np.clip(img(wv), 0, 1)[:, :, None] * (1 - np.array(col))[None, None, :]
    axis.imshow(np.clip(rgb, 0, 1), origin="lower")
    for lab, (x0, y0) in zip(labels, pos): axis.text(x0, y0, lab, ha="center", va="center", fontsize=8.5)
footprints(ax[0], [w[:, 0], w[:, 1], w[:, 2]], [(0.85, 0.2, 0.15), (0.15, 0.4, 0.85), (0.2, 0.65, 0.3)],
           [f"component {a + 1}" for a in range(N)], [(c[0], c[1] + 2.6) for c in centres])
ax[0].set_title("(a) Compact footprints\n$F=He_3(\\tilde x_1)/\\sqrt{6}+\\tilde x_2$", fontsize=10)
im = ax[1].imshow(img(s), origin="lower", cmap="magma"); fig.colorbar(im, ax=ax[1], fraction=0.046)
ax[1].contour(img(mask.astype(float)), levels=[0.5], colors="cyan", linewidths=1.2, origin="lower")
ax[1].set_title(f"(b) Significance of the mutual information,\nand the mask (threshold {kM:.1f})", fontsize=10)
ax[2].hist(nullmax, bins=10, color="0.6", label="largest over the records,\npermuted data"); ax[2].axvline(kM, color="C3", lw=1.5, label=f"threshold {kM:.1f}")
ax[2].hist(np.clip(s, None, 30), bins=np.linspace(-3, 30, 34), histtype="step", color="C0", lw=1.4, label="the records\n(clipped at 30)")
ax[2].set_xlabel("significance"); ax[2].set_yscale("log"); ax[2].legend(fontsize=7); ax[2].set_title("(c) The threshold from the permuted data", fontsize=10)
im = ax[3].imshow(img(sr), origin="lower", cmap="magma"); fig.colorbar(im, ax=ax[3], fraction=0.046)
ax[3].contour(img(maskr.astype(float)), levels=[0.5], colors="cyan", linewidths=1.2, origin="lower")
ax[3].set_title("(d) The error that remains after\nlearning component 2", fontsize=10)
footprints(ax[4], [a_maps * wA / (a_maps * wA).max() * 0.6, wB], [(0.85, 0.2, 0.15), (0.15, 0.4, 0.85)], ["A, wide and faint", "B"], [(7.5, 7.5), (3.0, 14.3)])
ax[4].set_title(f"(e) A wide, faint footprint, a = {a_maps:g}\n$F=\\tilde x_A^2-1+\\tilde x_B$", fontsize=10)
im = ax[5].imshow(img(s_rec), origin="lower", cmap="magma"); fig.colorbar(im, ax=ax[5], fraction=0.046)
ax[5].contour(img((s_rec > k_rec).astype(float)), levels=[0.5], colors="cyan", linewidths=1.2, origin="lower")
ax[5].set_title(f"(f) Record by record: A does not appear\n(threshold {k_rec:.1f})", fontsize=10)
vf = v_found * np.sign(v_found[np.argmax(np.abs(v_found))])
im = ax[6].imshow(img(vf), origin="lower", cmap="RdBu_r", vmin=-np.abs(vf).max(), vmax=np.abs(vf).max()); fig.colorbar(im, ax=ax[6], fraction=0.046)
ax[6].set_title("(g) Pooled: the direction above the edge\nof the spectrum that matches A", fontsize=10)
lam = np.array([r[1] for r in sweep])
for col, (ci, fi), lab in (("C3", (2, 3), "pooled by the covariance"), ("C0", (4, 5), "pooled by the response")):
    c_ = np.array([r[ci] for r in sweep]); f_ = np.array([r[fi] for r in sweep])
    ax[7].plot(lam, c_, "-", color=col, lw=1, alpha=0.6)
    ax[7].plot(lam[f_], c_[f_], "o", color=col, ms=7, label=lab + ", found"); ax[7].plot(lam[~f_], c_[~f_], "o", mfc="none", color=col, ms=7)
ax[7].axvline(np.sqrt(M / B2), color="k", ls=":", lw=1); ax[7].text(np.sqrt(M / B2) * 1.05, 0.9, "$\\sqrt{M/B}$", fontsize=9)
ax[7].set_xscale("log"); ax[7].set_ylim(0, 1); ax[7].set_xlabel("signal-to-noise ratio of A over all records, $\\lambda_A$"); ax[7].set_ylabel("correlation with A")
ax[7].legend(fontsize=7.5, loc="lower right"); ax[7].set_title("(h) The pooled direction against $\\lambda_A$", fontsize=10)
for k in (0, 1, 3, 4, 5, 6): ax[k].set_xticks([]); ax[k].set_yticks([])
fig.savefig("fig_understanding.pdf", bbox_inches="tight")
print(f"threshold {kM:.1f} (median of the permuted maxima {np.median(nullmax):.1f}); mask {mask.sum()} records, {np.sum(mask & (w.max(1) < 1e-3))} away from the footprints")
print(f"mutual information: footprint 1 {s[regions[0]].max():.1f}, footprint 2 {s[regions[1]].max():.1f}, footprint 3 {s[regions[2]].max():.1f}, away {s[w.max(1) < 1e-3].max():.1f}")
print("hierarchy on the mask, orders 1-5: footprint 1", np.round(hier[0], 1), " footprint 2", np.round(hier[1], 1))
print(f"reading of component 2 from {sel.sum()} records, correlation {np.corrcoef(xhat, X[:, 1])[0, 1]:.3f}; residual: threshold {kr:.1f}, mask {maskr.sum()} records "
      f"({np.sum(maskr & regions[0])} on footprint 1, {np.sum(maskr & regions[1])} on footprint 2); significance footprint 1 {sr[regions[0]].max():.1f}, footprint 2 {sr[regions[1]].max():.1f}")
print(f"spread case, a = {a_maps}: record by record, largest significance on footprint A {s_rec[regA].max():.1f}, threshold {k_rec:.1f}, records of A in the mask {np.sum((s_rec > k_rec) & regA)}")
print("sweep (a, lambda_A, corr cov, found cov, corr resp, found resp):", [(r[0], round(r[1], 2), round(r[2], 2), r[3], round(r[4], 2), r[5]) for r in sweep])
