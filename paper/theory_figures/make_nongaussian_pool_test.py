"""
Pooling with a non-Gaussian background (Section 5 of the main text; SI, Section "Locating the context").

The spread-out footprint of make_spread_test.py: a 16 x 16 grid (M = 256), B = 5000 samples, component A with a wide footprint (width 4) and amplitude a, component B
compact (width 1.5, amplitude 1), both standard Gaussian, and the response F = x_A^2 - 1 + x_B. Three backgrounds, independent across records and samples, of unit variance:
Gaussian; Laplace (heavy tails, finite fourth moment); Student t with 3 degrees of freedom (infinite fourth moment).
For each background and amplitude:
  pooled by the covariance of the raw records: the eigenvectors above the edge (1 + sqrt(M/B))^2 of the band of a unit-variance background, each projection tested by its
      mutual information with the response (bins of equal probability, 20 permutations, threshold from the permuted data); A is found when a direction correlates with it
      above 0.5 and passes the test; also printed, the number of eigenvalues above the edge;
  pooled by the covariance of the normal scores of the records (each record replaced by the Gaussian quantiles of its ranks), the same;
  the readings along the true footprint, linear, y = sum_i w_i z_i, and through the score of the background, y = sum_i w_i psi(z_i) with psi = -d ln p_e / de, against
      the predictions: the squared correlation of the linear reading with A is lambda/(1+lambda), lambda = a^2 sum w_i^2, for any background; the Fisher information
      of the background, J_e (1 for the Gaussian, 2 for the Laplace of unit variance, 2 for the t of 3 degrees of freedom of unit variance), raises the signal-to-noise
      ratio of the best reading to lambda_info = J_e lambda.
"""
import numpy as np
from scipy.stats import norm
rng = np.random.default_rng(6)
n, B, nb, R = 16, 5000, 12, 20; M = n * n
yy, xx = np.mgrid[0:n, 0:n]; P = np.stack([xx.ravel(), yy.ravel()], 1).astype(float)
wA = np.exp(-((P - [7.5, 7.5]) ** 2).sum(1) / (2 * 4.0 ** 2)); wB = np.exp(-((P - [3.0, 12.0]) ** 2).sum(1) / (2 * 1.5 ** 2))
edge = (1 + np.sqrt(M / B)) ** 2

def background(kind, size):
    if kind == "Gaussian": return rng.standard_normal(size)
    if kind == "Laplace":  return rng.laplace(0, 1 / np.sqrt(2), size)
    return rng.standard_t(3, size) / np.sqrt(3)
def score(kind, e):
    if kind == "Gaussian": return e
    if kind == "Laplace":  return np.sqrt(2) * np.sign(e)
    s = e * np.sqrt(3); return np.sqrt(3) * 4 * s / (3 + s ** 2)            # t_3 scaled to unit variance: psi(e) = sqrt(3) (nu+1) s / (nu + s^2), s = sqrt(3) e
Jfisher = {"Gaussian": 1.0, "Laplace": 2.0, "t3": 2.0}                      # unit variance: Laplace 2, t_nu (nu+1)/(nu+3) * nu/(nu-2) = 4/6 * 3 = 2 for nu = 3

def binsof(V): return np.minimum((np.argsort(np.argsort(V, 0), 0) * nb) // V.shape[0], nb - 1)
def mi_all(Vb, f):
    fb = binsof(f[:, None])[:, 0]; I = np.zeros(Vb.shape[1])
    for i in range(Vb.shape[1]):
        j = np.bincount(Vb[:, i] * nb + fb, minlength=nb * nb).reshape(nb, nb) / len(f); m = j > 0
        I[i] = np.sum(j[m] * np.log(j[m] * nb * nb))
    return I
def significance(V, f):
    Vb = binsof(V); I = mi_all(Vb, f); perm = np.array([mi_all(Vb, rng.permutation(f)) for _ in range(R)])
    s = (I - perm.mean(0)) / perm.std(0)
    nm = max(np.max((perm[r] - np.delete(perm, r, 0).mean(0)) / np.delete(perm, r, 0).std(0)) for r in range(R))
    return s, nm
def pooled(Z, F, xA):
    Zc = Z - Z.mean(0); ev, V = np.linalg.eigh(Zc.T @ Zc / len(F)); o = np.argsort(ev)[::-1]; ev, V = ev[o], V[:, o]
    above = np.where(ev > edge)[0]
    if not len(above): return 0, 0.0, False
    keep = above[:20]; Y = Zc @ V[:, keep]; s, k = significance(Y, F)
    corr = np.array([abs(np.corrcoef(Y[:, j], xA)[0, 1]) for j in range(len(keep))]); j = int(np.argmax(corr))
    return len(above), corr[j], bool(corr[j] > 0.5 and s[j] > k)
scores_of = lambda Z: norm.ppf((np.argsort(np.argsort(Z, 0), 0) + 0.5) / Z.shape[0])

for kind in ("Gaussian", "Laplace", "t3"):
    print(kind)
    for a in (0.05, 0.08, 0.12, 0.2):
        X = rng.standard_normal((B, 2)); E = background(kind, (B, M))
        Z = np.outer(X[:, 0], a * wA) + np.outer(X[:, 1], wB) + E; F = X[:, 0] ** 2 - 1 + X[:, 1]
        lam = a ** 2 * np.sum(wA ** 2)
        nr, cr, fr = pooled(Z, F, X[:, 0]); ns, cs, fs = pooled(scores_of(Z), F, X[:, 0])
        # readings along the true footprint, on the records without component B's contribution
        Zr = np.outer(X[:, 0], a * wA) + E
        lin = Zr @ wA; sco = score(kind, Zr) @ wA
        c2_lin = np.corrcoef(lin, X[:, 0])[0, 1] ** 2; c2_sco = np.corrcoef(sco, X[:, 0])[0, 1] ** 2
        li = Jfisher[kind] * lam
        print(f"  a = {a:.2f}, lambda = {lam:.2f}: raw records {nr:3d} eigenvalues above the edge, A {'found' if fr else 'not found'} ({cr:.2f});  "
              f"normal scores {ns:3d} above, A {'found' if fs else 'not found'} ({cs:.2f});  readings along the footprint: linear rho^2 {c2_lin:.3f} "
              f"(predicted {lam / (1 + lam):.3f}), through the score {c2_sco:.3f} (predicted {li / (1 + li):.3f})")
