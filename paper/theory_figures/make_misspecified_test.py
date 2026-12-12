"""
The Lancaster estimate when the distribution is assumed Gaussian but is not (Section 5 of the main text; SI, Section "Computing the significance").

The grid, footprints and number of samples of make_dependence_test.py, but with non-Gaussian distributions: component 1 uniform, component 2 Laplace, component 3
uniform, all of unit variance, and a Laplace background of standard deviation 0.3 on every record, heavy-tailed. The response depends on component 1 evenly and on
component 2 linearly, not on component 3:  F = x1^2 - 1 + x2.
Three estimates of the mutual information of each record with the response, each with its significance against 20 permutations and its threshold from the
permuted data (as in make_dependence_test.py):
  (G) the Lancaster sum on the records and the response standardised by their mean and standard deviation, as if they were Gaussian: the Hermite polynomials are
      then not orthonormal for their true distributions;
  (R) the Lancaster sum on their normal scores, which are Gaussian whatever the distributions, so that the Hermite polynomials are orthonormal;
  (B) the estimate on bins of equal probability.
K = L = 4 orders. Also printed: the mean of the uncorrected sum on records away from the footprints, which is its bias, for (G) and (R), against KL/2B.
"""
import numpy as np
from math import factorial
from scipy.stats import norm
rng = np.random.default_rng(3)
n, N, B, nb, K = 16, 3, 10000, 12, 4
yy, xx = np.mgrid[0:n, 0:n]; P = np.stack([xx.ravel(), yy.ravel()], 1).astype(float)
centres = np.array([[4.0, 4.0], [11.0, 5.0], [7.5, 12.0]])
w = np.exp(-((P[:, None, :] - centres[None]) ** 2).sum(-1) / (2 * 1.5 ** 2)); M = n * n
uni = lambda size: rng.uniform(-np.sqrt(3), np.sqrt(3), size); lap = lambda size, s=1.0: rng.laplace(0, s / np.sqrt(2), size)
X = np.stack([uni(B), lap(B), uni(B)], 1)
Z = X @ w.T + lap((B, M), 0.3)
F = X[:, 0] ** 2 - 1 + X[:, 1]
regions = [w[:, a] > 0.5 for a in range(N)]; away = w.max(1) < 1e-3
He = {0: lambda u: np.ones_like(u), 1: lambda u: u}
for k in range(2, 6): He[k] = (lambda k: lambda u: u * He[k - 1](u) - (k - 1) * He[k - 2](u))(k)
std = lambda A: (A - A.mean(0)) / A.std(0)
scores = lambda A: norm.ppf((np.argsort(np.argsort(A, 0), 0) + 0.5) / A.shape[0])
def herm(A, L): return np.stack([He[k](A) / np.sqrt(factorial(k)) for k in range(1, L + 1)])
HZ = {"G": herm(std(Z), K), "R": herm(scores(Z), K)}
def lancaster(kind):
    def est(f):
        v = std(f[:, None])[:, 0] if kind == "G" else scores(f[:, None])[:, 0]
        rho = np.einsum('kbm,lb->klm', HZ[kind], herm(v, K)) / len(f); return 0.5 * np.sum(rho ** 2, (0, 1))
    return est
Zb = np.minimum((np.argsort(np.argsort(Z, 0), 0) * nb) // B, nb - 1)
def binned(f):
    fb = np.minimum((np.argsort(np.argsort(f)) * nb) // len(f), nb - 1); I = np.zeros(M)
    for i in range(M):
        j = np.bincount(Zb[:, i] * nb + fb, minlength=nb * nb).reshape(nb, nb) / len(f); m = j > 0
        I[i] = np.sum(j[m] * np.log(j[m] * nb * nb))
    return I
def test(est, R=20):
    I = est(F); perm = np.array([est(rng.permutation(F)) for _ in range(R)])
    s = (I - perm.mean(0)) / perm.std(0)
    nm = [np.max((perm[r] - np.delete(perm, r, 0).mean(0)) / np.delete(perm, r, 0).std(0)) for r in range(R)]
    return I, s, max(nm)
for name, est in (("(G) Lancaster, assumed Gaussian", lancaster("G")), ("(R) Lancaster, normal scores", lancaster("R")), ("(B) bins", binned)):
    I, s, kM = test(est); mask = s > kM
    line = (f"{name:33s} footprint 1 {s[regions[0]].max():7.1f}, footprint 2 {s[regions[1]].max():7.1f}, footprint 3 {s[regions[2]].max():5.1f}, "
            f"away {s[away].max():5.1f};  threshold {kM:6.1f};  mask {mask.sum():3d} records, {np.sum(mask & away)} away, {np.sum(mask & regions[2])} on footprint 3")
    if name.startswith("(G)") or name.startswith("(R)"): line += f";  uncorrected sum away from the footprints {I[away].mean():.2e} (KL/2B = {K * K / (2 * B):.1e})"
    print(line)
