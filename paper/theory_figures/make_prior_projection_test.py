"""
Projecting the prior from dense to sparse regions (working note): the prior learned where the samples resolve the small scales, carried to where
they do not.

Contexts: 70% of the samples Gaussian around the origin (standard deviation 0.25 in each component), 30% uniform on [-1, 1]^N; the sparse region is the
band max|x_i| > 0.6, the dense region max|x_i| < 0.35. Response: a Gaussian field of Matern kernel of index 3/2, anisotropic, variance 1, drawn exactly
at the samples and the new contexts. Priors, all Matern 3/2 with a nugget fitted together:
  iso      isotropic, length and variance by the evidence on all samples;
  sparse   anisotropic (one length per component), by the evidence on the samples of the sparse region only;
  dense    anisotropic, by the evidence on the samples of the dense region only, then used everywhere (the projection);
  all      anisotropic, by the evidence on all samples;
  true     the lengths of the response.
Each prior then predicts with all the samples. Error on 600 new contexts drawn uniformly in the sparse region, relative to the variance.
Usage: python3 make_prior_projection_test.py region N B   (lengths: x1 0.15, the others 1.5)   |   compact N B   (lengths: x1 0.3, the others 30)
"""
import sys, numpy as np
from scipy.optimize import minimize
from scipy.linalg import cho_factor, cho_solve
def k32(X, Y, ell, s2):
    D = np.sqrt(np.maximum(((X[:, None, :] - Y[None, :, :]) / ell) ** 2, 0).sum(-1)); a = np.sqrt(3) * D; return s2 * (1 + a) * np.exp(-a)
def draw(N, B, rng):
    nd = int(0.7 * B); Xd = np.clip(0.25 * rng.standard_normal((nd, N)), -0.999, 0.999); Xu = rng.uniform(-1, 1, (B - nd, N)); return np.r_[Xd, Xu]
def sparse_test(N, M, rng):
    out = []
    while len(out) < M:
        Z = rng.uniform(-1, 1, (4 * M, N)); out += list(Z[np.abs(Z).max(1) > 0.6])
    return np.array(out[:M])
def nll(theta, X, y, iso):
    N = X.shape[1]; ell = np.exp(theta[0]) * np.ones(N) if iso else np.exp(theta[:N]); s2 = np.exp(theta[-2]); n2 = np.exp(theta[-1])
    K = k32(X, X, ell, s2) + (n2 + 1e-8) * np.eye(len(X))
    try: cf = cho_factor(K)
    except np.linalg.LinAlgError: return 1e10
    a = cho_solve(cf, y); return 0.5 * y @ a + np.log(np.diag(cf[0])).sum()
def fit(X, y, iso, rng, restarts=3):
    N = X.shape[1]; best = None
    for r in range(restarts):
        t0 = np.r_[np.log(rng.uniform(0.1, 1.0, 1 if iso else N)), np.log(np.var(y) + 1e-6), np.log(1e-3)]
        res = minimize(nll, t0, args=(X, y, iso), method="L-BFGS-B", bounds=[(-5, 5)] * (len(t0) - 2) + [(-8, 4), (-14, 0)])
        if best is None or res.fun < best.fun: best = res
    th = best.x; ell = np.exp(th[0]) * np.ones(N) if iso else np.exp(th[:N]); return ell, np.exp(th[-2]), np.exp(th[-1])
def predict(X, y, Xq, ell, s2, n2):
    cf = cho_factor(k32(X, X, ell, s2) + (n2 + 1e-8) * np.eye(len(X))); return k32(Xq, X, ell, s2) @ cho_solve(cf, y)
def run(mode, N, B, nrep=3):
    lt = np.r_[0.15, np.full(N - 1, 1.5)] if mode == "region" else np.r_[0.3, np.full(N - 1, 30.0)]
    errs = {k: [] for k in ("iso", "sparse", "dense", "all", "true")}; ells = {k: [] for k in ("sparse", "dense", "all")}
    for rep in range(nrep):
        rng = np.random.default_rng(1000 * N + B + rep); X = draw(N, B, rng); Xq = sparse_test(N, 600, rng); Z = np.r_[X, Xq]
        L = np.linalg.cholesky(k32(Z, Z, lt, 1.0) + 1e-8 * np.eye(len(Z))); f = L @ rng.standard_normal(len(Z)); y = f[:B] + 1e-3 * rng.standard_normal(B); fq = f[B:]
        ms = np.abs(X).max(1) > 0.6; md = np.abs(X).max(1) < 0.35
        pri = {"iso": fit(X, y, True, rng), "sparse": fit(X[ms], y[ms], False, rng), "dense": fit(X[md], y[md], False, rng), "all": fit(X, y, False, rng), "true": (lt, 1.0, 1e-6)}
        for k, (ell, s2, n2) in pri.items():
            errs[k].append(np.mean((predict(X, y, Xq, ell, s2, n2) - fq) ** 2) / np.var(fq))
            if k in ells: ells[k].append(ell)
        nsp, nde = ms.sum(), md.sum()
    med = {k: np.median(v) for k, v in errs.items()}
    el = {k: np.median(np.array(v), 0) for k, v in ells.items()}
    print(f"{mode} N={N} B={B} (sparse samples ~{nsp}, dense ~{nde}): error in the sparse region: " + " | ".join(f"{k} {med[k]:.2e}" for k in errs)
          + " || lengths learned: " + " | ".join(f"{k} (" + ", ".join(f"{x:.2f}" for x in el[k][:min(N,3)]) + ")" for k in el), flush=True)
if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
