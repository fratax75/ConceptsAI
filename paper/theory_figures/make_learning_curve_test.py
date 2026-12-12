"""
The law of learning with the number of samples (Section 4.1, working): error on new contexts against B, for N components.

Responses: Gaussian random fields of Matern spectrum, index nu_t in {1/2, 3/2, 5/2} (smoothness nu_t), length 0.5, unit variance, drawn exactly at
the samples and the new contexts together (Cholesky factor of the covariance of all 6000 points, jitter 1e-10).
Contexts uniform on [-1, 1]^N. The field: the posterior mean of a Gaussian prior of the same Matern kernel as the response, length 0.5, nugget 1e-10,
solved exactly. Error on 2000 new contexts; three records; B = 125, 250, 500, 1000, 2000, 4000.
The predicted law: error ~ B^(-2 nu_t / N) for the random fields. The dimension is also read from the record: the mean distance of a sample to its
nearest neighbour shrinks as B^(-1/N).
Usage: python3 make_learning_curve_test.py N
"""
import sys, numpy as np
from scipy.spatial import cKDTree
from scipy.linalg import cho_factor, cho_solve
def matern(R, nu, ell=0.5):
    a = np.sqrt(2 * nu) * R / ell
    if nu == 0.5: return np.exp(-a)
    if nu == 1.5: return (1 + a) * np.exp(-a)
    return (1 + a + a * a / 3) * np.exp(-a)
def dist(A, B): return np.sqrt(np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0))
def rff_field(N, nu, rng, R=20000, ell=0.5):
    z = rng.standard_normal((R, N)); u = rng.chisquare(2 * nu, R)
    W = z * np.sqrt(2 * nu / u)[:, None] / ell; b = rng.uniform(0, 2 * np.pi, R)
    return lambda X: np.sqrt(2.0 / R) * np.cos(X @ W.T + b).sum(1)
def run(N):
    Bs = [125, 250, 500, 1000, 2000, 4000]; recs = 3
    resp = {"nu=1/2": 0.5, "nu=3/2": 1.5, "nu=5/2": 2.5}
    err = {k: np.zeros((recs, len(Bs))) for k in resp}; nn = np.zeros((recs, len(Bs)))
    for rec in range(recs):
        rng = np.random.default_rng(100 * N + rec)
        Xall = rng.uniform(-1, 1, (Bs[-1], N)); Xq = rng.uniform(-1, 1, (2000, N)); Z = np.r_[Xall, Xq]; DZ = dist(Z, Z)
        vals = {}
        for k, nu in resp.items():
            Lz = np.linalg.cholesky(matern(DZ, nu) + 1e-10 * np.eye(len(Z))); v = Lz @ rng.standard_normal(len(Z)); vals[k] = (v[:Bs[-1]], v[Bs[-1]:])
        del DZ
        for j, B in enumerate(Bs):
            X = Xall[:B]; D = dist(X, X); Dq = dist(Xq, X)
            d, _ = cKDTree(X).query(X, k=2); nn[rec, j] = d[:, 1].mean()
            for k in resp:
                nu = resp[k]; cf = cho_factor(matern(D, nu) + 1e-10 * np.eye(B)); y = vals[k][0][:B]; yq = vals[k][1]
                pred = matern(Dq, nu) @ cho_solve(cf, y); err[k][rec, j] = np.mean((pred - yq) ** 2) / np.var(yq)
    lb = np.log(Bs); out = [f"N={N}"]
    sl_nn = np.polyfit(lb, np.log(np.median(nn, 0)), 1)[0]; out.append(f"N from the clouds {-1/sl_nn:.2f}")
    for k in resp:
        e = np.median(err[k], 0); sl_all = np.polyfit(lb, np.log(e), 1)[0]; sl_hi = np.polyfit(lb[-3:], np.log(e[-3:]), 1)[0]
        pred = f"{-2*resp[k]/N:.2f}" if resp[k] else "-"
        out.append(f"{k}: slope {sl_all:.2f} (last three {sl_hi:.2f}), predicted {pred}, errors " + " ".join(f"{x:.1e}" for x in e))
    print(" | ".join(out), flush=True)
if __name__ == "__main__":
    run(int(sys.argv[1]))
