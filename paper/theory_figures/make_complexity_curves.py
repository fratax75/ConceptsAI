"""
Learning curves on a wide range of samples, for the normalised collapse on the complexity (Section 4, Fig. 2d).

The configuration of make_learning_curve_test.py (responses Gaussian fields of Matern spectrum, length 0.5, unit variance, contexts uniform on [-1, 1]^N, the field the posterior mean of
the same prior, error on 2000 new contexts), with B = 30, 60, 125, 250, 500, 1000, 2000, 4000, 6000 instead of 125 to 4000, and 1000 new contexts (memory), N = 1 to 4, nu = 3/2 and 5/2, two draws (medians), so that the
same accuracy is crossed by every dimension and the ratio B(N)/B(N0) at a fixed accuracy, which cancels the family's constant, can be read for many pairs. The law predicts
log2 B(N)/B(N0) = Sigma (N - N0), Sigma = log2(L/l) + log2(sigma_F^2/eps)/(2 nu), L/l = 4.
Usage: python3 make_complexity_curves.py N        (appends one line per (N, nu) to complexity_curves_results.txt)
"""
import sys, numpy as np, time
src = open("make_learning_curve_test.py").read(); exec(src.split("def run(N):")[0])
def run(N):
    Bs = [30, 60, 125, 250, 500, 1000, 2000, 4000, 6000]; recs = 2; resp = {"nu=3/2": 1.5, "nu=5/2": 2.5}; t0 = time.time()
    err = {k: np.zeros((recs, len(Bs))) for k in resp}
    for rec in range(recs):
        rng = np.random.default_rng(500 * N + rec)
        Xall = rng.uniform(-1, 1, (Bs[-1], N)); Xq = rng.uniform(-1, 1, (1000, N)); Z = np.r_[Xall, Xq]; vals = {}
        for k, nu in resp.items():
            DZ = dist(Z, Z); Lz = np.linalg.cholesky(matern(DZ, nu) + 1e-10 * np.eye(len(Z))); del DZ
            v = Lz @ rng.standard_normal(len(Z)); del Lz; vals[k] = (v[:Bs[-1]], v[Bs[-1]:])
        for j, B in enumerate(Bs):
            X = Xall[:B]; D = dist(X, X); Dq = dist(Xq, X)
            for k in resp:
                nu = resp[k]; cf = cho_factor(matern(D, nu) + 1e-10 * np.eye(B)); y = vals[k][0][:B]; yq = vals[k][1]
                pred = matern(Dq, nu) @ cho_solve(cf, y); err[k][rec, j] = np.mean((pred - yq) ** 2) / np.var(yq)
    with open("complexity_curves_results.txt", "a") as f:
        for k in resp:
            e = np.median(err[k], 0); f.write(f"N={N} {k}: B " + " ".join(str(b) for b in Bs) + " errors " + " ".join(f"{x:.2e}" for x in e) + f"  ({time.time() - t0:.0f} s)\n")
    print(f"N={N} done in {time.time() - t0:.0f} s", flush=True)
if __name__ == "__main__":
    run(int(sys.argv[1]))
