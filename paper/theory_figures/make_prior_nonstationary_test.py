"""
Projecting the prior regionally when it varies across the context (working note).

Two components on [-1, 1]^2. The response is a Gaussian field of non-stationary Matern 3/2 covariance (Paciorek and Schervish), with local lengths
l1(x), l2(x) changing smoothly across x1 = 0: on the left (0.15, 1.5), on the right (1.5, 0.15), the transition tanh(x1/0.1); variance 1, drawn exactly.
Samples: 35% Gaussian around (-0.5, 0), 35% around (0.5, 0), standard deviation 0.2, 30% uniform. Sparse bands: |x2| > 0.6.
Priors, Matern 3/2 with a nugget, each predicting with all samples:
  iso        isotropic, by the evidence on all samples;
  global     anisotropic, one prior by the evidence on all samples;
  own        in each half, anisotropic by the evidence on that half's band only, predicting from that half's samples (margin 0.2);
  projected  in each half, anisotropic by the evidence on that half's dense centre (within 0.3 of it), predicting that half's band from that
             half's samples (margin 0.2);
Every prior predicts with a nugget of at least 1e-4 of its variance.
  true       the non-stationary covariance of the response.
Error on 600 new contexts in the bands (300 per half), relative to the variance.
Usage: python3 make_prior_nonstationary_test.py B
"""
import sys, numpy as np
sys.argv_saved = list(sys.argv); sys.argv = ["x"]
exec(open("make_prior_projection_test.py").read().split("if __name__")[0])
sys.argv = sys.argv_saved
from scipy.linalg import cho_factor, cho_solve
FLOOR = 1e-4                                                        # nugget floor, relative to the variance of the prior, for every prior
def predict(X, y, Xq, ell, s2, n2):
    n2 = max(n2, FLOOR * s2); cf = cho_factor(k32(X, X, ell, s2) + n2 * np.eye(len(X))); return k32(Xq, X, ell, s2) @ cho_solve(cf, y)
def lengths(X):
    w = 0.5 * (1 + np.tanh(X[:, 0] / 0.1)); l1 = 0.15 * (1 - w) + 1.5 * w; l2 = 1.5 * (1 - w) + 0.15 * w; return np.c_[l1, l2]
def k_ns(X, Y):
    LX, LY = lengths(X) ** 2, lengths(Y) ** 2; S = 0.5 * (LX[:, None, :] + LY[None, :, :])
    pref = (np.prod(LX, 1)[:, None] ** 0.25) * (np.prod(LY, 1)[None, :] ** 0.25) / np.sqrt(np.prod(S, -1))
    Q = (((X[:, None, :] - Y[None, :, :]) ** 2) / S).sum(-1); a = np.sqrt(3 * Q); return pref * (1 + a) * np.exp(-a)
def band(M, rng, side):
    out = []
    while len(out) < M:
        Z = rng.uniform(-1, 1, (8 * M, 2)); Z = Z[(np.abs(Z[:, 1]) > 0.6) & ((Z[:, 0] < 0) if side == "L" else (Z[:, 0] > 0))]; out += list(Z)
    return np.array(out[:M])
def run(B, nrep=3):
    nbs = []; errs = {k: [] for k in ("iso", "global", "own", "projected", "true")}; learned = {"global": [], "projL": [], "projR": [], "ownL": [], "ownR": []}
    for rep in range(nrep):
        rng = np.random.default_rng(7000 + B + rep); n1 = int(0.35 * B)
        X = np.r_[np.clip(rng.normal([-0.5, 0], 0.2, (n1, 2)), -0.999, 0.999), np.clip(rng.normal([0.5, 0], 0.2, (n1, 2)), -0.999, 0.999), rng.uniform(-1, 1, (B - 2 * n1, 2))]
        QL, QR = band(300, rng, "L"), band(300, rng, "R"); Xq = np.r_[QL, QR]; Z = np.r_[X, Xq]
        f = np.linalg.cholesky(k_ns(Z, Z) + 1e-8 * np.eye(len(Z))) @ rng.standard_normal(len(Z)); y = f[:B] + 1e-3 * rng.standard_normal(B); fq = f[B:]
        def err(pred): return np.mean((pred - fq) ** 2) / np.var(fq)
        p = fit(X, y, True, rng); errs["iso"].append(err(predict(X, y, Xq, *p)))
        p = fit(X, y, False, rng); errs["global"].append(err(predict(X, y, Xq, *p))); learned["global"].append(p[0])
        preds = {"own": [], "projected": []}
        for side, Q, c in (("L", QL, [-0.5, 0]), ("R", QR, [0.5, 0])):
            inb = (np.abs(X[:, 1]) > 0.6) & ((X[:, 0] < 0) if side == "L" else (X[:, 0] > 0)); inc = np.linalg.norm(X - c, axis=1) < 0.3
            po = fit(X[inb], y[inb], False, rng); pp = fit(X[inc], y[inc], False, rng)
            half = (X[:, 0] < 0.2) if side == "L" else (X[:, 0] > -0.2)            # the region of the prior, with a margin
            preds["own"].append(predict(X[half], y[half], Q, *po)); preds["projected"].append(predict(X[half], y[half], Q, *pp))
            learned["own" + side].append(po[0]); learned["proj" + side].append(pp[0])
        errs["own"].append(err(np.r_[preds["own"][0], preds["own"][1]])); errs["projected"].append(err(np.r_[preds["projected"][0], preds["projected"][1]]))
        cf = cho_factor(k_ns(X, X) + FLOOR * np.eye(B)); errs["true"].append(err(k_ns(Xq, X) @ cho_solve(cf, y)))
        nbs.append(int(((np.abs(X[:, 1]) > 0.6) & (X[:, 0] < 0)).sum()))
    med = {k: np.median(v) for k, v in errs.items()}; L = {k: np.median(np.array(v), 0) for k, v in learned.items()}
    print(f"B={B} (samples in each band, median {int(np.median(nbs))}): error in the bands: " + " | ".join(f"{k} {med[k]:.3f}" for k in errs)
          + " || lengths: " + " | ".join(f"{k} ({v[0]:.2f}, {v[1]:.2f})" for k, v in L.items()), flush=True)
if __name__ == "__main__":
    run(int(sys.argv[1]))
