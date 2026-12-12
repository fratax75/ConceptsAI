"""
The prior of the resolution of the training set with a density and clouds that vary over the context (Section 4.1, working): learning curves in one component.

Grid of n nodes on [-1, 1]. Density of the contexts p(x) proportional to 1 + 0.8 sin(pi x / 1.0) (from 0.2 to 1.8, a factor 9). Response: a Gaussian field of Matern
index nu, length 0.3, unit variance, drawn exactly on the grid; B samples at nodes drawn with the density, error 1e-4; error on 2000 new contexts drawn with the
density, relative to the variance. The clouds are measured on the training set: the Voronoi cell of each sample (its gaps to its neighbours a, b), of second moment
(a^2 - ab + b^2)/3; the density of the clouds pbar(x) = (1/B) sum_t N(x; x_t, Sigma_t), Eq. (14); the cloud at each node that of the nearest sample.
Priors (the overall scale and the noise by the evidence in all):
  local      C = (s^2/B)[(R - W)^-1 - R^-1], W_ij = h (pbar_i + pbar_j)/2 N(x_i - x_j; (Sigma_i + Sigma_j)/2), R its row sums: the relation A = n0^-1 (S^-1 - 1)
             with S = R^-1 W, symmetric and positive (the inverse Laplacian of the graph of the clouds, less its diagonal);
  local c    the same with every cloud scaled by c^2, c chosen by the evidence among 0.5 to 8;
  uniform    the stationary prior C(k) = 1/(exp(sigma^2 k^2 / 2) - 1) with sigma^2 the mean of the measured second moments;
  matern     the prior of the response itself.
Usage: python3 make_planck_local_test.py nu
"""
import sys, numpy as np
def matern_cov(x, nu, ell=0.3):
    d = np.abs(x[:, None] - x[None, :]) / ell
    if nu == 0.5: return np.exp(-d)
    if nu == 1.5: a = np.sqrt(3) * d; return (1 + a) * np.exp(-a)
    a = np.sqrt(5) * d; return (1 + a + a * a / 3) * np.exp(-a)
def evidence_fit(K, tr, te, y):
    Kt = K[np.ix_(tr, tr)]; Kt = 0.5 * (Kt + Kt.T); ev, V = np.linalg.eigh(Kt); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = V.T @ y; B = len(y); best = (np.inf, None)
    for r in 10.0 ** np.arange(-14, 2.1, 0.5):
        md = ev + r; s2 = np.sum(Vy ** 2 / md) / B; nl = 0.5 * B * np.log(s2) + 0.5 * np.sum(np.log(md))
        if nl < best[0]: best = (nl, r)
    r = best[1]; pred = K[np.ix_(te, tr)] @ (V @ (Vy / (ev + r))); return best[0], pred
def run(nu, reps=3):
    n = 1200; x = np.linspace(-1, 1, n); h = x[1] - x[0]
    p = 1 + 0.8 * np.sin(np.pi * x); p /= p.sum() * h
    Ktrue = matern_cov(x, nu); Lt = np.linalg.cholesky(Ktrue + 1e-10 * np.eye(n))
    Bs = [25, 50, 100, 200]; res = {k: np.zeros((reps, len(Bs))) for k in ("local", "local c", "uniform", "matern")}; cs = []
    k = 2 * np.pi * np.fft.fftfreq(2 * n, d=h); K2 = k ** 2
    for rep in range(reps):
        rng = np.random.default_rng(31 + 7 * rep + int(10 * nu)); f = Lt @ rng.standard_normal(n); f = (f - f.mean()) / f.std()
        for j, B in enumerate(Bs):
            tr = np.unique(rng.choice(n, size=B, replace=False, p=p * h)); Bq = len(tr)
            te = rng.choice(n, size=2000, replace=True, p=p * h); y = f[tr] + 1e-4 * rng.standard_normal(Bq)
            xs = x[tr]; gaps = np.diff(xs); a = np.r_[gaps[0], gaps] / 2; b = np.r_[gaps, gaps[-1]] / 2
            sig2_t = (a * a - a * b + b * b) / 3
            near = np.clip(np.searchsorted(xs, x), 1, Bq - 1); near = np.where(np.abs(x - xs[near - 1]) < np.abs(x - xs[near]), near - 1, near)
            sig2_x = sig2_t[near]
            pbar = (np.exp(-0.5 * (x[:, None] - xs[None, :]) ** 2 / sig2_t[None, :]) / np.sqrt(2 * np.pi * sig2_t[None, :])).mean(1)
            def local_cov(c):
                s2x = sig2_x * c * c; sij = 0.5 * (s2x[:, None] + s2x[None, :])
                W = h * 0.5 * (pbar[:, None] + pbar[None, :]) * np.exp(-0.5 * (x[:, None] - x[None, :]) ** 2 / sij) / np.sqrt(2 * np.pi * sij)
                R = W.sum(1); M = np.diag(R) - W + 1e-6 * np.diag(R)            # Laplacian of the graph of the clouds, the level held by 1e-6
                Cm = np.linalg.inv(M) - np.diag(1 / R); return 0.5 * (Cm + Cm.T)   # C = (s^2/B)[(R - W)^-1 - R^-1], the scale left to the evidence
            def eval_cov(Cm):
                nl, pred = evidence_fit(Cm, tr, te, y); return nl, np.mean((pred - f[te]) ** 2)
            res["local"][rep, j] = eval_cov(local_cov(1.0))[1]
            fits = [(eval_cov(local_cov(c)), c) for c in (0.5, 1, 2, 4, 8)]; best = min(fits, key=lambda t: t[0][0]); res["local c"][rep, j] = best[0][1]; cs.append(best[1])
            s2u = sig2_t.mean(); Ck = np.where(K2 > 0, 1 / np.expm1(np.minimum(s2u * K2 / 2, 700)), 0.0); Ck[0] = 100 * Ck[1:].max()
            kern = np.real(np.fft.ifft(Ck)); idx = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :]); Cu = kern[idx]
            res["uniform"][rep, j] = eval_cov(Cu)[1]
            res["matern"][rep, j] = eval_cov(Ktrue)[1]
    lb = np.log(Bs); print(f"nu={nu}: predicted slope {-2*nu:.1f}; temperature factor chosen by the evidence, median {np.median(cs)}")
    for key, v in res.items():
        e = np.median(v, 0); sl = np.polyfit(lb[-3:], np.log(e[-3:]), 1)[0]
        print(f"   {key:8s} slope {sl:6.2f} | errors " + " ".join(f"{q:.1e}" for q in e) + " | ratio to matern " + " ".join(f"{q:.1f}" for q in e / np.median(res['matern'], 0)), flush=True)
if __name__ == "__main__":
    run(float(sys.argv[1]))
