"""
The prior of the clouds as a sum over walks from cloud to cloud, C = n0 sum_{m>=1} N(d; m sigma^2) (Section 4.1, working), knitted where the clouds vary:
learning curves in one component, with no grid and no quadrature.

Density of the contexts p(x) proportional to 1 + 0.8 sin(pi x) on [-1, 1] (a factor 9). Response: a Gaussian field of Matern index nu, length 0.3, unit variance, drawn exactly
at the B samples and T = 500 new contexts, both drawn with the density; error 1e-4. Clouds: the Voronoi cell of each sample among the samples, second moment
(a^2 - ab + b^2)/3; a new context takes the cloud of its nearest sample; density of the clouds pbar, Eq. (14), and n0 proportional to 1/pbar at every point.
Covariance between two points: sqrt(n0_x n0_y) K(d; (sigma_x^2 + sigma_y^2)/2), K(d; s2) = sum_{m>=1} (2 pi m s2)^-1/2 exp(-d^2/(2 m s2)), the first 50 terms summed and the
rest by the integral from 50.5 to M + 1/2, M = 16/s2 (walks across the context; the constant they add is the level, held by the evidence).
Priors (the overall scale and the noise by the evidence in all): series (no free parameter); series c (clouds scaled by c^2, c by the evidence among 0.5 to 8);
uniform (the same series with one cloud, the mean, and n0 constant); matern (the prior of the response).
Usage: python3 make_planck_series_test.py nu
"""
import sys, numpy as np
from scipy.special import erfc
def matern(d, nu, ell=0.3):
    d = np.abs(d) / ell
    if nu == 0.5: return np.exp(-d)
    if nu == 1.5: a = np.sqrt(3) * d; return (1 + a) * np.exp(-a)
    a = np.sqrt(5) * d; return (1 + a + a * a / 3) * np.exp(-a)
def bose_series(d, s2, m0=50):
    K = np.zeros_like(d)
    for m in range(1, m0 + 1): K += np.exp(-d * d / (2 * m * s2)) / np.sqrt(2 * np.pi * m * s2)
    a = d * d / (2 * s2); M = 16.0 / s2
    G = lambda mm: 2 * np.sqrt(mm) * np.exp(-a / mm) - 2 * np.sqrt(np.pi * a) * erfc(np.sqrt(a / mm))
    K += (G(M + 0.5) - G(m0 + 0.5)) / np.sqrt(2 * np.pi * s2)
    return K
def evidence_fit(K, B, y):
    Kt = K[:B, :B]; ev, Vv = np.linalg.eigh(0.5 * (Kt + Kt.T)); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = Vv.T @ y; best = (np.inf, None)
    for r in 10.0 ** np.arange(-14, 2.1, 0.5):
        md = ev + r; s2 = np.sum(Vy ** 2 / md) / B; nl = 0.5 * B * np.log(s2) + 0.5 * np.sum(np.log(md))
        if nl < best[0]: best = (nl, r)
    return best[0], K[B:, :B] @ (Vv @ (Vy / (ev + best[1])))
def run(nu, reps=2, T=500, Bs=(100, 200, 400, 800, 1600), out=None):
    Bs = list(Bs); res = {k: np.zeros((reps, len(Bs))) for k in ("series", "series c", "uniform", "matern")}; cs = []
    pdf = lambda x: (1 + 0.8 * np.sin(np.pi * x))
    for rep in range(reps):
        rng = np.random.default_rng(11 + 5 * rep + int(10 * nu))
        def draw(m):
            out = []
            while len(out) < m:
                z = rng.uniform(-1, 1, 4 * m); out += list(z[rng.uniform(0, 1.8, 4 * m) < pdf(z)])
            return np.array(out[:m])
        for j, B in enumerate(Bs):
            xs = np.sort(draw(B)); xq = draw(T); X = np.r_[xs, xq]; n = len(X); D = np.abs(X[:, None] - X[None, :])
            f = np.linalg.cholesky(matern(D, nu) + 1e-10 * np.eye(n)) @ rng.standard_normal(n)
            y = f[:B] + 1e-4 * rng.standard_normal(B); fq = f[B:]
            gaps = np.diff(xs); a = np.r_[gaps[0], gaps] / 2; b = np.r_[gaps, gaps[-1]] / 2; s2t = (a * a - a * b + b * b) / 3
            near = np.abs(X[:, None] - xs[None, :]).argmin(1); s2n = s2t[near]
            pbar = (np.exp(-0.5 * (X[:, None] - xs[None, :]) ** 2 / s2t[None, :]) / np.sqrt(2 * np.pi * s2t[None, :])).mean(1); n0 = 1 / pbar
            ev = lambda K: (lambda t: (t[0], np.mean((t[1] - fq) ** 2)))(evidence_fit(K, B, y))
            def series_cov(c): return np.sqrt(n0[:, None] * n0[None, :]) * bose_series(D, c * c * 0.5 * (s2n[:, None] + s2n[None, :]))
            res["series"][rep, j] = ev(series_cov(1.0))[1]
            fits = [(ev(series_cov(c)), c) for c in (0.5, 1, 2, 4, 8)]; best = min(fits, key=lambda t: t[0][0]); res["series c"][rep, j] = best[0][1]; cs.append(best[1])
            res["uniform"][rep, j] = ev(bose_series(D, s2t.mean()))[1]
            res["matern"][rep, j] = ev(matern(D, nu))[1]
            if out: open(out, "a").write(f"{nu} {rep} {B} " + " ".join(f"{res[k][rep, j]:.6e}" for k in res) + f" {best[1]}\n")
    lb = np.log(Bs); print(f"nu={nu}: predicted slope {-2*nu:.1f}; temperature factor chosen by the evidence, median {np.median(cs)}")
    for key, vv in res.items():
        e = np.median(vv, 0); sl = np.polyfit(lb[-3:], np.log(e[-3:]), 1)[0]
        print(f"   {key:8s} slope {sl:6.2f} | errors " + " ".join(f"{q:.1e}" for q in e) + " | ratio to matern " + " ".join(f"{q:.1f}" for q in e / np.median(res['matern'], 0)), flush=True)
if __name__ == "__main__":
    if len(sys.argv) > 2: run(float(sys.argv[1]), Bs=[int(sys.argv[2])], out=sys.argv[3])
    else: run(float(sys.argv[1]))
