"""
The prior of the graph of the clouds, Eq. (R-planck) of Section 4.1 (working), on the training set itself, with no grid: learning curves in one component.

Density of the contexts p(x) proportional to 1 + 0.8 sin(pi x) on [-1, 1] (a factor 9). Response: a Gaussian field of Matern index nu, length 0.3, unit variance, drawn
exactly at the B samples and T = 500 new contexts, both drawn with the density; error of the responses 1e-4. The nodes are the samples and the new contexts. The clouds:
the Voronoi cell of each sample among the samples, of second moment (a^2 - ab + b^2)/3 (gaps 2a, 2b); a new context takes the cloud of its nearest sample. The density of
the clouds pbar, Eq. (14), at every node. Quadrature weight of a node v = 1/(n pbar), n the number of nodes. Overlap W_ij = (pbar_i + pbar_j)/2 N(x_i - x_j; (Sigma_i + Sigma_j)/2),
r_i = sum_j W_ij v_j, and the covariance between nodes C = (VR - VWV)^-1 VWV (VR)^-1, equal to (VR - VWV)^-1 - (VR)^-1 without its cancellation (the scale s^2/B left to the evidence, the level held by 1e-6 VR).
Priors (the overall scale and the noise by the evidence in all): graph (no free parameter); graph c (clouds scaled by c^2, c by the evidence among 0.5 to 8);
uniform (the stationary C(k) = 1/(exp(sigma^2 k^2/2) - 1), sigma^2 the mean measured moment); matern (the prior of the response).
Usage: python3 make_planck_graph_test.py nu
"""
import sys, numpy as np
def matern(d, nu, ell=0.3):
    d = np.abs(d) / ell
    if nu == 0.5: return np.exp(-d)
    if nu == 1.5: a = np.sqrt(3) * d; return (1 + a) * np.exp(-a)
    a = np.sqrt(5) * d; return (1 + a + a * a / 3) * np.exp(-a)
def evidence_fit(K, B, y):
    Kt = K[:B, :B]; ev, Vv = np.linalg.eigh(0.5 * (Kt + Kt.T)); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = Vv.T @ y; best = (np.inf, None)
    for r in 10.0 ** np.arange(-14, 2.1, 0.5):
        md = ev + r; s2 = np.sum(Vy ** 2 / md) / B; nl = 0.5 * B * np.log(s2) + 0.5 * np.sum(np.log(md))
        if nl < best[0]: best = (nl, r)
    return best[0], K[B:, :B] @ (Vv @ (Vy / (ev + best[1])))
def bose_kernel(s2):
    L = 8.0; m = 2 ** 16; h = L / m; k = 2 * np.pi * np.fft.fftfreq(m, d=h)
    C = np.where(k != 0, 1 / np.expm1(np.minimum(s2 * k * k / 2, 700)), 0.0); C[0] = 100 * C[1:].max()
    ker = np.real(np.fft.ifft(C)) / h; d = np.arange(m // 2) * h; return d, ker[: m // 2]
def run(nu, reps=2, T=500):
    Bs = [100, 200, 400, 800, 1600]; res = {k: np.zeros((reps, len(Bs))) for k in ("graph", "graph c", "uniform", "matern")}; cs = []
    pdf = lambda x: (1 + 0.8 * np.sin(np.pi * x))
    for rep in range(reps):
        rng = np.random.default_rng(11 + 5 * rep + int(10 * nu))
        def draw(m):
            out = []
            while len(out) < m:
                z = rng.uniform(-1, 1, 4 * m); out += list(z[rng.uniform(0, 1.8, 4 * m) < pdf(z)])
            return np.array(out[:m])
        for j, B in enumerate(Bs):
            xs = np.sort(draw(B)); xq = draw(T); X = np.r_[xs, xq]; n = len(X)
            f = np.linalg.cholesky(matern(X[:, None] - X[None, :], nu) + 1e-10 * np.eye(n)) @ rng.standard_normal(n)
            y = f[:B] + 1e-4 * rng.standard_normal(B); fq = f[B:]
            gaps = np.diff(xs); a = np.r_[gaps[0], gaps] / 2; b = np.r_[gaps, gaps[-1]] / 2; s2t = (a * a - a * b + b * b) / 3
            near = np.abs(X[:, None] - xs[None, :]).argmin(1); s2n = s2t[near]
            pbar = (np.exp(-0.5 * (X[:, None] - xs[None, :]) ** 2 / s2t[None, :]) / np.sqrt(2 * np.pi * s2t[None, :])).mean(1)
            v = 1.0 / (n * pbar)
            def graph_cov(c):
                s2 = s2n * c * c; sij = 0.5 * (s2[:, None] + s2[None, :])
                W = 0.5 * (pbar[:, None] + pbar[None, :]) * np.exp(-0.5 * (X[:, None] - X[None, :]) ** 2 / sij) / np.sqrt(2 * np.pi * sij)
                r = W @ v; VR = v * r; M = np.diag(VR) - (v[:, None] * W * v[None, :]) + 1e-6 * np.diag(VR)
                VWV = v[:, None] * W * v[None, :]; Cm = np.linalg.solve(M, VWV) / VR[None, :]; return 0.5 * (Cm + Cm.T)   # (R - W)^-1 W R^-1, no subtraction
            ev = lambda K: (lambda t: (t[0], np.mean((t[1] - fq) ** 2)))(evidence_fit(K, B, y))
            res["graph"][rep, j] = ev(graph_cov(1.0))[1]
            fits = [(ev(graph_cov(c)), c) for c in (0.5, 1, 2, 4, 8)]; best = min(fits, key=lambda t: t[0][0]); res["graph c"][rep, j] = best[0][1]; cs.append(best[1])
            d, ker = bose_kernel(s2t.mean()); Ku = np.interp(np.abs(X[:, None] - X[None, :]), d, ker); res["uniform"][rep, j] = ev(Ku)[1]
            res["matern"][rep, j] = ev(matern(X[:, None] - X[None, :], nu))[1]
            print(f"   (nu={nu} rep {rep} B={B} done)", file=sys.stderr, flush=True)
    lb = np.log(Bs); print(f"nu={nu}: predicted slope {-2*nu:.1f}; temperature factor chosen by the evidence, median {np.median(cs)}")
    for key, vv in res.items():
        e = np.median(vv, 0); sl = np.polyfit(lb[-3:], np.log(e[-3:]), 1)[0]
        print(f"   {key:8s} slope {sl:6.2f} | errors " + " ".join(f"{q:.1e}" for q in e) + " | ratio to matern " + " ".join(f"{q:.1f}" for q in e / np.median(res['matern'], 0)), flush=True)
if __name__ == "__main__":
    run(float(sys.argv[1]))
