"""
A smoothness term that follows the clouds, lambda(x) = lambda0 pbar(x) Sigma(x)^m, against the global lambda of Eq. (16): one component, a density varying by a factor 9.

Periodic grid of 1024 nodes on [-1, 1). Density of the contexts p(x) proportional to 1 + 0.8 sin(pi x). Response: a Gaussian field of Matern index nu, length 0.3, unit variance,
exact on the grid (the periodic covariance from its spectrum); B samples at nodes drawn with the density, error 1e-4; error on 2000 new contexts drawn with the density, relative to the variance. Clouds measured on the
training set (Voronoi cells, second moment (a^2 - ab + b^2)/3, each node taking the cloud of its nearest sample) and their density pbar, Eq. (14).
Prior precision: beta [ D1' diag(pbar Sigma) D1 + Dm' diag(lambda) Dm ] (D the differences of order 1 and m), the level held by a small multiple of the identity:
  global   lambda = lambda0 at every node;
  clouds   lambda(x) = lambda0 pbar(x) Sigma(x)^m, the variation of the clouds carried to the smoothness term;
  matern   the prior of the response.
m in {1, 2, 3} and lambda0 by the evidence, beta and the noise as before.
Usage: python3 make_lambda_local_test.py nu
"""
import sys, numpy as np
def matern(d, nu, ell=0.3):
    d = np.abs(d) / ell
    if nu == 0.5: return np.exp(-d)
    if nu == 1.5: a = np.sqrt(3) * d; return (1 + a) * np.exp(-a)
    a = np.sqrt(5) * d; return (1 + a + a * a / 3) * np.exp(-a)
def evidence(K, tr, te, y):
    Kt = K[np.ix_(tr, tr)]; ev, V = np.linalg.eigh(0.5 * (Kt + Kt.T)); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = V.T @ y; B = len(y); best = (np.inf, None)
    for r in 10.0 ** np.arange(-14, 2.1, 0.5):
        md = ev + r; s2 = np.sum(Vy ** 2 / md) / B; nl = 0.5 * B * np.log(s2) + 0.5 * np.sum(np.log(md))
        if nl < best[0]: best = (nl, r)
    return best[0], K[np.ix_(te, tr)] @ (V @ (Vy / (ev + best[1])))
def run(nu, reps=3):
    n = 1024; x = -1 + 2 * np.arange(n) / n; h = 2.0 / n
    p = 1 + 0.8 * np.sin(np.pi * x); p /= p.sum() * h
    kk = 2 * np.pi * np.fft.fftfreq(n, d=h); Sk = (2 * nu / 0.3 ** 2 + kk ** 2) ** (-(nu + 0.5)); Sk = Sk / Sk.sum()
    kern = np.real(np.fft.ifft(Sk)) * n; idx = (np.arange(n)[:, None] - np.arange(n)[None, :]) % n; Ktrue = kern[idx]   # the periodic Matern, from its spectrum
    Lt = np.linalg.cholesky(Ktrue + 1e-10 * np.eye(n))
    I = np.eye(n); D1 = (np.roll(I, -1, 1) - I) / h
    Dm = {1: D1, 2: D1 @ D1, 3: D1 @ D1 @ D1}
    Bs = [50, 100, 200, 400]; res = {k: np.zeros((reps, len(Bs))) for k in ("global", "clouds", "matern")}; picks = {"global": [], "clouds": []}
    for rep in range(reps):
        rng = np.random.default_rng(17 + 3 * rep + int(10 * nu)); f = Lt @ rng.standard_normal(n); f = (f - f.mean()) / f.std()
        for j, B in enumerate(Bs):
            tr = np.unique(rng.choice(n, size=B, replace=False, p=p * h)); te = rng.choice(n, size=2000, p=p * h); y = f[tr] + 1e-4 * rng.standard_normal(len(tr))
            xs = x[tr]; gaps = np.diff(np.r_[xs, xs[0] + 2]); a = np.r_[gaps[-1], gaps[:-1]] / 2; b = gaps / 2; s2t = (a * a - a * b + b * b) / 3
            dd = np.abs(x[:, None] - xs[None, :]); dd = np.minimum(dd, 2 - dd); near = dd.argmin(1); Sig = s2t[near]
            pbar = (np.exp(-0.5 * dd ** 2 / s2t[None, :]) / np.sqrt(2 * np.pi * s2t[None, :])).mean(1)
            A1 = D1.T @ (pbar * Sig)[:, None] * 1.0
            A1 = D1.T @ np.diag(pbar * Sig) @ D1
            for kind in ("global", "clouds"):
                best = (np.inf, None, None)
                for m in (1, 2, 3):
                    w = np.ones(n) if kind == "global" else pbar * Sig ** m
                    w = w / w.mean()
                    Am = Dm[m].T @ np.diag(w) @ Dm[m]
                    for l0 in 10.0 ** np.arange(-12, 3.1, 1.0):
                        P = A1 + l0 * Am + 1e-8 * np.trace(A1) / n * I
                        K = np.linalg.inv(P); nl, pred = evidence(K, tr, te, y)
                        if nl < best[0]: best = (nl, np.mean((pred - f[te]) ** 2), (m, l0))
                res[kind][rep, j] = best[1]; picks[kind].append(best[2][0])
            res["matern"][rep, j] = np.mean((evidence(Ktrue, tr, te, y)[1] - f[te]) ** 2)
    lb = np.log(Bs); print(f"nu={nu}: predicted slope {-2*nu:.1f}; degree chosen, global {np.bincount(picks['global'], minlength=4)[1:]}, clouds {np.bincount(picks['clouds'], minlength=4)[1:]} (m = 1, 2, 3)")
    for key, v in res.items():
        e = np.median(v, 0); sl = np.polyfit(lb[-3:], np.log(e[-3:]), 1)[0]
        print(f"   {key:7s} slope {sl:6.2f} | errors " + " ".join(f"{q:.1e}" for q in e) + " | ratio to matern " + " ".join(f"{q:.2f}" for q in e / np.median(res['matern'], 0)), flush=True)
if __name__ == "__main__":
    run(float(sys.argv[1]))
