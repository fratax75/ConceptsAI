"""
The prior of the resolution of the training set, Eq. (R-planck) of Section 4.1 (working): learning curves against the field and smoothness terms.

Everything on a periodic grid of n nodes per side on [0, 2) in N = 1 or 2 components. The response: a Gaussian field of Matern spectrum of index nu, length 0.3,
drawn on the grid by spectral synthesis. B samples at random nodes, with an error 1e-5; the error on new contexts is measured on 2000 other nodes, relative to the
variance of the response. Priors, each with a variance C(k) per mode (the level, k = 0, given a variance of 100 times the largest of the others), the overall
scale and the noise fixed by the evidence:
  planck      C = 1/(exp(sigma^2 k^2/2) - 1), sigma^2 the second moment of the clouds, (2/B)^2/12 for one component, (4/B)/(4 pi) for two: no lambda, no m;
  planck c    the same with sigma = c sigma_cloud, c chosen by the evidence among 0.5 to 32;
  field+sm    C = 1/(w k^2 + lambda k^(2m)), w the cloud, m in {1, 2, 3} (m > N/2) and lambda by the evidence (Section 4);
  matern      the prior of the response itself (the best a Gaussian prior can do).
Printed: the errors against B and the slopes of their logarithms.
Usage: python3 make_planck_test.py N nu
"""
import sys, numpy as np
def grid(N, n):
    k1 = 2 * np.pi * np.fft.fftfreq(n, d=2.0 / n)
    if N == 1: return k1 ** 2
    return k1[:, None] ** 2 + k1[None, :] ** 2
def kernel_from_C(C):
    return np.real(np.fft.ifftn(C))                                   # covariance between nodes, as a function of their difference
def run(N, nu, reps=3):
    n = 4096 if N == 1 else 128; K2 = grid(N, n); M = K2.size; ell = 0.3
    Smat = (2 * nu / ell ** 2 + K2) ** (-(nu + N / 2.0)); Smat = Smat / Smat.mean()
    Bs = [50, 100, 200, 400, 800, 1600] if N == 1 else [100, 200, 400, 800]
    res = {k: np.zeros((reps, len(Bs))) for k in ("planck", "planck c", "field+sm", "matern")}; cpick = []
    for rep in range(reps):
        rng = np.random.default_rng(97 * N + int(10 * nu) + rep)
        W = rng.standard_normal(K2.shape) + 1j * rng.standard_normal(K2.shape)
        f = np.real(np.fft.ifftn(np.sqrt(Smat) * W)); f = (f - f.mean()) / f.std(); flat = f.ravel()
        perm = rng.permutation(M); test = perm[:2000]
        coords = np.array(np.unravel_index(np.arange(M), K2.shape)).T
        for j, B in enumerate(Bs):
            tr = perm[2000:2000 + B]; y = flat[tr] + 1e-5 * rng.standard_normal(B)
            sig2 = (2.0 / B) ** 2 / 12 if N == 1 else (4.0 / B) / (4 * np.pi)
            def C_planck(s2):
                x = s2 * K2 / 2; C = np.where(x > 0, 1 / np.expm1(np.maximum(x, 1e-300)), 0.0); C[(0,) * N] = 100 * C[C > 0].max(); return C
            def fit(C):
                kern = kernel_from_C(C).ravel()
                d = (coords[tr][:, None, :] - coords[tr][None, :, :]) % n; idx = np.ravel_multi_index(tuple(d[..., a] for a in range(N)), K2.shape)
                Kt = kern[idx]; Kt = 0.5 * (Kt + Kt.T)
                dq = (coords[test][:, None, :] - coords[tr][None, :, :]) % n; iq = np.ravel_multi_index(tuple(dq[..., a] for a in range(N)), K2.shape); Kq = kern[iq]
                ev, V = np.linalg.eigh(Kt); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = V.T @ y; best = (np.inf, None)
                for r in 10.0 ** np.arange(-12, 2.1, 0.5):                         # r = noise / scale; the scale in closed form
                    md = ev + r; s2 = np.sum(Vy ** 2 / md) / B; lev = -0.5 * B * np.log(s2) - 0.5 * np.sum(np.log(md))
                    if -lev < best[0]: best = (-lev, r)
                r = best[1]; pred = Kq @ (V @ (Vy / (ev + r))); return best[0], np.mean((pred - flat[test]) ** 2)
            res["planck"][rep, j] = fit(C_planck(sig2))[1]
            bestc = min(((fit(C_planck(sig2 * c * c)), c) for c in (0.5, 1, 2, 4, 8, 16, 32)), key=lambda t: t[0][0]); res["planck c"][rep, j] = bestc[0][1]; cpick.append(bestc[1])
            w = sig2; bf = (np.inf, None)
            for m in (1, 2, 3):
                if m <= N / 2: continue
                for lam in [0.0] + list(w * 10.0 ** np.arange(-8, 3.1, 1.0)):
                    if lam == 0.0 and m > 1: continue
                    with np.errstate(divide="ignore"):
                        Cf = np.where(K2 > 0, 1 / (w * K2 + lam * K2 ** m), 0.0)
                    if not np.isfinite(Cf).all() or Cf.max() == 0: continue
                    Cf[(0,) * N] = 100 * Cf[K2 > 0].max(); e = fit(Cf)
                    if e[0] < bf[0]: bf = e
            res["field+sm"][rep, j] = bf[1]
            Cm = Smat.copy(); res["matern"][rep, j] = fit(Cm)[1]
    lb = np.log(Bs); print(f"N={N} nu={nu}: predicted slope {-2*nu/N:.2f}; width factor chosen by the evidence, median {np.median(cpick)}")
    for k, v in res.items():
        e = np.median(v, 0); sl = np.polyfit(lb[-3:], np.log(e[-3:]), 1)[0]
        print(f"   {k:9s} slope {sl:6.2f} | errors " + " ".join(f"{x:.1e}" for x in e), flush=True)
if __name__ == "__main__":
    run(int(sys.argv[1]), float(sys.argv[2]))
