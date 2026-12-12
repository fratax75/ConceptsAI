"""
Point 2 end to end (Section 5, working): records z = w x + e with fixed footprints; the next-step pretext game finds the context, a new sample is read by one projection, and the field
learns the response on the context read.

Ring of M = 200 pixels; three components x_a(t+1) = 0.95 x_a(t) + u_a(t), unit variance, each imprinting a Gaussian bump of width 4 at pixels 40, 100, 160, of energy s against a white
background of unit variance; no frame. Pretext: the predictor C(t+1,t) C(t,t)^-1 from 4000 unlabelled steps, its eigenvectors above the noise edge orthonormalised into U; a sample is read
as c = U' z. Supervised: B labelled samples of an independent run, response F = sin(1.5 x1) + 0.5 x2 x3 with error 1e-3, 1000 new samples, relative error. Fields (squared exponential,
lengths, scale and noise by the evidence): truth (on x) and read (on c, a length per coordinate). Predicted floor of the read field: the error of reading, of covariance about
(1 + s)^-1 per component (the Wiener reading with unit prior and background), carried by the gradient of the response, <|grad F|^2>/(1+s) relative to the variance of F.
Usage: python3 make_point2_test.py energy
"""
import numpy as np, sys
from scipy.optimize import minimize
S_EN = float(sys.argv[1]); M, N = 200, 3; pix = np.arange(M)
def bump(c):
    d = (pix - c + M / 2) % M - M / 2; return np.exp(-0.5 * d ** 2 / 16.0)
W = np.stack([bump(c) for c in (40, 100, 160)], 1); W = W / np.linalg.norm(W, axis=0) * np.sqrt(S_EN)
def series(T, rng):
    x = np.zeros((T, N)); x[0] = rng.standard_normal(N)
    for t in range(T - 1): x[t + 1] = 0.95 * x[t] + np.sqrt(1 - 0.95 ** 2) * rng.standard_normal(N)
    return x, x @ W.T + rng.standard_normal((T, M))
def nll(th, X, y):
    d = X.shape[1]; ell = np.exp(th[:d]); s2 = np.exp(th[-2]); n2 = np.exp(th[-1])
    K = s2 * np.exp(-0.5 * (((X[:, None, :] - X[None, :, :]) / ell) ** 2).sum(-1)) + (n2 + 1e-8) * np.eye(len(X))
    try: L = np.linalg.cholesky(K)
    except np.linalg.LinAlgError: return 1e10
    a = np.linalg.solve(L.T, np.linalg.solve(L, y)); return 0.5 * y @ a + np.log(np.diag(L)).sum()
def fit_predict(X, y, Xq, rng):
    d = X.shape[1]; sc = X.std(0); X = X / sc; Xq = Xq / sc; best = None
    for r in range(3):
        th0 = np.r_[np.log(rng.uniform(0.5, 2, d)), np.log(np.var(y)), np.log(1e-3)]
        res = minimize(nll, th0, args=(X, y), method="L-BFGS-B", bounds=[(-2, 6)] * d + [(-8, 4), (np.log(1e-4), 0)])
        if best is None or res.fun < best.fun: best = res
    th = best.x; ell = np.exp(th[:d]); s2 = np.exp(th[-2]); n2 = np.exp(th[-1])
    K = s2 * np.exp(-0.5 * (((X[:, None, :] - X[None, :, :]) / ell) ** 2).sum(-1)) + (n2 + 1e-8) * np.eye(len(X))
    Kq = s2 * np.exp(-0.5 * (((Xq[:, None, :] - X[None, :, :]) / ell) ** 2).sum(-1)); return Kq @ np.linalg.solve(K, y)
rng = np.random.default_rng(5)
_, Zu = series(4000, rng); Zc = Zu - Zu.mean(0); P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((4000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev, V = np.linalg.eig(P); o = np.argsort(-np.abs(ev)); ev = ev[o]; V = V[:, o]; k = int(np.sum(np.abs(ev) > 1.1 * edge))
u, sv, _ = np.linalg.svd(np.c_[V[:, :k].real, V[:, :k].imag], full_matrices=False); U = u[:, sv > 1e-8 * sv.max()]
Qw = np.linalg.qr(W)[0]; overlap = np.linalg.norm(Qw.T @ U) ** 2 / N
g = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
grad2 = lambda x: (1.5 * np.cos(1.5 * x[:, 0])) ** 2 + (0.5 * x[:, 2]) ** 2 + (0.5 * x[:, 1]) ** 2
xl, Zl = series(2800, rng); y = g(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g(xl[te]))
floor = np.mean(grad2(xl[te])) / (1 + S_EN) / vq
print(f"energy {S_EN}: pretext found {k} components (true 3), footprints inside the subspace {overlap:.3f}; predicted floor of the read field {floor:.2e}")
Bs = [50, 100, 200, 400, 800]; et, er = [], []
for B in Bs:
    tr = np.arange(B)
    et.append(np.mean((fit_predict(xl[tr], y[tr], xl[te], rng) - g(xl[te])) ** 2) / vq)
    er.append(np.mean((fit_predict(Zl[tr] @ U, y[tr], Zl[te] @ U, rng) - g(xl[te])) ** 2) / vq)
    print(f"   B={B}: truth {et[-1]:.2e} | read {er[-1]:.2e}", flush=True)
lb = np.log(Bs[:3]); print(f"   slopes over B = 50 to 200: truth {np.polyfit(lb, np.log(et[:3]), 1)[0]:.2f}, read {np.polyfit(lb, np.log(er[:3]), 1)[0]:.2f}")
