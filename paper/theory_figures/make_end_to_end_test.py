"""
End to end (Section 5, working): the next-step pretext game finds the context with the frames, and the field with a learned anisotropic prior learns the response on it.

Records on a ring of M = 200 pixels: three components x_a evolving as x_a(t+1) = 0.95 x_a(t) + u_a(t), each imprinting a Gaussian bump of width 4 at pixels 40, 100, 160 (footprint energy ENERGY,
50 by default, against a white background of unit variance), the whole pattern shifted by a frame that wanders slowly, s(t+1) = 0.98 s(t) + 0.8 n(t), rounded (about 4 pixels around its centre).
Pretext stage: the predictor C(t+1,t) C(t,t)^-1 from T = 4000 unlabelled steps; the subspace found is spanned by its eigenvectors above the noise edge (real and imaginary parts),
ordered by the modulus of the eigenvalue; the coordinates of a sample are the projection of its records on that basis.
Supervised stage: B labelled samples from an independent run (with their frames), response F = sin(1.5 x1) + 0.5 x2 x3, error 1e-3; 1000 new samples for the error, relative to the variance.
Fields (Gaussian, squared-exponential, lengths, scale and noise by the evidence): truth (on the true context x, one length per component), found ARD (on the coordinates found, one
length per coordinate), found iso (one length), records iso (on the 200 records, one length).
Usage: python3 make_end_to_end_test.py [energy]
"""
import numpy as np, sys
from scipy.optimize import minimize
ENERGY = float(sys.argv[1]) if len(sys.argv) > 1 else 50.0
M, N = 200, 3; pix = np.arange(M); centres = [40, 100, 160]; width = 4.0
def bump(c):
    d = (pix - c + M / 2) % M - M / 2; return np.exp(-0.5 * d ** 2 / width ** 2)
W = np.stack([bump(c) for c in centres], 1); W = W / np.linalg.norm(W, axis=0) * np.sqrt(ENERGY)
def run_series(T, rng):
    x = np.zeros((T, N)); s = np.zeros(T); x[0] = rng.standard_normal(N)
    for t in range(T - 1):
        x[t + 1] = 0.95 * x[t] + np.sqrt(1 - 0.95 ** 2) * rng.standard_normal(N); s[t + 1] = 0.98 * s[t] + 0.8 * rng.standard_normal()
    Z = np.stack([np.roll(W @ x[t], int(round(s[t]))) for t in range(T)]) + rng.standard_normal((T, M)); return x, Z
def basis(A):
    u, sv, _ = np.linalg.svd(A, full_matrices=False); return u[:, sv > 1e-8 * sv.max()]
def nll(th, X, y):
    d = X.shape[1]; ell = np.exp(th[:d]) if len(th) > 3 else np.exp(th[0]) * np.ones(d); s2 = np.exp(th[-2]); n2 = np.exp(th[-1])
    D2 = (((X[:, None, :] - X[None, :, :]) / ell) ** 2).sum(-1); K = s2 * np.exp(-0.5 * D2) + (n2 + 1e-8) * np.eye(len(X))
    try: L = np.linalg.cholesky(K)
    except np.linalg.LinAlgError: return 1e10
    a = np.linalg.solve(L.T, np.linalg.solve(L, y)); return 0.5 * y @ a + np.log(np.diag(L)).sum()
def fit_predict(X, y, Xq, ard, rng):
    d = X.shape[1]; sc = X.std(0) + 1e-12; X = X / sc; Xq = Xq / sc; best = None
    for r in range(3):
        th0 = np.r_[np.log(rng.uniform(0.5, 2.0, d if ard else 1)), np.log(np.var(y)), np.log(1e-3)]
        res = minimize(nll, th0, args=(X, y), method="L-BFGS-B", bounds=[(-2, 6)] * (len(th0) - 2) + [(-8, 4), (np.log(1e-4), 0)])
        if best is None or res.fun < best.fun: best = res
    th = best.x; ell = np.exp(th[:d]) if ard else np.exp(th[0]) * np.ones(d); s2 = np.exp(th[-2]); n2 = np.exp(th[-1])
    K = s2 * np.exp(-0.5 * (((X[:, None, :] - X[None, :, :]) / ell) ** 2).sum(-1)) + (n2 + 1e-8) * np.eye(len(X))
    Kq = s2 * np.exp(-0.5 * (((Xq[:, None, :] - X[None, :, :]) / ell) ** 2).sum(-1)); return Kq @ np.linalg.solve(K, y), ell
rng = np.random.default_rng(3)
_, Zu = run_series(4000, rng); Zc = Zu - Zu.mean(0)
P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((4000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev, V = np.linalg.eig(P); o = np.argsort(-np.abs(ev)); ev = ev[o]; V = V[:, o]; k = int(np.sum(np.abs(ev) > 1.1 * edge))
U = basis(np.c_[V[:, :k].real, V[:, :k].imag]); print(f"pretext stage: {k} eigenvalues above the noise edge, a subspace of dimension {U.shape[1]}; |eig| {np.round(np.abs(ev[:k]), 3)}")
g = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
xl, Zl = run_series(3000, rng); yall = g(xl) + 1e-3 * rng.standard_normal(len(xl))
idx = rng.permutation(len(xl)); test = idx[:1000]; pool = idx[1000:]
Bs = [50, 100, 200, 400, 800]; out = {k_: [] for k_ in ("truth", "found ARD", "found iso", "records iso")}
for B in Bs:
    tr = pool[:B]; vq = np.var(g(xl[test]))
    for name, Xtr, Xte, ard in (("truth", xl[tr], xl[test], True), ("found ARD", Zl[tr] @ U, Zl[test] @ U, True),
                                ("found iso", Zl[tr] @ U, Zl[test] @ U, False), ("records iso", Zl[tr], Zl[test], False)):
        pred, ell = fit_predict(Xtr, yall[tr], Xte, ard, rng); err = np.mean((pred - g(xl[test])) ** 2) / vq; out[name].append(err)
        if name == "found ARD" and B == Bs[-1]: ell_found = ell
    print(f"B={B}: " + " | ".join(f"{k_} {out[k_][-1]:.2e}" for k_ in out), flush=True)
lb = np.log(Bs)
for k_ in out: print(f"   {k_:11s} slope {np.polyfit(lb[-3:], np.log(out[k_][-3:]), 1)[0]:.2f}")
print("learned lengths on the coordinates found (in units of their spread), at B =", Bs[-1], ":", np.round(np.sort(ell_found), 2))
