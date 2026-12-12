"""
Point 3 by invariance (Section 5.5, working): slow features of the coordinates found by the next-step game separate the context from a faster frame.

Ring of 200 pixels; three components x_a(t+1) = 0.99 x_a(t) + u_a(t), unit variance, bumps of width 4 at pixels 40, 100, 160, energy (50 by default) against a white background of unit variance; the frame
a shift that drifts faster than the context, s(t+1) = 0.8 s(t) + 2.4 n(t) (about 4 pixels). Pretext: the next-step predictor from 6000 unlabelled steps, its directions above the noise edge
orthonormalised into U, the coordinates c = U'z. Invariance on average: the features phi = (c, c_i c_j for i <= j), and the slowest of them, from the generalised eigenproblem
<dphi dphi'> v = lambda <phi phi'> v, dphi = phi(t+1) - phi(t), the smallest lambda the slowest. Response F = sin(1.5 x1) + 0.5 x2 x3, error 1e-3; fields with a length for each input by the
evidence on: the true context; the coordinates c; the K slowest features (K = 3, 6, 9).
Usage: python3 make_sfa_test.py [energy]
"""
import numpy as np
from scipy.linalg import eigh
src = open("make_end_to_end_test.py").read()
import sys
EN = float(sys.argv[1]) if len(sys.argv) > 1 else 50.0
exec(src.split("rng = np.random.default_rng(3)")[0].replace("ENERGY = float(sys.argv[1]) if len(sys.argv) > 1 else 50.0", f"ENERGY = {EN}"))
def run_series(T, rng):
    x = np.zeros((T, N)); s = np.zeros(T); x[0] = rng.standard_normal(N)
    for t in range(T - 1):
        x[t + 1] = 0.99 * x[t] + np.sqrt(1 - 0.99 ** 2) * rng.standard_normal(N); s[t + 1] = 0.8 * s[t] + 2.4 * rng.standard_normal()
    Z = np.stack([np.roll(W @ x[t], int(round(s[t]))) for t in range(T)]) + rng.standard_normal((T, M)); return x, Z
rng = np.random.default_rng(11)
_, Zu = run_series(6000, rng); mu_z = Zu.mean(0); Zc = Zu - mu_z
P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((6000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev, V = np.linalg.eig(P); o = np.argsort(-np.abs(ev)); ev = ev[o]; V = V[:, o]; k = int(np.sum(np.abs(ev) > 1.1 * edge))
U = basis(np.c_[V[:, :k].real, V[:, :k].imag]); kk = U.shape[1]
def feats(Z):
    c = (Z - mu_z) @ U; iu = np.triu_indices(kk); q = (c[:, :, None] * c[:, None, :])[:, iu[0], iu[1]]; return np.c_[c, q]
Fu = feats(Zu); mF = Fu.mean(0); Fu = Fu - mF; sF = Fu.std(0); Fu = Fu / sF
Bm = Fu.T @ Fu / len(Fu); dF = np.diff(Fu, axis=0); Am = dF.T @ dF / len(dF)
lam, Vs = eigh(Am, Bm + 1e-9 * np.eye(len(Bm)))
print(f"energy {ENERGY}: pretext: {k} directions above the edge, {kk} coordinates; {Fu.shape[1]} linear and quadratic features")
print("slowness of the slowest 14 features (0 for a constant, 2 for white):", np.round(lam[:14], 3))
print("for reference, the slowness of the context itself 2(1 - 0.99) =", 0.02, "; of the frame, 2(1 - 0.8) =", 0.4)
g = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
xl, Zl = run_series(2800, rng); y = g(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g(xl[te])); pool = rng.permutation(1800)
Fl = (feats(Zl) - mF) / sF; Cl = (Zl - mu_z) @ U
rows = []
for B in [50, 100, 200, 400]:
    tr = pool[:B]; r = {}
    r["truth"] = np.mean((fit_predict(xl[tr], y[tr], xl[te], True, rng)[0] - g(xl[te])) ** 2) / vq
    r["coordinates"] = np.mean((fit_predict(Cl[tr], y[tr], Cl[te], True, rng)[0] - g(xl[te])) ** 2) / vq
    for K in (3, 6, 9):
        S = Fl @ Vs[:, :K]; r[f"slow {K}"] = np.mean((fit_predict(S[tr], y[tr], S[te], True, rng)[0] - g(xl[te])) ** 2) / vq
    print(f"B={B}: " + " | ".join(f"{a} {b:.2e}" for a, b in r.items()), flush=True)
S3 = Fl @ Vs[:, :9]
R2 = [1 - np.mean((np.c_[S3, np.ones(len(S3))] @ np.linalg.lstsq(np.c_[S3, np.ones(len(S3))], xl[:, a], rcond=None)[0] - xl[:, a]) ** 2) / np.var(xl[:, a]) for a in range(3)]
print("the context explained linearly by the 9 slowest features, per component:", np.round(R2, 3))
