"""
Point 2 completed (Section 5, working): the context read with the samples before it, by a Kalman filter on the dynamics that the next-step pretext game has learned.

The records and the pretext stage are those of make_point2_test.py (ring of 200 pixels, three components of persistence 0.95, bumps of energy s, white background of unit variance).
In the coordinates found, c = U'z = y + n, with y the signal and n the background, white of unit variance. From the unlabelled steps alone: C0 = <c c'>, C1 = <c(t+1) c(t)'>,
Sigma_y = C0 - 1, A = C1 Sigma_y^-1, Q = Sigma_y - A Sigma_y A'. The causal filter reads each sample from it and the samples before it; its steady error P, carried to the context by the
footprints in the coordinates found, H = U'w, is the cloud of reading, and the predicted floor of the field is <grad F' H^-1 P H^-T grad F> relative to the variance of F.
Compared: the field on the true context, on the single reading c, and on the filtered reading; B labelled samples taken at random among the first 1800 steps of an independent
run, 1000 later steps for the error.
Usage: python3 make_point2_kalman_test.py energy
"""
import numpy as np, sys
src = open("make_point2_test.py").read()
pre = src.split("rng = np.random.default_rng(5)")[0].replace("S_EN = float(sys.argv[1]);", "S_EN = float(sys.argv[1]);")
exec(pre)
rng = np.random.default_rng(5)
_, Zu = series(4000, rng); Zc = Zu - Zu.mean(0); P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((4000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev, V = np.linalg.eig(P); o = np.argsort(-np.abs(ev)); ev = ev[o]; V = V[:, o]; k = int(np.sum(np.abs(ev) > 1.1 * edge))
u, sv, _ = np.linalg.svd(np.c_[V[:, :k].real, V[:, :k].imag], full_matrices=False); U = u[:, sv > 1e-8 * sv.max()]
C = Zc @ U; C0 = C.T @ C / len(C); C1 = C[1:].T @ C[:-1] / (len(C) - 1)
Sy = C0 - np.eye(U.shape[1]); A = C1 @ np.linalg.inv(Sy); Q = Sy - A @ Sy @ A.T; R = np.eye(U.shape[1])
def kalman(Cs):
    m = np.zeros(U.shape[1]); Pk = Sy.copy(); out = []
    for c in Cs:
        mp = A @ m; Pp = A @ Pk @ A.T + Q; G = Pp @ np.linalg.inv(Pp + R); m = mp + G @ (c - mp); Pk = (np.eye(len(m)) - G) @ Pp; out.append(m.copy())
    return np.array(out), Pk
H = U.T @ W; Hi = np.linalg.inv(H)
g = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
gradv = lambda x: np.c_[1.5 * np.cos(1.5 * x[:, 0]), 0.5 * x[:, 2], 0.5 * x[:, 1]]
xl, Zl = series(2800, rng); Cl = (Zl - Zu.mean(0)) @ U; Kl, Pss = kalman(Cl)
y = g(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g(xl[te])); gr = gradv(xl[te])
Sx_single = Hi @ R @ Hi.T; Sx_kal = Hi @ Pss @ Hi.T
fl_single = np.mean(np.einsum('ij,jk,ik->i', gr, Sx_single, gr)) / vq; fl_kal = np.mean(np.einsum('ij,jk,ik->i', gr, Sx_kal, gr)) / vq
print(f"energy {S_EN}: found {k}; reading cloud per component, single {np.round(np.diag(Sx_single), 4)}, filtered {np.round(np.diag(Sx_kal), 4)}; predicted floors: single {fl_single:.2e}, filtered {fl_kal:.2e}")
pool = rng.permutation(1800); Bs = [50, 100, 200, 400, 800]
for B in Bs:
    tr = pool[:B]
    et = np.mean((fit_predict(xl[tr], y[tr], xl[te], rng) - g(xl[te])) ** 2) / vq
    es = np.mean((fit_predict(Cl[tr], y[tr], Cl[te], rng) - g(xl[te])) ** 2) / vq
    ek = np.mean((fit_predict(Kl[tr], y[tr], Kl[te], rng) - g(xl[te])) ** 2) / vq
    print(f"   B={B}: truth {et:.2e} | single {es:.2e} | filtered {ek:.2e}", flush=True)
