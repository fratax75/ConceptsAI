"""
Lowering the floor of invariance by slow features (Section 5.5, working): filtering the slow features in time, and features of degree three.

The configuration of make_sfa_test.py at footprint energy 500 (context of persistence 0.99, a shift drifting faster, persistence 0.8, about 4 pixels). Slow features of degree two (as before)
and of degree three (c_i, c_i c_j, c_i c_j c_k); the nine slowest are kept. Filtering: each slow feature, of unit variance, is taken as a persistent signal plus a fast noise, its persistence a and
signal variance from its autocovariances at lags one and two, a = c2/c1, var(h) = c1^2/c2, and read by the causal filter of Kalman of that model; all from the unlabelled steps.
Measured: the share of the variance of each component of the context explained linearly by the nine features; the error of the field (a length for each input) at B = 50 to 800, and its slope.
Usage: python3 make_sfa_floor_test.py
"""
import numpy as np, sys
from scipy.linalg import eigh
sys.argv = ["x", "500"]
src = open("make_sfa_test.py").read()
exec(src.split("rng = np.random.default_rng(11)")[0])
rng = np.random.default_rng(11)
_, Zu = run_series(6000, rng); mu_z = Zu.mean(0); Zc = Zu - mu_z
P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((6000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev, V = np.linalg.eig(P); o = np.argsort(-np.abs(ev)); ev = ev[o]; V = V[:, o]; k = int(np.sum(np.abs(ev) > 1.1 * edge))
U = basis(np.c_[V[:, :k].real, V[:, :k].imag]); kk = U.shape[1]
def feats(Z, deg):
    c = (Z - mu_z) @ U; out = [c]
    i2 = np.triu_indices(kk); out.append((c[:, :, None] * c[:, None, :])[:, i2[0], i2[1]])
    if deg == 3:
        idx = [(i, j, l) for i in range(kk) for j in range(i, kk) for l in range(j, kk)]
        out.append(np.stack([c[:, i] * c[:, j] * c[:, l] for i, j, l in idx], 1))
    return np.concatenate(out, 1)
g = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
xl, Zl = run_series(2800, rng); y = g(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g(xl[te])); pool = rng.permutation(1800)
def slow(deg):
    Fu = feats(Zu, deg); mF = Fu.mean(0); sF = Fu.std(0) + 1e-12; Fu = (Fu - mF) / sF
    Bm = Fu.T @ Fu / len(Fu); dF = np.diff(Fu, axis=0); Am = dF.T @ dF / len(dF)
    lam, Vs = eigh(Am, Bm + 1e-7 * np.eye(len(Bm))); Vs = Vs[:, :9]
    Su = Fu @ Vs; Su = Su / Su.std(0); Sl = ((feats(Zl, deg) - mF) / sF) @ Vs; Sl = Sl / (Fu @ Vs).std(0)
    return lam[:12], Su, Sl
def kalman_diag(Su, Sl):
    out = np.zeros_like(Sl)
    for j in range(Su.shape[1]):
        s = Su[:, j] - Su[:, j].mean(); c1 = np.mean(s[1:] * s[:-1]); c2 = np.mean(s[2:] * s[:-2]); a = np.clip(c2 / c1, 0, 0.9999)
        vh = min(c1 ** 2 / c2, 0.9999); vv = max(1 - vh, 1e-6); q = vh * (1 - a * a)
        m = 0.0; Pk = vh; sl = Sl[:, j] - Su[:, j].mean()
        for t in range(len(sl)):
            mp = a * m; Pp = a * a * Pk + q; G = Pp / (Pp + vv); m = mp + G * (sl[t] - mp); Pk = (1 - G) * Pp; out[t, j] = m
    return out
def explained(S):
    X = np.c_[S, np.ones(len(S))]; return [1 - np.mean((X @ np.linalg.lstsq(X, xl[:, a], rcond=None)[0] - xl[:, a]) ** 2) / np.var(xl[:, a]) for a in range(3)]
Bs = [50, 100, 200, 400, 800]
cases = {}
for deg in (2, 3):
    lam, Su, Sl = slow(deg); cases[f"degree {deg}"] = Sl; cases[f"degree {deg}, filtered"] = kalman_diag(Su, Sl)
    print(f"degree {deg}: {feats(Zu[:2], deg).shape[1]} features; slowness of the 12 slowest {np.round(lam, 3)}", flush=True)
for name, S in cases.items(): print(f"   {name:20s} context explained {np.round(explained(S), 4)}", flush=True)
res = {name: [] for name in ["truth"] + list(cases)}
for B in Bs:
    tr = pool[:B]
    res["truth"].append(np.mean((fit_predict(xl[tr], y[tr], xl[te], True, rng)[0] - g(xl[te])) ** 2) / vq)
    for name, S in cases.items(): res[name].append(np.mean((fit_predict(S[tr], y[tr], S[te], True, rng)[0] - g(xl[te])) ** 2) / vq)
    print(f"B={B}: " + " | ".join(f"{n} {v[-1]:.2e}" for n, v in res.items()), flush=True)
for n, v in res.items(): print(f"   {n:20s} slope over 100 to 800 {np.polyfit(np.log(Bs[1:]), np.log(v[1:]), 1)[0]:.2f}")
