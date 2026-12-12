"""
Point 3 (Section 5.5, working): the frame removed by alignment, by the Bayesian average over the frames, and by invariants, compared at low, middle and high energy.

The configuration of make_sfa_test.py: ring of 200 pixels; three components of persistence 0.99, bumps of width 4 at pixels 40, 100, 160, of energy s, white background of unit variance; the frame
a shift drifting faster, persistence 0.8, about 4 pixels. All unsupervised, on 6000 steps with no response:
  alignment  each sample's shift estimated, first by the circular correlation of its energy profile z^2 with the mean profile, then, three times, the footprints estimated from the samples shifted
             back (the three leading directions of their covariance, scaled by their excess over the background), and each shift taken where the likelihood of the sample under the footprints,
             marginal over the context, is largest, among shifts of -15 to 15; the sample read as in Point 2 once shifted back, x = (1 + W'W)^-1 W' z;
  bayesian   the same likelihood, the reading averaged over all the shifts with their posterior weights (a Gaussian prior on the shift of the spread of the shifts estimated);
  invariants the nine slowest features of degree two (method C);
  coordinates the coordinates of the next-step game, untreated; truth the context itself.
The field (a length for each input, by the evidence) learns F = sin(1.5 x1) + 0.5 x2 x3 on B = 100 and 400 samples of an independent run; error on 1000 later samples relative to the variance.
Also measured: the share of the context explained linearly by each reading.
Usage: python3 make_frame_methods_test.py energy
"""
import numpy as np, sys
from scipy.linalg import eigh
EN = float(sys.argv[1]); sys.argv = ["x", str(EN)]
src = open("make_sfa_test.py").read(); exec(src.split("rng = np.random.default_rng(11)")[0])
rng = np.random.default_rng(13)
_, Zu = run_series(6000, rng); xl, Zl = run_series(2800, rng); Zall = np.r_[Zu, Zl]
shifts = np.arange(-15, 16)
def roll_all(Z, s): return np.stack([np.roll(Z[i], -int(s[i])) for i in range(len(Z))])
def corr_shifts(Z, w):                                       # sum_p w(p) z(p + s) for every shift s, by Fourier
    return np.real(np.fft.ifft(np.conj(np.fft.fft(w))[None, :] * np.fft.fft(Z, axis=1), axis=1))
# 1. initial alignment by the energy profile
E = (Zall ** 2).mean(0) - 1
cs = corr_shifts(Zall ** 2 - 1, E); s_hat = np.array([shifts[np.argmax(cs[i, shifts % M])] for i in range(len(Zall))])
for it in range(3):
    A = roll_all(Zall[:6000], s_hat[:6000]); C = A.T @ A / len(A); ev, V = np.linalg.eigh(C); V = V[:, ::-1][:, :N]; ev = ev[::-1][:N]
    Wh = V * np.sqrt(np.maximum(ev - 1, 1e-6)); G = np.linalg.inv(np.eye(N) + Wh.T @ Wh)
    U_all = np.stack([corr_shifts(Zall, Wh[:, a]) for a in range(N)], 2)[:, shifts % M, :]   # W' z shifted back, for every shift
    ll = 0.5 * np.einsum('tsa,ab,tsb->ts', U_all, G, U_all)
    sd = max(np.std(s_hat), 1.0); prior = -0.5 * ((shifts[None, :] - np.median(s_hat)) / (2 * sd)) ** 2
    s_hat = shifts[np.argmax(ll + prior, 1)]
post = ll + prior; post = np.exp(post - post.max(1, keepdims=True)); post /= post.sum(1, keepdims=True)
X_hard = np.einsum('ab,tb->ta', G, U_all[np.arange(len(Zall)), np.searchsorted(shifts, s_hat), :])
X_soft = np.einsum('ab,tsb,ts->ta', G, U_all, post)
# 2. invariants (method C) and the coordinates of the game
mu_z = Zu.mean(0); Zc = Zu - mu_z; P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((6000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev2, V2 = np.linalg.eig(P); o = np.argsort(-np.abs(ev2)); ev2 = ev2[o]; V2 = V2[:, o]; k = int(np.sum(np.abs(ev2) > 1.1 * edge))
U = basis(np.c_[V2[:, :k].real, V2[:, :k].imag]); kk = U.shape[1]
def feats(Z):
    c = (Z - mu_z) @ U; i2 = np.triu_indices(kk); return np.c_[c, (c[:, :, None] * c[:, None, :])[:, i2[0], i2[1]]]
Fu = feats(Zu); mF = Fu.mean(0); sF = Fu.std(0) + 1e-12; Fu = (Fu - mF) / sF
lam, Vs = eigh(np.diff(Fu, axis=0).T @ np.diff(Fu, axis=0) / (len(Fu) - 1), Fu.T @ Fu / len(Fu) + 1e-7 * np.eye(Fu.shape[1]))
S9 = ((feats(Zl) - mF) / sF) @ Vs[:, :9]; Cl = (Zl - mu_z) @ U
readings = {"alignment": X_hard[6000:], "bayesian": X_soft[6000:], "invariants": S9, "coordinates": Cl}
def explained(S):
    X = np.c_[S, np.ones(len(S))]; return np.mean([1 - np.mean((X @ np.linalg.lstsq(X, xl[:, a], rcond=None)[0] - xl[:, a]) ** 2) / np.var(xl[:, a]) for a in range(3)])
print(f"energy {EN}: shifts after alignment, spread {np.std(s_hat):.2f}; " + "; ".join(f"{n} explains {explained(S):.4f}" for n, S in readings.items()), flush=True)
g = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
y = g(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g(xl[te])); pool = rng.permutation(1800)
for B in (100, 400):
    tr = pool[:B]; r = {"truth": np.mean((fit_predict(xl[tr], y[tr], xl[te], True, rng)[0] - g(xl[te])) ** 2) / vq}
    for n, S in readings.items(): r[n] = np.mean((fit_predict(S[tr], y[tr], S[te], True, rng)[0] - g(xl[te])) ** 2) / vq
    print(f"   B={B}: " + " | ".join(f"{a} {b:.2e}" for a, b in r.items()), flush=True)
