"""
Point 3, the ladder of realism, rung (a): frames that are invertible but not isometries (Section 5.5, working), a gain over the records, the background in part transformed with the scene.

The ring and the context of make_frame_methods_test.py (M = 200, three components of persistence 0.99, bumps of width 4 at pixels 40, 100, 160, of energy s), with the frame a gain,
  z(t) = T(t) (w x(t) + e_scene(t)) + e_sensor(t),   T(t) = diag(exp(s(t) a*(p))),   a*(p) = cos(2 pi p / M),   s(t+1) = 0.8 s(t) + 0.3 n(t),
e_scene and e_sensor white, of variances 1/2 each (unit background at s = 0). The frame is no longer a symmetry of the background: the covariance of the records given the frame is
Sigma_s = T_s (w w' + sigma_sc^2) T_s' + sigma_se^2, which varies with s, and the likelihood of a frame carries its log-determinant, log p(z | s) = -(1/2) z' Sigma_s^-1 z - (1/2) log det Sigma_s.
The context is read as the posterior mean given (z, s), x = (1 + w' T' A^-1 T w)^-1 w' T' A^-1 z, A = sigma_sc^2 T T' + sigma_se^2, averaged over s with the posterior weights.
The family of the frames, T_s = exp(s G) with G = diag(a(p)), a(p) in the Fourier modes of the ring up to the third (seven coefficients), scale of s fixed by the root mean square of a(p) over the
footprints weighted by their energy, set to 1 (the true profile has 0.63 there, so the learned s is the true s times 1.6); stage 1: the Rayleigh quotient on the span of the next-step game, as in make_frame_learned_test.py, is empty for a gain, whose orbit is tangent to the footprints themselves,
a(p) w_a(p) = a(c_a) w_a(p) on a narrow bump, so that the span holds no new direction (printed as a diagnostic); the gain shows instead in the covariance of the energies of the
records, cov(z_p^2, z_q^2) ~ a(p) a(q) to first order in s, carried everywhere by the scene background, and stage 1 takes the leading eigenvector of that covariance on the background records (those where the estimated footprints are below 1% of their maximum, or the fifth of the records with the least footprint energy when fewer than 20 qualify), fitted by the modes of the ring, which interpolate across the bumps; stage 2 from the evidence of the unlabelled samples with
the frame integrated out, four rounds (footprints re-estimated from the samples brought back by their most probable frame, T_s^-1 z; prior on s Gaussian from the posterior).
Families compared: the true profile a* with the correct likelihood; stage 2 started from the true profile (whether the evidence has its maximum there); the true profile with the isometric likelihood of the previous rung (white background of unit variance, no
log-determinant), the cost of ignoring that the frame is not an isometry; the learned profile after stage 1 and after stage 2, both with the correct likelihood. The variances
of scene and sensor are taken as known.
Measured: a at the centres of the bumps, scaled to -1 at pixel 100 for the comparison (true 0.309, -1, 0.309); the agreement of the profile with the true one, the modulus of their correlation weighted by the energy of the true footprints (1 for the same profile; the sign of s is a convention); the share
of the context explained by the reading; the error of the response on 1000 later samples from B = 100 and 400 samples.
The claim that the span holds no new direction is bounded by a second width of the bumps: with width 20 (the gain profile varying over a bump) the tangent a(p) w_a(p) is no longer
collinear with w_a, and the share of it outside the span of the footprints, 1 - |P_w a w_a|^2 / |a w_a|^2, is printed, with the directions the game then finds, and the family from the span (stage 1 and stage 2 from it) is run as well.
Usage: python3 make_frame_gain_test.py energy [width]
"""
import numpy as np, sys, time
from scipy.linalg import eigh
from scipy.optimize import minimize
from scipy.special import logsumexp
EN = float(sys.argv[1]); WIDTH = float(sys.argv[2]) if len(sys.argv) > 2 else 4.0; sys.argv = ["x", str(EN)]
src = open("make_sfa_test.py").read(); exec(src.split("rng = np.random.default_rng(11)")[0])
if WIDTH != 4.0:                                                             # wider footprints, the gain profile no longer constant over a bump
    width = WIDTH; W = np.stack([bump(c) for c in centres], 1); W = W / np.linalg.norm(W, axis=0) * np.sqrt(EN)
rng = np.random.default_rng(13); t0 = time.time()
s_sc2, s_se2 = 0.5, 0.5; astar = np.cos(2 * np.pi * pix / M)
def run_gain(T, rng):
    x = np.zeros((T, N)); s = np.zeros(T); x[0] = rng.standard_normal(N)
    for t in range(T - 1):
        x[t + 1] = 0.99 * x[t] + np.sqrt(1 - 0.99 ** 2) * rng.standard_normal(N); s[t + 1] = 0.8 * s[t] + 0.3 * rng.standard_normal()
    g = np.exp(np.outer(s, astar)); Z = g * (x @ W.T + np.sqrt(s_sc2) * rng.standard_normal((T, M))) + np.sqrt(s_se2) * rng.standard_normal((T, M)); return x, s, Z
_, su, Zu = run_gain(6000, rng); xl, sl, Zl = run_gain(2800, rng)
grid = np.arange(-3, 3.01, 0.1); S = len(grid); K = 3
Fm = np.stack([np.ones(M)] + [f(2 * np.pi * k * pix / M) for k in range(1, K + 1) for f in (np.cos, np.sin)])
gains = lambda a: np.exp(np.clip(np.outer(grid, a), -20, 20))                                  # S x M, the gain of each pixel for each s of the grid
def normalise(th, Wh):
    e = (Wh ** 2).sum(1); return th / np.sqrt((e * (th @ Fm) ** 2).sum() / e.sum())
# the next-step game, the subspace U and the directions of the footprints
mu_z = Zu.mean(0); Zc = Zu - mu_z; P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((6000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev2, V2 = np.linalg.eig(P); o = np.argsort(-np.abs(ev2)); k = int(np.sum(np.abs(ev2[o]) > 1.1 * edge)); U = basis(np.c_[V2[:, o[:k]].real, V2[:, o[:k]].imag])
evc, Vc = np.linalg.eigh(Zc.T @ Zc / len(Zc)); Wdir = Vc[:, ::-1][:, :N]; W0 = Wdir * np.sqrt(np.maximum(evc[::-1][:N] - 1, 1e-6))
inU = lambda A: np.linalg.norm(U.T @ A) ** 2 / np.linalg.norm(A) ** 2
Pw = np.linalg.qr(W)[0]; aw = astar[:, None] * W; out = 1 - np.linalg.norm(Pw.T @ aw) ** 2 / np.linalg.norm(aw) ** 2
print(f"energy {EN}, width {WIDTH}: share of the tangent of the gain outside the span of the footprints {out:.3f}; spread of the true s {su.std():.2f}, gains between {np.exp(-np.abs(su).max()):.2f} and {np.exp(np.abs(su).max()):.2f}; next-step game {U.shape[1]} coordinates; inside them the true footprints {inU(W):.3f}, "
      f"the footprints times the gain profile {inU(astar[:, None] * W):.3f}; the leading directions of the covariance inside the span of the footprints {np.linalg.norm(np.linalg.qr(W)[0].T @ Wdir) ** 2 / N:.3f}", flush=True)
# stage 1: the Rayleigh quotient with G_k = diag(f_k)
Gw = Fm[:, :, None] * Wdir[None, :, :]; PGw = np.einsum('pq,kqa->kpa', np.eye(M) - U @ U.T, Gw)
A1 = np.einsum('kpa,lpa->kl', PGw, PGw); B1 = np.einsum('kpa,lpa->kl', Gw, Gw); mu1, Q1 = eigh(A1, B1); th1q = normalise(Q1[:, 0], W0)
e0 = (W0 ** 2).sum(1); bg = e0 < 0.01 * e0.max()
if bg.sum() < 20: bg = e0 <= np.sort(e0)[M // 5]                                                                  # the background records, where the estimated footprints are negligible; wide bumps: the fifth with the least
E2 = Zu[:, bg] ** 2; E2 = E2 - E2.mean(0); evE, VE = np.linalg.eigh(E2.T @ E2 / len(E2)); uE = np.zeros(M); uE[bg] = VE[:, -1]   # the leading direction of the covariance of their energies
th1 = normalise(np.linalg.lstsq(Fm[:, bg].T, uE[bg], rcond=None)[0], W0); e_true = (W ** 2).sum(1)
agreement = lambda a: abs((e_true * a * astar).sum()) / np.sqrt((e_true * a ** 2).sum() * (e_true * astar ** 2).sum())
print(f"   stage 1 from the span: smallest eigenvalues of the quotient {np.round(mu1[:5], 4)}, profile agreement {agreement(th1q @ Fm):.3f}, bumps scaled {np.round(-(th1q @ Fm)[centres] / (th1q @ Fm)[100], 3)}; "
      f"from the covariance of the energies: leading eigenvalues {np.round(evE[::-1][:3], 1)}, {bg.sum()} background records, the eigenvector on the modes of the ring {np.linalg.norm(Fm[:, bg].T @ np.linalg.lstsq(Fm[:, bg].T, uE[bg], rcond=None)[0]) ** 2:.3f}, agreement {agreement(th1 @ Fm):.3f}", flush=True)
# the likelihood of a frame with its log-determinant, and the reading, for gains g (S x M)
def loglik(g, Wh, Z, iso=False):
    if iso:                                                                   # the isometric likelihood of the previous rung: white unit background, no log-det
        Gi = np.linalg.inv(np.eye(N) + Wh.T @ Wh); Uall = np.einsum('tp,spa->tsa', Z, g[:, :, None] * Wh[None]); return 0.5 * np.einsum('tsa,ab,tsb->ts', Uall, Gi, Uall), Uall, np.repeat(Gi[None], S, 0)
    Ainv = 1 / (s_sc2 * g ** 2 + s_se2)                                       # S x M, the inverse of the covariance of the background in each frame
    TW = g[:, :, None] * Wh[None]                                             # S x M x N, T_s w
    Mi = np.linalg.inv(np.eye(N)[None] + np.einsum('spa,sp,spb->sab', TW, Ainv, TW))   # (1 + w' T' A^-1 T w)^-1
    Uall = np.einsum('tp,spa->tsa', Z, Ainv[:, :, None] * TW)                # w' T' A^-1 z
    quad = -0.5 * np.einsum('tp,sp->ts', Z ** 2, Ainv) + 0.5 * np.einsum('tsa,sab,tsb->ts', Uall, Mi, Uall)
    logdet = -np.log(Ainv).sum(1) - np.linalg.slogdet(Mi)[1]                 # log det Sigma_s = log det A + log det(1 + w'T'A^-1Tw)
    return quad - 0.5 * logdet[None, :], Uall, Mi
def posterior(ll, mu_s, sd_s):
    lp = ll - 0.5 * ((grid - mu_s) / sd_s) ** 2; p = np.exp(lp - lp.max(1, keepdims=True)); return p / p.sum(1, keepdims=True)
def fit(make_g, th, Wh, learn, iso=False, rounds=4):
    mu_s, sd_s = 0.0, 0.8
    for r in range(rounds):
        g = make_g(th, Wh); ll, _, _ = loglik(g, Wh, Zu, iso); post = posterior(ll, mu_s, sd_s)
        mu_s = (post * grid).sum(1).mean(); sd_s = max(np.sqrt((post * (grid - mu_s) ** 2).sum(1).mean() + ((post * grid).sum(1) - mu_s).var()), 0.1)
        si = post.argmax(1); A = Zu / g[si]                                   # the samples brought back by their most probable frame, T_s^-1 z
        ev, V = eigh(A.T @ A / len(A)); Wh = V[:, ::-1][:, :N] * np.sqrt(np.maximum(ev[::-1][:N] - 1, 1e-6))
        if learn:
            def obj(th7):
                ll_, _, _ = loglik(make_g(normalise(th7, Wh), Wh), Wh, Zu); return -logsumexp(ll_ - 0.5 * ((grid - mu_s) / sd_s) ** 2, axis=1).mean()
            res = minimize(obj, normalise(th, Wh), method="L-BFGS-B", options={"maxiter": 40, "eps": 1e-3}); th = normalise(res.x, Wh)
            print(f"      round {r + 1}: evidence per sample {-res.fun:.4f}, prior on s {mu_s:.2f} +- {sd_s:.2f}, {time.time() - t0:.0f} s", flush=True)
    g = make_g(th, Wh); ll, Uall, Mi = loglik(g, Wh, Zl, iso); post = posterior(ll, mu_s, sd_s)
    return dict(th=th, g=g, Wh=Wh, X=np.einsum('sab,tsb,ts->ta', Mi, Uall, post), sd=sd_s)
fam = lambda th, Wh: gains(th @ Fm); true_fam = lambda th, Wh: gains(astar)
runs = {"true profile": fit(true_fam, None, W0, False), "true profile, isometric likelihood": fit(true_fam, None, W0, False, iso=True),
        "learned, stage 1": fit(fam, th1, W0, False), "learned, stage 2": fit(fam, th1, W0, True),
        "stage 2 from the true profile": fit(fam, normalise(np.linalg.lstsq(Fm.T, astar, rcond=None)[0], W0), W0, True)}
if WIDTH != 4.0: runs["learned, stage 1 from the span"] = fit(fam, th1q, W0, False); runs["stage 2 from the span"] = fit(fam, th1q, W0, True)
def explained(X):
    X = np.c_[X, np.ones(len(X))]; return np.mean([1 - np.mean((X @ np.linalg.lstsq(X, xl[:, a], rcond=None)[0] - xl[:, a]) ** 2) / np.var(xl[:, a]) for a in range(N)])
for n, r in runs.items():
    a = astar if r["th"] is None else r["th"] @ Fm; agree = agreement(a)
    ab = "" if r["th"] is None else f"; a at the bumps, scaled {np.round(-a[centres] / a[100], 3)}"
    print(f"   {n:34s}: agreement of the profile {agree:.3f}; spread of s {r['sd']:.2f}; explains {explained(r['X']):.4f}{ab}", flush=True)
g_ = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
y = g_(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g_(xl[te])); pool = rng.permutation(1800)
for B in (100, 400):
    tr = pool[:B]; r = {"truth": np.mean((fit_predict(xl[tr], y[tr], xl[te], True, rng)[0] - g_(xl[te])) ** 2) / vq}
    for n, run in runs.items(): r[n] = np.mean((fit_predict(run["X"][tr], y[tr], run["X"][te], True, rng)[0] - g_(xl[te])) ** 2) / vq
    print(f"   B={B}: " + " | ".join(f"{a} {b:.2e}" for a, b in r.items()), flush=True)
print(f"   {time.time() - t0:.0f} s")
