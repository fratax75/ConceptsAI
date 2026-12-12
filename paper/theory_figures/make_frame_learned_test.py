"""
Point 3, the family of the frames learned (Section 5.5, working): the Bayesian average over the frames with the family of the frames learned from the games and the samples, against the known shifts.

The configuration and samples of make_frame_methods_test.py (seed 13): ring of M = 200 pixels, three components of persistence 0.99, bumps of width 4 at pixels 40, 100, 160, of energy s, white
background of unit variance; the frame a cyclic shift of persistence 0.8, about 4 pixels; 6000 unlabelled steps, then an independent run of 2800 for the response F = sin(1.5 x1) + 0.5 x2 x3.
The frames are a one-parameter family T_s = exp(s G). The generator is a first-order differential operator along the ring, G = -(1/2)(diag(v) D + D diag(v)), D the fourth-order central
difference, v(p) a velocity field in the Fourier modes of the ring up to K = 3 (seven parameters); G is antisymmetric, so T_s is orthogonal (an isometry, the rung of Section 5.5), and
v = 1 is the shift. The scale of s is fixed by the velocity averaged over the footprints with their energy, set to 1.
  stage 1    from the games alone: the next-step game gives the subspace U (its directions above the noise edge); the three slowest linear features of the coordinates give the three leading directions of the covariance of the samples give the directions
             of the footprints w_a (the slowest linear features are the footprints blurred by the frame, and are not used); v minimises the Rayleigh quotient sum_a |P_perp G w_a|^2 / sum_a |G w_a|^2, P_perp the projection off U (a generalised eigenproblem of size 7).
             The spans fix that each footprint moves along its orbit, not that the three move together: the quotient is degenerate (three near-zero eigenvalues, printed).
  stage 2    from the samples: v maximises the evidence of the unlabelled samples with the frame integrated out, sum_t log sum_s p(s) p(z_t | s), p(z | s) = N(0, T_s (W W' + I) T_s'),
             alternating with the footprints (re-estimated from the samples brought back by the most probable frame) and the prior on s (Gaussian, mean and spread from the posterior),
             four rounds, starting from stage 1.
  controls   the known shifts (the permutation matrices of the rolls) in the same pipeline; the exponential family with the true velocity v = 1 (the dispersion of the discrete exponential alone).
Measured, for each family: v at the centres of the bumps; the distance of the family to the shifts, max over |s| <= 15 of |T_s w_a - roll(w_a, s)| / |w_a| (true footprints, for the
evaluation only); the share of the context explained linearly by the reading averaged over the frames, x = sum_s post(s) (1 + W'W)^-1 W' T_s' z; the error of the response on 1000 later
samples relative to its variance, from B = 100 and 400 samples (a length for each input, by the evidence).
Usage: python3 make_frame_learned_test.py energy
"""
import numpy as np, sys, time
from scipy.linalg import eigh
from scipy.optimize import minimize
from scipy.special import logsumexp
EN = float(sys.argv[1]); sys.argv = ["x", str(EN)]
src = open("make_sfa_test.py").read(); exec(src.split("rng = np.random.default_rng(11)")[0])
rng = np.random.default_rng(13)
_, Zu = run_series(6000, rng); xl, Zl = run_series(2800, rng)
shifts = np.arange(-15, 16); S = len(shifts); K = 3; t0 = time.time()
# the generator: G = -(1/2)(diag(v) D + D diag(v)), antisymmetric; exp(sG) w = roll(w, s) to first order for v = 1
I_ = np.eye(M); Sh = lambda k: np.roll(I_, k, axis=1)                        # (Sh(k) z)(p) = z(p + k)
D = (8 * (Sh(1) - Sh(-1)) - (Sh(2) - Sh(-2))) / 12                           # D z = dz/dp, fourth order
Fm = np.stack([np.ones(M)] + [f(2 * np.pi * k * pix / M) for k in range(1, K + 1) for f in (np.cos, np.sin)])
Gk = np.stack([-0.5 * (np.diag(f) @ D + D @ np.diag(f)) for f in Fm])
Troll = np.stack([Sh(-s) for s in shifts])                                   # (Troll[s] w)(p) = w(p - s), the known shifts
def family(th):                                                              # T_s = exp(s G(th)) for the grid of s, by the eigenvectors of iG
    G = np.tensordot(th, Gk, 1); lam, V = np.linalg.eigh(1j * G); E = np.exp(-1j * np.outer(shifts, lam))
    return np.real(np.einsum('pm,sm,qm->spq', V, E, V.conj()))
def normalise(th, Wh):
    e = (Wh ** 2).sum(1); return th / ((e * (th @ Fm)).sum() / e.sum())
# the next-step game, its subspace U, and the directions of the footprints as the slowest linear features
mu_z = Zu.mean(0); Zc = Zu - mu_z; P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
Zn = rng.standard_normal((6000, M)); Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev2, V2 = np.linalg.eig(P); o = np.argsort(-np.abs(ev2)); k = int(np.sum(np.abs(ev2[o]) > 1.1 * edge)); U = basis(np.c_[V2[:, o[:k]].real, V2[:, o[:k]].imag])
c = Zc @ U; dc = np.diff(c, axis=0); lam_l, Vl = eigh(dc.T @ dc / len(dc), c.T @ c / len(c)); Wslow = np.linalg.qr(U @ Vl[:, :N])[0]
evc, Vc = np.linalg.eigh(Zc.T @ Zc / len(Zc)); Wdir = Vc[:, ::-1][:, :N]; W0 = Wdir * np.sqrt(np.maximum(evc[::-1][:N] - 1, 1e-6))   # initial footprints
inW = lambda A: np.linalg.norm(np.linalg.qr(W)[0].T @ A) ** 2 / N; inU = lambda A: np.linalg.norm(U.T @ A) ** 2 / np.linalg.norm(A) ** 2
print(f"energy {EN}: next-step game {U.shape[1]} coordinates; inside them, the true footprints {inU(W):.3f}, their first derivatives {inU(D @ W):.3f}, second {inU(D @ D @ W):.3f}; " +
      f"inside the span of the true footprints: the leading directions of the covariance {inW(Wdir):.3f}, the slowest linear features {inW(Wslow):.3f} (slowness {np.round(lam_l[:4], 3)})", flush=True)
# stage 1: the Rayleigh quotient on the spans of the game
Gw = np.einsum('kpq,qa->kpa', Gk, Wdir); PGw = np.einsum('pq,kqa->kpa', np.eye(M) - U @ U.T, Gw)
A1 = np.einsum('kpa,lpa->kl', PGw, PGw); B1 = np.einsum('kpa,lpa->kl', Gw, Gw); mu1, Q1 = eigh(A1, B1); th1 = normalise(Q1[:, 0], W0)
print(f"   stage 1: smallest eigenvalues of the quotient {np.round(mu1[:5], 4)}", flush=True)
# the pipeline: posterior over the frames, footprints, prior on s, and (stage 2) the velocity by the evidence
def loglik(Ts, Wh, Z):
    Gi = np.linalg.inv(np.eye(N) + Wh.T @ Wh); Uall = np.einsum('tp,spa->tsa', Z, np.einsum('spq,qa->spa', Ts, Wh))
    return 0.5 * np.einsum('tsa,ab,tsb->ts', Uall, Gi, Uall), Uall, Gi
def posterior(ll, mu_s, sd_s):
    lp = ll - 0.5 * ((shifts - mu_s) / sd_s) ** 2; p = np.exp(lp - lp.max(1, keepdims=True)); return p / p.sum(1, keepdims=True), lp
def fit(make_Ts, th, Wh, learn, rounds=4):
    mu_s, sd_s = 0.0, 8.0
    for r in range(rounds):
        Ts = make_Ts(th, Wh); ll, _, _ = loglik(Ts, Wh, Zu); post, _ = posterior(ll, mu_s, sd_s)
        mu_s = (post * shifts).sum(1).mean(); sd_s = max(np.sqrt((post * (shifts - mu_s) ** 2).sum(1).mean() + ((post * shifts).sum(1) - mu_s).var()), 1.0)
        si = post.argmax(1); A = np.zeros_like(Zu)
        for j in range(S): A[si == j] = Zu[si == j] @ Ts[j]                 # the samples brought back by their most probable frame, T_s' z
        ev, V = eigh(A.T @ A / len(A)); Wh = V[:, ::-1][:, :N] * np.sqrt(np.maximum(ev[::-1][:N] - 1, 1e-6))
        if learn:
            def obj(th6):
                ll_, _, _ = loglik(make_Ts(np.r_[1.0, th6], Wh), Wh, Zu); return -logsumexp(ll_ - 0.5 * ((shifts - mu_s) / sd_s) ** 2, axis=1).mean()
            res = minimize(obj, th[1:] / th[0], method="L-BFGS-B", options={"maxiter": 40, "eps": 1e-3}); th = normalise(np.r_[1.0, res.x], Wh)
            print(f"      round {r + 1}: evidence per sample {-res.fun:.4f}, prior on s {mu_s:.2f} +- {sd_s:.2f}, {time.time() - t0:.0f} s", flush=True)
    Ts = make_Ts(th, Wh); ll, Uall, Gi = loglik(Ts, Wh, Zl); post, _ = posterior(ll, mu_s, sd_s)
    return dict(th=th, Ts=Ts, Wh=Wh, X=np.einsum('ab,tsb,ts->ta', Gi, Uall, post), sd=sd_s)
exp_family = lambda th, Wh: family(normalise(th, Wh))
runs = {"known shifts": fit(lambda th, Wh: Troll, None, W0, False),
        "exp, true v = 1": fit(exp_family, np.r_[1.0, np.zeros(2 * K)], W0, False),
        "exp, stage 1": fit(exp_family, th1, W0, False),
        "exp, stage 2": fit(exp_family, th1, W0, True)}
def explained(X):
    X = np.c_[X, np.ones(len(X))]; return np.mean([1 - np.mean((X @ np.linalg.lstsq(X, xl[:, a], rcond=None)[0] - xl[:, a]) ** 2) / np.var(xl[:, a]) for a in range(N)])
for n, r in runs.items():
    dist = np.mean([max(np.linalg.norm(r["Ts"][j] @ W[:, a] - np.roll(W[:, a], s)) for j, s in enumerate(shifts)) / np.linalg.norm(W[:, a]) for a in range(N)])
    vb = "" if r["th"] is None else f"; v at the bumps {np.round((r['th'] @ Fm)[centres], 3)}"
    print(f"   {n:16s}: distance to the shifts {dist:.3f}; spread of s {r['sd']:.2f}; explains {explained(r['X']):.4f}{vb}", flush=True)
g = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
y = g(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g(xl[te])); pool = rng.permutation(1800)
for B in (100, 400):
    tr = pool[:B]; r = {"truth": np.mean((fit_predict(xl[tr], y[tr], xl[te], True, rng)[0] - g(xl[te])) ** 2) / vq}
    for n, run in runs.items(): r[n] = np.mean((fit_predict(run["X"][tr], y[tr], run["X"][te], True, rng)[0] - g(xl[te])) ** 2) / vq
    print(f"   B={B}: " + " | ".join(f"{a} {b:.2e}" for a, b in r.items()), flush=True)
print(f"   {time.time() - t0:.0f} s")
