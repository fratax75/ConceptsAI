"""
Point 3, the ladder of realism, rung (b): one frame that moves the records and changes the background at once, the prediction of the visibility statement (Section 5.5, working).

The ring and the context of make_frame_methods_test.py (M = 200, three components of persistence 0.99, bumps of width 4 at pixels 40, 100, 160, of energy s); the frame
  T_s = exp(s Q*),   Q* = A* + S*,   A* = -(1/2)(D + D) = -D (the shift, v* = 1),   S* = diag(a*),   a*(p) = 0.15 cos(2 pi p / M),   s(t+1) = 0.8 s(t) + 2.4 n(t),
  z(t) = T(t) (w x(t) + e_scene(t)) + e_sensor(t),   both parts of the background white of variance 1/2,
so that a sample shifted by s pixels is also lit by exp(s a*(p)), gains between about 0.25 and 4. A and S do not commute. The likelihood of a frame is Gaussian with
Sigma_s = T_s (w w' + sigma_sc^2) T_s' + sigma_se^2, computed with a Cholesky factor of B_s = sigma_sc^2 T_s T_s' + sigma_se^2 for each s of the grid (-15 to 15, step 1) and the
identity of Woodbury for the footprints; the context is read as the posterior mean given (z, s), averaged over s with the posterior weights.
The family: G = -(1/2)(diag(v) D + D diag(v)) + diag(a), v and a in the modes of the ring up to the third, fourteen coefficients; the scale of s fixed by v averaged over the footprints
with their energy, set to 1, which leaves the scale of a physical.
  stage 1    v from the span of the next-step game (the Rayleigh quotient of make_frame_learned_test.py on the antisymmetric generators), a from the covariance of the energies of the
             background records (the leading eigenvector, as in make_frame_gain_test.py), with an amplitude of 0.05 at its maximum to be set by the evidence: the prediction of the
             statement, the span gives v and the energies give a.
  stage 2    the evidence of the unlabelled samples with the frame integrated out, maximised over the fourteen coefficients (L-BFGS, numerical gradients, 25 iterations, on 1500 of the
             6000 unlabelled samples), alternating with the footprints (from the samples brought back by exp(-s G) at their most probable s) and the prior on s, four rounds.
  controls   the true generator with this likelihood; the true v with a = 0 and the likelihood of the isometries (white unit background, no determinant), the learner of rung 0 on these
             records, the cost of ignoring the gain; the true v with a = 0 and this likelihood.
Measured: v and a at the centres of the bumps (true v = 1; a = 0.046, -0.15, 0.046); the agreement of a with a*, the modulus of their correlation weighted by the energy of the true
footprints; the share of the context explained; the error of the response on 1000 later samples from B = 100 and 400 samples.
Variation: a second argument gives the persistence of the scene part of the background, e_scene(t+1) = rho e_scene(t) + sqrt(1 - rho^2) n(t) (0 by default, the background independent
from step to step). With a persistent background the lagged covariance has a background part, and the games may then see the symmetric part of the generator in their span: the game's noise
edge is computed from a surrogate background with the persistence that the background has in the records, estimated as the median modulus of the predictor's eigenvalues (a frame that moves
the records faster than their width destroys the persistence of the scene background in the record coordinates, so the surrogate must not be given the persistence of the scene), the share of the footprints times the gain profile inside the span is printed, and stage 1 for a is tried from the span
(the Rayleigh quotient on the diagonal generators) as well as from the energies.
Start: a third argument containing "smooth" takes for v the smoothest field (least sum_k k^2 theta_k^2) whose quotient is within three times the minimum, the resolution of the game
(the estimated footprints carry noise that the derivative amplifies, so the exact minimisers of the quotient overfit the span): the games give the set, smoothness the point in it, which the
evidence then moves; six rounds.
M-step: a third argument containing "mstep" replaces the eigen-decomposition of the hard-aligned covariance by the M-step of the footprints, W = (sum_{t,s} p(s|z_t) T_s^-1 z_t x_ts') (sum_{t,s} p(s|z_t) (x_ts x_ts' + C_ts))^-1,
with x_ts and C_ts the posterior mean and covariance of the context given (z_t, s); at energy 500 the hard-aligned footprints keep only 0.945 of their energy in the true span and the
evidence then bends v to patch them (a self-consistent wrong fixed point of the alternation), which the M-step removes.
Ladder: a third argument containing "ladder" starts stage 2 from the isometric family, the smooth v and a = 0, the previous rung, under which the alignment is already good at high energy, and lets
the evidence add the symmetric part (the stage-1 gain, poor at energy 500 where the footprints dominate the energies, otherwise misaligns the first round).
Fine alternation: a third argument containing "fine" replaces the 25 iterations in theta against fixed footprints by five steps of five iterations, the posterior, the prior and the footprints
refreshed after each (a joint ascent in theta and W approximated), because 25 iterations against footprints misaligned by a wrong start overshoot into a self-consistent wrong fixed point.
Tempering: a third argument containing "temper" runs stage 2 for six rounds with the likelihood raised to the power beta = 0.1, 0.3, 1, 1, 1, 1 in turn (the posterior over the frames flattened
while the velocities of the bumps draw together, the full likelihood after), the remedy where the evidence, sharp at high energy, traps the degenerate start of stage 1.
Usage: python3 make_frame_both_test.py energy [rho_background] [temper]
"""
import numpy as np, sys, time, os, pickle
from scipy.linalg import eigh, cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.special import logsumexp
EN = float(sys.argv[1]); RHO = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0; MODE = sys.argv[3] if len(sys.argv) > 3 else ""; TEMPER = "temper" in MODE; SMOOTH = "smooth" in MODE; MSTEP = "mstep" in MODE; LADDER = "ladder" in MODE; FINE = "fine" in MODE; sys.argv = ["x", str(EN)]
src = open("make_sfa_test.py").read(); exec(src.split("rng = np.random.default_rng(11)")[0])
rng = np.random.default_rng(13); t0 = time.time()
s_sc2, s_se2 = 0.5, 0.5; I_ = np.eye(M); Sh = lambda k: np.roll(I_, k, axis=1); D = (8 * (Sh(1) - Sh(-1)) - (Sh(2) - Sh(-2))) / 12
K = 3; Fm = np.stack([np.ones(M)] + [f(2 * np.pi * k * pix / M) for k in range(1, K + 1) for f in (np.cos, np.sin)])
GA = np.stack([-0.5 * (np.diag(f) @ D + D @ np.diag(f)) for f in Fm]); GS = np.stack([np.diag(f) for f in Fm])
astar = 0.15 * np.cos(2 * np.pi * pix / M); Qstar = -D + np.diag(astar)
grid = np.arange(-15, 16.0); S = len(grid)
def expfam(Q):                                                               # T_s = exp(s Q) on the grid, from the eigenvectors of Q
    lam, V = np.linalg.eig(Q); Vi = np.linalg.inv(V); return np.real(np.einsum('pm,sm,mq->spq', V, np.exp(np.outer(grid, lam)), Vi))
def run_both(T, rng):
    x = np.zeros((T, N)); s = np.zeros(T); x[0] = rng.standard_normal(N)
    for t in range(T - 1):
        x[t + 1] = 0.99 * x[t] + np.sqrt(1 - 0.99 ** 2) * rng.standard_normal(N); s[t + 1] = 0.8 * s[t] + 2.4 * rng.standard_normal()
    lam, V = np.linalg.eig(Qstar); Vi = np.linalg.inv(V); bgn = rng.standard_normal((T, M))
    for t in range(T - 1): bgn[t + 1] = RHO * bgn[t] + np.sqrt(1 - RHO ** 2) * bgn[t + 1]
    scene = x @ W.T + np.sqrt(s_sc2) * bgn
    Z = np.real(np.einsum('tm,tm->tm', (scene @ Vi.T), np.exp(np.outer(s, lam))) @ V.T) + np.sqrt(s_se2) * rng.standard_normal((T, M)); return x, s, Z
_, su, Zu = run_both(6000, rng); xl, sl, Zl = run_both(2800, rng)
def normalise(th, Wh):                                                       # v averaged over the footprints with their energy set to 1; a unchanged in units of v
    e = (Wh ** 2).sum(1); v = th[:7] @ Fm; return th / ((e * v).sum() / e.sum())
Gen = lambda th: np.tensordot(th[:7], GA, 1) + np.tensordot(th[7:], GS, 1)
# the next-step game, the subspace U, the directions of the footprints; v from the span, a from the energies of the background
mu_z = Zu.mean(0); Zc = Zu - mu_z; P = (Zc[1:].T @ Zc[:-1]) @ np.linalg.inv(Zc[:-1].T @ Zc[:-1])
RHO_REC = np.median(np.abs(np.linalg.eigvals(P))) if RHO > 0 else 0.0                                          # the persistence of the background in the records, estimated from the bulk of the predictor
Zn = rng.standard_normal((6000, M))
for t in range(5999): Zn[t + 1] = RHO_REC * Zn[t] + np.sqrt(1 - RHO_REC ** 2) * Zn[t + 1]
Zn -= Zn.mean(0); edge = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1]) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1]))).max()
ev2, V2 = np.linalg.eig(P); o = np.argsort(-np.abs(ev2)); k = int(np.sum(np.abs(ev2[o]) > 1.1 * edge)); U = basis(np.c_[V2[:, o[:k]].real, V2[:, o[:k]].imag])
evc, Vc = np.linalg.eigh(Zc.T @ Zc / len(Zc)); Wdir = Vc[:, ::-1][:, :N]; W0 = Wdir * np.sqrt(np.maximum(evc[::-1][:N] - 1, 1e-6))
Gw = np.einsum('kpq,qa->kpa', GA, Wdir); PGw = np.einsum('pq,kqa->kpa', np.eye(M) - U @ U.T, Gw)
A1 = np.einsum('kpa,lpa->kl', PGw, PGw); B1 = np.einsum('kpa,lpa->kl', Gw, Gw); mu1, Q1 = eigh(A1, B1)
e0 = (W0 ** 2).sum(1); bg = e0 < 0.01 * e0.max(); E2 = Zu[:, bg] ** 2; E2 = E2 - E2.mean(0); evE, VE = np.linalg.eigh(E2.T @ E2 / len(E2))
tha = np.linalg.lstsq(Fm[:, bg].T, VE[:, -1], rcond=None)[0]; tha = 0.05 * tha / np.abs(tha @ Fm).max()
thv = Q1[:, 0]
if SMOOTH:                                                                   # the smoothest velocity whose quotient is within three times the minimum: roughness penalty tuned by bisection
    kk = np.array([0, 1, 1, 2, 2, 3, 3], float); Rg = np.diag(kk ** 2); quot = lambda th: float(th @ A1 @ th / (th @ B1 @ th)); lo, hi = -8.0, 4.0
    for _ in range(40):
        mid = 0.5 * (lo + hi); thm = eigh(A1 + 10 ** mid * Rg, B1)[1][:, 0]; lo, hi = (mid, hi) if quot(thm) <= 3 * mu1[0] else (lo, mid)
    thv = eigh(A1 + 10 ** lo * Rg, B1)[1][:, 0]
th1 = normalise(np.r_[thv, np.zeros(7) if LADDER else tha], W0); e_true = (W ** 2).sum(1)
GwS = np.einsum('kpq,qa->kpa', GS, Wdir); PGwS = np.einsum('pq,kqa->kpa', np.eye(M) - U @ U.T, GwS)
muS, QS = eigh(np.einsum('kpa,lpa->kl', PGwS, PGwS), np.einsum('kpa,lpa->kl', GwS, GwS)); a_span = QS[:, 0] @ Fm
agreement = lambda a: abs((e_true * a * astar).sum()) / np.sqrt((e_true * a ** 2).sum() * (e_true * astar ** 2).sum())
inU = lambda A: np.linalg.norm(U.T @ A) ** 2 / np.linalg.norm(A) ** 2
print(f"energy {EN}, background persistence {RHO} (in the records {RHO_REC:.2f}, edge {edge:.3f}): spread of the true s {su.std():.2f}; next-step game {U.shape[1]} coordinates; inside them the footprints {inU(W):.3f}, their derivatives {inU(D @ W):.3f}, the footprints times the gain profile {inU(astar[:, None] * W):.3f}; "
      f"a from the span: quotient eigenvalues {np.round(muS[:4], 4)}, agreement {agreement(a_span):.3f}; "
      f"stage 1: quotient eigenvalues {np.round(mu1[:4], 4)}, v at the bumps {np.round((th1[:7] @ Fm)[centres], 3)}, agreement of a {agreement(th1[7:] @ Fm):.3f}, {time.time() - t0:.0f} s", flush=True)
# the likelihood with the full covariance
def loglik(Ts, Wh, Z):
    ll = np.zeros((len(Z), S)); Xs = np.zeros((len(Z), S, N)); Mis = np.zeros((S, N, N))
    for j in range(S):
        T = Ts[j]; B = s_sc2 * T @ T.T + s_se2 * np.eye(M); cf = cho_factor(B); U_ = T @ Wh
        BiU = cho_solve(cf, U_); Mi = np.linalg.inv(np.eye(N) + U_.T @ BiU); BiZ = cho_solve(cf, Z.T).T   # B^-1 T w, (1 + w'T'B^-1 T w)^-1, B^-1 z
        u = Z @ BiU                                                           # w' T' B^-1 z
        ll[:, j] = -0.5 * np.einsum('tp,tp->t', Z, BiZ) + 0.5 * np.einsum('ta,ab,tb->t', u, Mi, u) - np.log(np.diag(cf[0])).sum() + 0.5 * np.linalg.slogdet(Mi)[1]
        Xs[:, j] = u @ Mi; Mis[j] = Mi
    return ll, Xs, Mis
def posterior(ll, mu_s, sd_s):
    lp = ll - 0.5 * ((grid - mu_s) / sd_s) ** 2; p = np.exp(lp - lp.max(1, keepdims=True)); return p / p.sum(1, keepdims=True)
CK = f"both_ckpt_{EN:g}_{RHO:g}_{MODE}.pkl"; BETAS = [0.1, 0.3, 1, 1, 1, 1] if TEMPER else ([1] * 6 if SMOOTH else [1, 1, 1, 1]); ck = pickle.load(open(CK, "rb")) if os.path.exists(CK) else {}   # checkpoints: completed fits and stage-2 rounds, so that a killed run resumes
def fit(make_Ts, th, Wh, learn, iso=False, rounds=None, name=""):
    rounds = rounds or (len(BETAS) if learn else 4)
    if name in ck: return ck[name]
    mu_s, sd_s = 0.0, 8.0; sub = np.random.default_rng(7).permutation(6000)[:1500]; r0 = 0
    if name + ":round" in ck: r0, th, Wh, mu_s, sd_s = ck[name + ":round"]
    for r in range(r0, rounds):
        Ts = make_Ts(th, Wh)
        if iso:
            Gi = np.linalg.inv(np.eye(N) + Wh.T @ Wh); Uall = np.einsum('tp,spa->tsa', Zu, np.einsum('spq,qa->spa', Ts, Wh)); ll = 0.5 * np.einsum('tsa,ab,tsb->ts', Uall, Gi, Uall); Xu = Mis = None
        else: ll, Xu, Mis = loglik(Ts, Wh, Zu)
        beta = BETAS[r] if learn else 1.0
        def update(Ts, Wh, ll, Xu, Mis, mu_s, sd_s):                         # the posterior over the frames, the prior on s, and the footprints
            post = posterior(beta * ll, mu_s, sd_s); mu_s = (post * grid).sum(1).mean(); sd_s = max(np.sqrt((post * (grid - mu_s) ** 2).sum(1).mean() + ((post * grid).sum(1) - mu_s).var()), 1.0)
            si = post.argmax(1); Tinv = np.linalg.inv(Ts); A = np.zeros_like(Zu)
            for j in range(S): A[si == j] = Zu[si == j] @ Tinv[j].T             # the samples brought back, exp(-s G) z
            ev, V = eigh(A.T @ A / len(A)); Wh = V[:, ::-1][:, :N] * np.sqrt(np.maximum(ev[::-1][:N] - 1, 1e-6))
            if MSTEP and not iso:                                            # the M-step of the footprints: posterior-weighted least squares with the posterior mean and covariance of the context
                num = np.zeros((M, N)); den = np.zeros((N, N))
                for j in range(S):
                    pj = post[:, j]; num += ((pj[:, None] * (Zu @ Tinv[j].T)).T @ Xu[:, j]); den += (pj[:, None] * Xu[:, j]).T @ Xu[:, j] + pj.sum() * Mis[j]
                Wh = num @ np.linalg.inv(den)
            return Wh, mu_s, sd_s
        Wh, mu_s, sd_s = update(Ts, Wh, ll, Xu, Mis, mu_s, sd_s)
        if learn:
            def obj(th14):                                                   # a step of the line search can leave the range of the exponential; such a step is refused
                try:
                    Ts_ = make_Ts(normalise(th14, Wh), Wh)
                    if not np.all(np.isfinite(Ts_)) or np.abs(Ts_).max() > 1e6: return 1e6
                    ll_, _, _ = loglik(Ts_, Wh, Zu[sub]); return -logsumexp(beta * ll_ - 0.5 * ((grid - mu_s) / sd_s) ** 2, axis=1).mean()
                except np.linalg.LinAlgError: return 1e6
            if FINE:                                                         # a fine alternation: short steps in theta, the posterior and the footprints refreshed after each
                for it in range(5):
                    res = minimize(obj, normalise(th, Wh), method="L-BFGS-B", options={"maxiter": 5, "eps": 1e-3}); th = normalise(res.x, Wh)
                    Ts = make_Ts(th, Wh); ll, Xu, Mis = loglik(Ts, Wh, Zu); Wh, mu_s, sd_s = update(Ts, Wh, ll, Xu, Mis, mu_s, sd_s)
            else:
                res = minimize(obj, normalise(th, Wh), method="L-BFGS-B", options={"maxiter": 25, "eps": 1e-3}); th = normalise(res.x, Wh)
            print(f"      round {r + 1}: evidence per sample {-res.fun:.3f}, prior on s {mu_s:.2f} +- {sd_s:.2f}, v at the bumps {np.round((th[:7] @ Fm)[centres], 3)}, "
                  f"a at the bumps {np.round((th[7:] @ Fm)[centres], 3)}, {time.time() - t0:.0f} s", flush=True)
            ck[name + ":round"] = (r + 1, th, Wh, mu_s, sd_s); pickle.dump(ck, open(CK, "wb"))
    Ts = make_Ts(th, Wh)
    if iso:
        Gi = np.linalg.inv(np.eye(N) + Wh.T @ Wh); Uall = np.einsum('tp,spa->tsa', Zl, np.einsum('spq,qa->spa', Ts, Wh)); ll = 0.5 * np.einsum('tsa,ab,tsb->ts', Uall, Gi, Uall); Xs = Uall @ Gi
    else: ll, Xs, _ = loglik(Ts, Wh, Zl)
    post = posterior(ll, mu_s, sd_s); out = dict(th=th, X=np.einsum('tsa,ts->ta', Xs, post), sd=sd_s); ck[name] = out; pickle.dump(ck, open(CK, "wb")); return out
fam = lambda th, Wh: expfam(Gen(normalise(th, Wh))); th_true = np.r_[1.0, np.zeros(6), np.linalg.lstsq(Fm.T, astar, rcond=None)[0]]; th_v = np.r_[1.0, np.zeros(13)]
names = ["true generator", "true v, no gain, isometric likelihood", "true v, no gain, this likelihood", "stage 1", "stage 2"]
runs = {n: fit(fam, [th_true, th_v, th_v, th1, th1][i], W0, i == 4, iso=(i == 1), name=n) for i, n in enumerate(names)}
def explained(X):
    X = np.c_[X, np.ones(len(X))]; return np.mean([1 - np.mean((X @ np.linalg.lstsq(X, xl[:, a], rcond=None)[0] - xl[:, a]) ** 2) / np.var(xl[:, a]) for a in range(N)])
for n, r in runs.items():
    print(f"   {n:38s}: v at the bumps {np.round((r['th'][:7] @ Fm)[centres], 3)}, a at the bumps {np.round((r['th'][7:] @ Fm)[centres], 3)}, agreement of a {agreement(r['th'][7:] @ Fm) if np.any(r['th'][7:]) else 0:.3f}; "
          f"spread of s {r['sd']:.2f}; explains {explained(r['X']):.4f}", flush=True)
g_ = lambda x: np.sin(1.5 * x[:, 0]) + 0.5 * x[:, 1] * x[:, 2]
y = g_(xl) + 1e-3 * rng.standard_normal(len(xl)); te = np.arange(1800, 2800); vq = np.var(g_(xl[te])); pool = rng.permutation(1800)
for B in (100, 400):
    tr = pool[:B]; r = {"truth": np.mean((fit_predict(xl[tr], y[tr], xl[te], True, rng)[0] - g_(xl[te])) ** 2) / vq}
    for n, run in runs.items(): r[n] = np.mean((fit_predict(run["X"][tr], y[tr], run["X"][te], True, rng)[0] - g_(xl[te])) ** 2) / vq
    print(f"   B={B}: " + " | ".join(f"{a} {b:.2e}" for a, b in r.items()), flush=True)
print(f"   {time.time() - t0:.0f} s"); os.remove(CK)
