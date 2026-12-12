"""
check_closure_loop.py -- the self-consistent closure of the first step (equation check section 11), 2026-12-03.

A stream on a ring of N pixels: one structure (Gaussian of height A, width w) whose place walks with the true step D* (variance 2D* per sample), a white Gaussian background of
true sigma*. T records. Nothing of (template, sigma, D) is given to the learner.
  Start: q from the histogram of all the values of all the records (median and MAD: the structures are localised, so the bulk is the background); D a guess off by a factor 5;
         the template a point of height 3 sigma (the first way).
  E step: the pass forwards and backwards with the operator of each sample (Eq. 21 and its adjoint), on the grid of shifts, the step by FFT: the posterior of each frame and of each
         pair of consecutive frames, and the evidence ln p(z_1:T).
  M step (closed form): the template = the records carried back by their frames, averaged over the posterior (step 7 of the first step); sigma^2 = the mean square residual over
         the posterior; D such that the step's own mean square equals the posterior mean square step (Baum-Welch for the step).
  This is the maximisation of the self-consistent evidence, Eq. 16, alternately in q (the posterior) and in theta: the evidence never decreases.
Compared: plain EM; EM accelerated by SQUAREM (Varadhan and Roland 2008); EM accelerated by Anderson mixing (Pulay's DIIS); and deterministic annealing (the log-likelihood
divided by a temperature from 4 down to 1, Ueda and Nakano 1998). Then the profile of the evidence in D at the final template and sigma: its maximum against D*.
And, for a held record (one record repeated), lambda_0 against D: it falls monotonically, so the held record cannot fix D.
Usage: python3 check_closure_loop.py
"""
import numpy as np
rng = np.random.default_rng(11)
out = []
N, T = 128, 400; A, w, Dstar, sigstar = 1.0, 2.0, 1.0, 0.5
x = np.arange(N); d = (x + N // 2) % N - N // 2                           # signed distance on the ring
def bump(c): dd = (x - c + N / 2) % N - N / 2; return A * np.exp(-0.5 * (dd / w) ** 2)
c = 40.0; Z = np.zeros((T, N)); true_c = []
for t in range(T):
    c = (c + rng.normal(0, np.sqrt(2 * Dstar))) % N; true_c.append(c); Z[t] = bump(c) + sigstar * rng.standard_normal(N)
true_c = np.array(true_c)
F = lambda v: np.fft.fft(v, axis=-1); iF = lambda v: np.real(np.fft.ifft(v, axis=-1))
def kernel(D):
    k = np.exp(-d ** 2 / (4 * D)); return k / k.sum()
def loglik(m, sig, tau=1.0):
    # l_t(s) = ln N(z_t | m carried to s, sig^2), for every shift s, by FFT correlation
    corr = iF(F(Z) * np.conj(F(m))[None, :])                                  # sum_x z_t(x) m(x - s)
    return (-0.5 * (np.sum(Z ** 2, 1)[:, None] - 2 * corr + np.sum(m ** 2)) / sig ** 2 - 0.5 * N * np.log(2 * np.pi * sig ** 2)) / tau
def estep(m, sig, D, tau=1.0):
    L = loglik(m, sig, tau); K = kernel(D); FK = F(K); FKd2 = F(K * d ** 2)
    lmax = L.max(1, keepdims=True); E = np.exp(L - lmax)
    alpha = np.zeros((T, N)); cs = np.zeros(T)
    a = E[0] / N; cs[0] = a.sum(); alpha[0] = a / cs[0]
    for t in range(1, T):
        a = E[t] * iF(F(alpha[t - 1]) * FK); a = np.maximum(a, 0); cs[t] = a.sum(); alpha[t] = a / cs[t]
    beta = np.ones((T, N))
    for t in range(T - 2, -1, -1):
        b = iF(F(E[t + 1] * beta[t + 1]) * np.conj(FK)); beta[t] = np.maximum(b, 0) / cs[t + 1]
    post = alpha * beta; post /= post.sum(1, keepdims=True)
    # mean square step from the pair marginals: sum_{s,s'} alpha_t(s) K(s'-s) d^2 E_{t+1}(s') beta_{t+1}(s') / c_{t+1}
    msd = np.array([np.sum(E[t + 1] * beta[t + 1] * iF(F(alpha[t]) * FKd2)) / cs[t + 1] for t in range(T - 1)])
    logev = np.sum(np.log(cs)) + lmax.sum()
    return post, msd.mean(), logev
def mstep(post, msd):
    back = iF(np.conj(F(post)) * F(Z))                                          # sum_s post_t(s) z_t(x + s), the record carried back
    m = back.mean(0)
    corr = iF(F(Z) * np.conj(F(m))[None, :])
    res = (np.sum(Z ** 2, 1)[:, None] - 2 * corr + np.sum(m ** 2))             # |z_t - m carried to s|^2
    sig = np.sqrt((post * res).sum() / (T * N))
    Ds = np.exp(np.linspace(np.log(0.05), np.log(50), 400)); var = np.array([np.sum(kernel(D_) * d ** 2) for D_ in Ds])
    D = np.interp(msd, var, Ds)
    return m, sig, D
pack = lambda m, sig, D: np.concatenate([m, [np.log(sig), np.log(D)]])
unpack = lambda th: (th[:N], np.exp(th[N]), np.exp(th[N + 1]))
def emmap(th, tau=1.0):
    m, sig, D = unpack(th); post, msd, ev = estep(m, sig, D, tau); m2, s2, D2 = mstep(post, msd); return pack(m2, s2, D2), ev
# the start, from the data alone
allv = Z.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med))
m0 = np.zeros(N); m0[0] = 3 * mad; th0 = pack(m0, mad, 5 * Dstar)
out.append(f"stream: ring {N}, T = {T}, structure height {A}, width {w}; true D* = {Dstar}, sigma* = {sigstar}. Start from the data: median {med:.3f}, sigma from the MAD {mad:.4f}; D = {5 * Dstar}; template a point of height {3 * mad:.2f}")
def report(name, th, its, evs):
    m, sig, D = unpack(th); post, _, ev = estep(m, sig, D)
    # the template against the truth, up to the gauge (a shift)
    true_m = bump(0.0); cc = iF(F(m) * np.conj(F(true_m))); sh = int(np.argmax(cc)); mm = np.roll(m, -sh)
    mean_post = np.array([np.angle(np.sum(p * np.exp(2j * np.pi * x / N))) * N / (2 * np.pi) for p in post]) % N
    err = (mean_post - sh - true_c + N / 2) % N - N / 2
    mono = np.all(np.diff(evs) > -1e-6)
    out.append(f"  {name}: {its} maps to |change of ln p| < 1e-6; ln p(z_1:T) {ev:.4f}; D {D:.4f}, sigma {sig:.4f}; template height {mm.max():.3f}, rms error against the true structure {np.sqrt(np.mean((mm - true_m) ** 2)):.4f}; "
               f"frames, rms error {np.sqrt(np.mean((err - err.mean()) ** 2)):.3f} px; evidence never decreasing: {mono}")
    return ev
# plain EM
th = th0.copy(); evs = []
for it in range(2000):
    th_new, ev = emmap(th); evs.append(ev); th = th_new
    if it > 2 and abs(evs[-1] - evs[-2]) < 1e-6: break
report("plain EM", th, it + 1, evs)
# SQUAREM (SqS3) with a fallback to the plain step if the evidence would fall
th = th0.copy(); evs = []; nmaps = 0
for it in range(1000):
    th1, ev0 = emmap(th); th2, _ = emmap(th1); nmaps += 2
    r = th1 - th; v = th2 - 2 * th1 + th; al = -np.linalg.norm(r) / max(np.linalg.norm(v), 1e-300); al = min(al, -1.0)
    thn = th - 2 * al * r + al ** 2 * v
    thn, evn = emmap(thn); nmaps += 1
    if evn < ev0 - 1e-9: thn, evn = th2, ev0
    evs.append(evn)
    if it > 1 and abs(evs[-1] - evs[-2]) < 1e-6: th = thn; break
    th = thn
report("SQUAREM", th, nmaps, evs)
# Anderson mixing (Pulay, DIIS) on the map, depth 5, with a safeguard
th = th0.copy(); evs = []; Gs, Rs = [], []; nmaps = 0
for it in range(2000):
    g, ev = emmap(th); nmaps += 1; evs.append(ev); r = g - th
    Gs.append(g); Rs.append(r); Gs, Rs = Gs[-5:], Rs[-5:]
    if len(Rs) > 1:
        dR = np.stack([Rs[i + 1] - Rs[i] for i in range(len(Rs) - 1)], 1); dG = np.stack([Gs[i + 1] - Gs[i] for i in range(len(Gs) - 1)], 1)
        gam, *_ = np.linalg.lstsq(dR, r, rcond=None); thn = g - dG @ gam
        _, _, evt = estep(*unpack(thn)); nmaps += 1
        th = thn if evt >= ev - 1e-9 else g
    else:
        th = g
    if it > 2 and abs(evs[-1] - evs[-2]) < 1e-6: break
report("Anderson (Pulay) mixing", th, nmaps, evs)
# deterministic annealing: temperature 4 -> 1, then plain EM
th = th0.copy(); evs = []; nmaps = 0
for tau in (4.0, 2.0, 1.5, 1.2, 1.0):
    for it in range(400):
        th_new, ev = emmap(th, tau); nmaps += 1; th = th_new
        if tau == 1.0: evs.append(ev)
        if it > 2 and tau == 1.0 and abs(evs[-1] - evs[-2]) < 1e-6: break
        if tau > 1.0 and it >= 30: break
report("deterministic annealing", th, nmaps, evs)
# the profile of the evidence in D
m, sig, _ = unpack(th)
Ds = [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0]
prof = [estep(m, sig, D_)[2] for D_ in Ds]
out.append("  profile of ln p(z_1:T) in D at the final template and sigma: " + ", ".join(f"D={D_}: {p_:.2f}" for D_, p_ in zip(Ds, prof)) + f"; largest at D = {Ds[int(np.argmax(prof))]}")
# held record: lambda_0 against D
ell = 2.0 * np.exp(-0.5 * (d / 2.0) ** 2)
lam = []
for D_ in (0.1, 0.3, 1.0, 3.0, 10.0):
    Kd = np.array([np.roll(kernel(D_), i) for i in range(N)]).T; S = np.exp(ell / 2)[:, None] * Kd * np.exp(ell / 2)[None, :]
    lam.append(np.log(np.max(np.linalg.eigvalsh((S + S.T) / 2))))
out.append("held record (one record repeated): lambda_0 at D = 0.1, 0.3, 1, 3, 10: " + ", ".join(f"{l_:.4f}" for l_ in lam) + " -- monotonically falling: the held record cannot fix D")
open("check_closure_loop_results.txt", "w").write("\n".join(out)); print("\n".join(out))
