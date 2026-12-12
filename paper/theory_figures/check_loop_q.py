"""
check_loop_q.py -- the loop with a background that is not Gaussian, q fitted from the histogram (equation check section 12, part 2), 2026-12-03.
A stream on a ring of 128, the reference record of three structures as in check_loop_hard.py, D* = 1, T = 400. The background: Gaussian of sigma 0.3 plus 5% impulsive pixels,
uniform on [-3, 3] (hot and dead pixels). Two learners, the same loop otherwise:
  (G) q Gaussian, sigma from the MAD then the mean square residual (the closure of check_loop_hard.py);
  (H) q from the histogram: start, the histogram of all the values of all the records (the bulk is the background), smoothed; closure, the histogram of the residuals weighted by
      the posteriors (the 5 most probable frames of each record: a sparse step, allowed by Neal and Hinton), smoothed; ln q tabulated. The potential of each record at each
      frame is sum_x ln q(z_t(x) - m(x - s)); the reference record maximises, pixel by pixel, the posterior-weighted sum of ln q of the residuals (a search on a grid, refined).
Reported: the step, the reference record and the frames against the truth, and the evidence.
Usage: python3 check_loop_q.py
"""
import numpy as np
from loop_lib import *
rng = np.random.default_rng(9); out = []
N, T, Dstar = 128, 400, 1.0; x = np.arange(N); d = ring_dist(N)
def gb(c, h, w): dd = (x - c + N / 2) % N - N / 2; return h * np.exp(-0.5 * (dd / w) ** 2)
true_m = gb(0, 1.0, 2.0) + gb(4, 0.6, 2.0) + gb(34, 0.8, 2.0)
c = 20.0; Z = np.zeros((T, N)); tc = []
for t in range(T):
    c = (c + rng.normal(0, np.sqrt(2 * Dstar))) % N; tc.append(round(c) % N)
    e = 0.3 * rng.standard_normal(N); hot = rng.random(N) < 0.05; e[hot] = rng.uniform(-3, 3, hot.sum())
    Z[t] = np.roll(true_m, tc[-1]) + e
tc = np.array(tc); dd = (np.diff(tc) + N / 2) % N - N / 2; D_emp = np.mean(dd ** 2) / 2
idx = (x[None, :] - x[:, None]) % N                                         # idx[s, x] = x - s
def report(name, m, D, ev, post, extra=""):
    cc = iF(F(m) * np.conj(F(true_m))); sh = int(np.argmax(cc)); mm = np.roll(m, -sh)
    fr = (np.argmax(post, 1) - sh - tc + N / 2) % N - N / 2; bad = np.mean(np.abs(fr - np.median(fr)) > 3)
    out.append(f"  {name}: D {D:.3f} (empirical {D_emp:.3f}); reference record rms error {np.sqrt(np.mean((mm - true_m) ** 2)):.3f}, heights {mm[0]:.2f}, {mm[4]:.2f}, {mm[34]:.2f} "
               f"(true {true_m[0]:.2f}, {true_m[4]:.2f}, {true_m[34]:.2f} at those pixels); frames: rms {np.sqrt(np.mean((fr - np.median(fr))[np.abs(fr - np.median(fr)) <= 3] ** 2)):.2f} px, lost (> 3 px) {100 * bad:.1f}%; ln p {ev:.1f}{extra}")
# (G) Gaussian learner
FZ = F(Z); sumZ2 = np.sum(Z ** 2, 1)[:, None]
allv = Z.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med))
m = np.zeros(N); m[0] = 3 * mad; sig, D = mad, 5.0; evs = []
for it in range(400):
    L = -0.5 * (sumZ2 - 2 * iF(FZ * np.conj(F(m))[None, :]) + np.sum(m ** 2)) / sig ** 2 - 0.5 * N * np.log(2 * np.pi * sig ** 2)
    K = kernel1(D, N); post, msd, ev = forward_backward(L, F(K), [F(K * d ** 2)], (N,)); evs.append(ev)
    m = iF(np.conj(F(post)) * FZ).mean(0)
    sig = np.sqrt((post * (sumZ2 - 2 * iF(FZ * np.conj(F(m))[None, :]) + np.sum(m ** 2))).sum() / (T * N)); D = D_from_msd(msd[0], N)
    if it > 2 and abs(evs[-1] - evs[-2]) < 1e-6: break
out.append(f"background: Gaussian sigma 0.3 + 5% impulsive pixels on [-3, 3]; T = {T}, D* = {Dstar}; MAD of all values {mad:.3f}")
report(f"(G) Gaussian q ({it + 1} turns, sigma {sig:.3f})", m, D, ev, post)
# (H) histogram learner
grid = np.linspace(-6, 6, 1201); gs = grid[1] - grid[0]
def lnq_from(samples, weights=None, bw=0.06):
    h, _ = np.histogram(samples, bins=np.append(grid - gs / 2, grid[-1] + gs / 2), weights=weights)
    kern = np.exp(-0.5 * (np.arange(-60, 61) * gs / bw) ** 2); h = np.convolve(h, kern / kern.sum(), mode="same") + 1e-6 * h.sum() / len(h)
    h = h / (h.sum() * gs); return np.log(h)
lnq = lnq_from(allv - med)
lnqf = lambda r: np.interp(r, grid, lnq)
m = np.zeros(N); m[0] = 3 * mad; D = 5.0; evs = []; cand = np.linspace(-0.5, 1.5, 81)
for it in range(60):
    R = Z[:, None, :] - m[idx][None, :, :]                                      # residual of record t at frame s, pixel x
    L = lnqf(R).sum(2)
    K = kernel1(D, N); post, msd, ev = forward_backward(L, F(K), [F(K * d ** 2)], (N,)); evs.append(ev)
    top = np.argsort(post, 1)[:, -5:]; wts = np.take_along_axis(post, top, 1); wts /= wts.sum(1, keepdims=True)
    # reference record: pixel by pixel, the value that maximises the posterior-weighted sum of ln q of the residuals
    V = np.stack([np.roll(Z[t], -top[t, k]) for t in range(T) for k in range(5)]); Wt = wts.ravel()        # records carried back by the top frames
    score = np.stack([(Wt[:, None] * lnqf(V - c_)).sum(0) for c_ in cand]); j = np.argmax(score, 0)
    jl, jr = np.clip(j - 1, 0, len(cand) - 1), np.clip(j + 1, 0, len(cand) - 1)
    a_ = score[jl, x]; b_ = score[j, x]; c2 = score[jr, x]; den = a_ - 2 * b_ + c2
    m = cand[j] + np.where(np.abs(den) > 1e-12, 0.5 * (a_ - c2) / den, 0) * (cand[1] - cand[0])
    lnq = lnq_from((V - m[None, :]).ravel(), np.repeat(Wt, N)); lnqf = lambda r, l=lnq: np.interp(r, grid, l)
    D = D_from_msd(msd[0], N)
    if it > 2 and abs(evs[-1] - evs[-2]) < 1e-3: break
qs = np.exp(lnq); core = np.sum(qs[np.abs(grid) < 1]) * gs
report(f"(H) q from the histogram ({it + 1} turns)", m, D, ev, post, extra=f"; the learned q holds {100 * (1 - core):.1f}% of its mass beyond |r| > 1 (true: {100 * (0.05 * 4 / 6 + 0.95 * 0.0009):.1f}%)")
open("check_loop_q_results.txt", "w").write("\n".join(out)); print("\n".join(out))
