"""
check_loop_misc.py -- equation check section 12, part 3, 2026-12-03.
(3) The invariants along a stream, followed from one record to the next (the way of Car and Parrinello). Ring of 128, the reference record of three structures, the frame walking with
    D = 1, sigma 0.5, T = 400. For each record the held operator of the first way, S_t = e^{gamma z_t/2} e^{D p^2} e^{gamma z_t/2}, gamma = 0.1 (b^2 = 10). Its leading eigenpair:
    exact; or by applications of S_t (power steps) started from (a) a flat vector, (b) the leading eigenvector of the record before, carried by the most probable step of the frame
    (adiabatic following along the stream). Applications needed for lambda_0 to 1e-6 and an overlap of 0.9999.
(4) Records that do not follow each other: the same reference record, frames drawn independently and uniformly, T = 400. No step: the posterior of each frame is e^{l_t(s)}/sum,
    and the loop runs on the reference record and sigma alone. Starts: the point of the first way; a random record. EM and SQUAREM.
Usage: python3 check_loop_misc.py
"""
import numpy as np
from loop_lib import *
rng = np.random.default_rng(21); out = []
N, T = 128, 400; x = np.arange(N); d = ring_dist(N)
def gb(c, h, w): dd = (x - c + N / 2) % N - N / 2; return h * np.exp(-0.5 * (dd / w) ** 2)
true_m = gb(0, 1.0, 2.0) + gb(4, 0.6, 2.0) + gb(34, 0.8, 2.0)
# ---------------- (3) ----------------
D, sig, gam = 1.0, 0.5, 0.1
c = 20.0; Z = np.zeros((T, N)); tc = []
for t in range(T):
    c = (c + rng.normal(0, np.sqrt(2 * D))) % N; tc.append(round(c) % N); Z[t] = np.roll(true_m, tc[-1]) + sig * rng.standard_normal(N)
tc = np.array(tc)
Kmat = np.array([np.roll(kernel1(D, N), i) for i in range(N)])                     # circulant step
def S_apply(zt, v): h = np.exp(gam * zt / 2); return h * iF(F(h * v) * F(kernel1(D, N)))
def S_dense(zt): h = np.exp(gam * zt / 2); return h[:, None] * Kmat.T * h[None, :]
def power(zt, v0, lam_ex, psi_ex, maxk=500):
    v = v0 / np.linalg.norm(v0); k_l = k_o = None
    for k in range(1, maxk + 1):
        w = S_apply(zt, v); lam = np.log(v @ w); v = w / np.linalg.norm(w)
        if k_l is None and abs(lam - lam_ex) < 1e-6: k_l = k
        if k_o is None and abs(v @ psi_ex) > 0.9999: k_o = k
        if k_l and k_o: break
    return k_l or maxk, k_o or maxk, v
cold_l, cold_o, warm_l, warm_o = [], [], [], []; prev = None
for t in range(T):
    ev, ew = np.linalg.eigh(S_dense(Z[t])); lam_ex = np.log(ev[-1]); psi = ew[:, -1] * np.sign(ew[:, -1].sum())
    kl, ko, _ = power(Z[t], np.ones(N), lam_ex, psi); cold_l.append(kl); cold_o.append(ko)
    if prev is not None:
        step = (tc[t] - tc[t - 1] + N // 2) % N - N // 2          # the step as the loop would give it (here the most probable one, taken from the truth)
        kl, ko, _ = power(Z[t], np.roll(prev, step), lam_ex, psi); warm_l.append(kl); warm_o.append(ko)
    prev = psi
out.append(f"(3) invariants along a stream (gamma = {gam}, D = {D}, b^2 = {D / gam}): applications of S_t to reach lambda_0 within 1e-6 / an overlap of 0.9999 with psi_0: "
           f"from a flat vector, median {np.median(cold_l):.0f} / {np.median(cold_o):.0f} (90th percentile {np.percentile(cold_l, 90):.0f} / {np.percentile(cold_o, 90):.0f}); "
           f"from the eigenvector of the record before, carried by the step, median {np.median(warm_l):.0f} / {np.median(warm_o):.0f} (90th percentile {np.percentile(warm_l, 90):.0f} / {np.percentile(warm_o, 90):.0f})")
print(out[-1])
# ---------------- (4) ----------------
sig_star = 0.5; Zi = np.zeros((T, N)); tci = rng.integers(0, N, T)
for t in range(T): Zi[t] = np.roll(true_m, tci[t]) + sig_star * rng.standard_normal(N)
FZ = F(Zi); sumZ2 = np.sum(Zi ** 2, 1)[:, None]
def themap_i(th, tau=1.0):
    m, s = th[:N], np.exp(th[N])
    L = (-0.5 * (sumZ2 - 2 * iF(FZ * np.conj(F(m))[None, :]) + np.sum(m ** 2)) / s ** 2 - 0.5 * N * np.log(2 * np.pi * s ** 2)) / tau
    lmax = L.max(1, keepdims=True); E = np.exp(L - lmax); ev = float(np.sum(np.log(E.sum(1) / N)) + lmax.sum()); post = E / E.sum(1, keepdims=True)
    m2 = iF(np.conj(F(post)) * FZ).mean(0)
    s2 = np.sqrt((post * (sumZ2 - 2 * iF(FZ * np.conj(F(m2))[None, :]) + np.sum(m2 ** 2))).sum() / (T * N))
    return np.concatenate([m2, [np.log(s2)]]), ev
allv = Zi.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med)); pt = np.zeros(N); pt[0] = 3 * mad
out.append(f"(4) records that do not follow each other: frames independent and uniform, T = {T}, sigma* = {sig_star}; sigma from the MAD {mad:.3f}")
for sname, th0 in (("point", np.concatenate([pt, [np.log(mad)]])), ("random record", np.concatenate([0.3 * rng.standard_normal(N), [np.log(mad)]]))):
    for lname, runner in (("EM", lambda th: plain(themap_i, th)), ("SQUAREM", lambda th: squarem(themap_i, th))):
        th, nm, evs = runner(th0); m, s = th[:N], np.exp(th[N]); _, ev = themap_i(th)
        cc = iF(F(m) * np.conj(F(true_m))); sh = int(np.argmax(cc)); mm = np.roll(m, -sh)
        E_ = iF(FZ * np.conj(F(m))[None, :]); fr = (np.argmax(E_, 1) + sh - tci + N / 2) % N - N / 2
        out.append(f"   start {sname:13s} | {lname:7s}: {nm:4d} maps; ln p {ev:.2f}; sigma {s:.4f}; reference record rms error {np.sqrt(np.mean((mm - true_m) ** 2)):.3f}; "
                   f"frames: lost (> 3 px) {100 * np.mean(np.abs(fr) > 3):.1f}%, rms of the rest {np.sqrt(np.mean(fr[np.abs(fr) <= 3] ** 2)):.2f} px; evidence monotone {np.all(np.diff(evs) > -1e-6)}")
        print(out[-1])
open("check_loop_misc_results.txt", "w").write("\n".join(out))
