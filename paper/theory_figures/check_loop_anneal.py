"""
check_loop_anneal.py -- a hard case for the loop: does annealing help? (equation check section 13, part 2), 2026-12-03.
Records that do not follow each other (no memory), a ring of 128; the reference record holds two equal structures 30 apart plus a third, weaker, 12 from the first (heights 1, 1, 0.6,
width 2); a weak record: sigma* = 1.0 and 1.4; T = 300. Ten random starts (a random reference record of rms 0.3, sigma from the MAD). For each start: the plain loop, and an annealing
(the logarithm of the probability divided by a temperature 8, 5, 3, 2, 1.5, 1.2, 30 turns each, the reference record given a small random push of rms 0.05 at each temperature,
since the flat record is a fixed point at any temperature) followed by the plain loop. Reported: the spread of the final ln p over the starts,
how many starts reach the best value found, and the reference record against the truth.
Usage: python3 check_loop_anneal.py
"""
import numpy as np
from loop_lib import F, iF, plain
rng = np.random.default_rng(17); out = []
N, T = 128, 300; x = np.arange(N)
def gb(c, h, w): dd = (x - c + N / 2) % N - N / 2; return h * np.exp(-0.5 * (dd / w) ** 2)
true_m = gb(0, 1.0, 2.0) + gb(30, 1.0, 2.0) + gb(12, 0.6, 2.0)
for sig_star in (1.0, 1.4):
    tci = rng.integers(0, N, T); Z = np.stack([np.roll(true_m, tci[t]) + sig_star * rng.standard_normal(N) for t in range(T)])
    FZ = F(Z); sumZ2 = np.sum(Z ** 2, 1)[:, None]
    def themap(th, tau=1.0):
        m, s = th[:N], np.exp(th[N])
        L = (-0.5 * (sumZ2 - 2 * iF(FZ * np.conj(F(m))[None, :]) + np.sum(m ** 2)) / s ** 2 - 0.5 * N * np.log(2 * np.pi * s ** 2))
        Lt = L / tau; lmax = Lt.max(1, keepdims=True); E = np.exp(Lt - lmax); post = E / E.sum(1, keepdims=True)
        lm = L.max(1, keepdims=True); ev = float(np.sum(np.log(np.exp(L - lm).sum(1) / N)) + lm.sum())
        m2 = iF(np.conj(F(post)) * FZ).mean(0)
        s2 = np.sqrt((post * (sumZ2 - 2 * iF(FZ * np.conj(F(m2))[None, :]) + np.sum(m2 ** 2))).sum() / (T * N))
        return np.concatenate([m2, [np.log(s2)]]), ev
    def err(m):
        cc = iF(F(m) * np.conj(F(true_m))); sh = int(np.argmax(cc)); return np.sqrt(np.mean((np.roll(m, -sh) - true_m) ** 2))
    allv = Z.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med))
    _, ev_true = themap(np.concatenate([true_m, [np.log(sig_star)]]))
    res = {"plain": [], "annealing": []}
    for k in range(10):
        th0 = np.concatenate([0.3 * rng.standard_normal(N), [np.log(mad)]])
        for name, sched in (("plain", None), ("annealing", [8, 5, 3, 2, 1.5, 1.2])):
            th, nm, evs = plain(themap, th0, tol=1e-5, maxit=3000, tau_schedule=sched, kick=(N, 0.05) if sched else None, rng=rng)
            _, ev = themap(th); res[name].append((ev, err(th[:N]), nm))
    best = max(max(r[0] for r in res["plain"]), max(r[0] for r in res["annealing"]))
    out.append(f"sigma* = {sig_star} (signal-to-noise of the strongest pixel {1 / sig_star:.2f}), T = {T}; ln p at the true reference record {ev_true:.1f}; best found {best:.1f}")
    for name in ("plain", "annealing"):
        evs_ = np.array([r[0] for r in res[name]]); errs = np.array([r[1] for r in res[name]]); nms = np.array([r[2] for r in res[name]])
        hit = np.sum(evs_ > best - 1.0)
        out.append(f"  {name:9s}: {hit}/10 starts within 1 of the best; ln p from {evs_.min():.1f} to {evs_.max():.1f}; reference record rms error from {errs.min():.3f} to {errs.max():.3f}; "
                   f"maps median {np.median(nms):.0f}")
    print("\n".join(out[-3:]))
open("check_loop_anneal_results.txt", "w").write("\n".join(out))
