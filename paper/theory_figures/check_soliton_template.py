"""
check_soliton_template.py -- the record in the reference frame as solitons, Eqs. 34-35, with the kappa_n and the places fitted by the loop (equation check section 14, part 1), 2026-12-03.
A stream on a ring of 128, the frame walking with D* = 1, a white Gaussian background sigma* = 0.5, T = 400. The structure is NOT Gaussian:
  (a) skewed: (u/w)^2 e^{-u/w} for u > 0, w = 2, peak 1;   (b) flat top: 0.8 between two smooth edges 10 apart;   (c) two peaks, 1 and 0.7, 5 apart, width 1.5.
Two loops, the same otherwise:
  (F) the record in the reference frame free, one value for each pixel (128 numbers);
  (S_N) the record in the reference frame a record without reflection, Eq. 34, m(x) = c0 + 2 beta^2 d^2/dx^2 ln det(1 + A), A_mn = c_m c_n e^{-(k_m + k_n) x}/(k_m + k_n),
        c_n^2 = 2 k_n e^{2 k_n x_n}: 2N + 2 numbers (beta, the k_n, the places x_n, a base c0), N = 1 ... 5. Its closure: for a Gaussian background the evidence at the posteriors
        depends on the record only through |m - mbar|^2, mbar the free closure, so the numbers are a least-squares fit of Eq. 34 to mbar, warm-started from the turn before.
Reported: the record in the reference frame against the truth (rms per pixel, up to a shift), the frames, ln p, and ln p - (k/2) ln(T n) (k numbers; the comparison of classes with
the count of what is fitted, the approximation of Schwarz to the evidence), and the k_n, whose squares times beta^2 are the eigenvalues of beta^2 p^2 + m - c0: invariants.
Usage: python3 check_soliton_template.py
"""
import numpy as np
from itertools import combinations
from scipy.optimize import least_squares
from scipy.special import logsumexp
from loop_lib import F, iF, ring_dist, kernel1, D_from_msd, forward_backward
rng = np.random.default_rng(31); out = []
N, T, Dstar, sig_star = 128, 400, 1.0, 0.5; x = np.arange(N); d = ring_dist(N); u = d.astype(float)
shapes = {"(a) skewed": np.where(u > 0, (np.clip(u, 0, None) / 2.0) ** 2 * np.exp(-np.clip(u, 0, None) / 2.0), 0.0) / (4 * np.exp(-2.0)),
          "(b) flat top": 0.8 * 0.25 * (1 + np.tanh((u + 5) / 1.0)) * (1 - np.tanh((u - 5) / 1.0)),
          "(c) two peaks": 1.0 * np.exp(-0.5 * ((u + 2.5) / 1.5) ** 2) + 0.7 * np.exp(-0.5 * ((u - 2.5) / 1.5) ** 2)}
def soliton_record(p, Ns):
    beta = np.exp(p[0]); ks = np.exp(p[1:1 + Ns]); xs = p[1 + Ns:1 + 2 * Ns]; c0 = p[-1]
    c = np.sqrt(2 * ks) * np.exp(ks * xs); logs, rates = [], []
    for r in range(Ns + 1):
        for sub in combinations(range(Ns), r):
            if r == 0: logs.append(0.0); rates.append(0.0); continue
            sub = list(sub); Am = np.array([[c[m] * c[n_] / (ks[m] + ks[n_]) for n_ in sub] for m in sub])
            sgn, ld = np.linalg.slogdet(Am); logs.append(ld if sgn > 0 else -1e3); rates.append(2 * ks[sub].sum())
    logs = np.array(logs); rates = np.array(rates)
    lt = logs[:, None] - rates[:, None] * u[None, :]; w = np.exp(lt - logsumexp(lt, 0))
    m1 = (w * rates[:, None]).sum(0); m2 = (w * rates[:, None] ** 2).sum(0)
    return c0 + 2 * beta ** 2 * (m2 - m1 ** 2)
def run(true_m, mode, Ns=0, maxit=300):
    c = 20.0; Z = np.zeros((T, N)); tc = []
    r = np.random.default_rng(7)
    for t in range(T):
        c = (c + r.normal(0, np.sqrt(2 * Dstar))) % N; tc.append(round(c) % N); Z[t] = np.roll(true_m, tc[-1]) + sig_star * r.standard_normal(N)
    tc = np.array(tc); FZ = F(Z); sumZ2 = np.sum(Z ** 2, 1)[:, None]
    allv = Z.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med))
    m = np.zeros(N); m[0] = 3 * mad; sig, D = mad, 5.0; p = None; evs = []
    for it in range(maxit):
        L = -0.5 * (sumZ2 - 2 * iF(FZ * np.conj(F(m))[None, :]) + np.sum(m ** 2)) / sig ** 2 - 0.5 * N * np.log(2 * np.pi * sig ** 2)
        K = kernel1(D, N); post, msd, ev = forward_backward(L, F(K), [F(K * d ** 2)], (N,)); evs.append(ev)
        mbar = iF(np.conj(F(post)) * FZ).mean(0)
        if mode == "F" or it < 3:
            m = mbar
        else:
            if p is None:                                                       # first fit: centre the record, place the solitons around its peak
                sh = int(np.argmax(mbar)); mbar_c = np.roll(mbar, -sh)
                p0 = np.concatenate([[np.log(1.0)], np.log(np.linspace(0.6, 0.3, Ns)), np.linspace(-3, 3, Ns) if Ns > 1 else [0.0], [np.median(mbar)]])
                shift = sh
            mbar_c = np.roll(mbar, -shift)
            fit = least_squares(lambda q: soliton_record(q, Ns) - mbar_c, p if p is not None else p0, max_nfev=200)
            p = fit.x; m = np.roll(soliton_record(p, Ns), shift)
        sig = np.sqrt((post * (sumZ2 - 2 * iF(FZ * np.conj(F(m))[None, :]) + np.sum(m ** 2))).sum() / (T * N)); D = D_from_msd(msd[0], N)
        if it > 5 and abs(evs[-1] - evs[-2]) < 1e-4: break
    L = -0.5 * (sumZ2 - 2 * iF(FZ * np.conj(F(m))[None, :]) + np.sum(m ** 2)) / sig ** 2 - 0.5 * N * np.log(2 * np.pi * sig ** 2)
    K = kernel1(D, N); post, _, ev = forward_backward(L, F(K), [F(K * d ** 2)], (N,))
    cc = iF(F(m) * np.conj(F(true_m))); sh = int(np.argmax(cc)); err = np.sqrt(np.mean((np.roll(m, -sh) - true_m) ** 2))
    fr = (np.argmax(post, 1) - sh - tc + N / 2) % N - N / 2; fr = fr - np.median(fr)
    k = (N if mode == "F" else 2 * Ns + 2) + 2
    return dict(m=np.roll(m, -sh), ev=ev, bic=ev - 0.5 * k * np.log(T * N), err=err, fr=np.sqrt(np.mean(fr[np.abs(fr) <= 3] ** 2)), lost=np.mean(np.abs(fr) > 3), D=D, sig=sig, it=it + 1, p=p, k=k)
FIG = {}
for sname, true_m in shapes.items():
    out.append(f"{sname}: D* = {Dstar}, sigma* = {sig_star}, T = {T}")
    rows = [("free (128 values)", run(true_m, "F"))] + [(f"solitons, N = {Ns}", run(true_m, "S", Ns)) for Ns in range(1, 6)]
    best = max(rows, key=lambda r: r[1]["bic"])[0]
    for name, r in rows:
        extra = ""
        if r["p"] is not None:
            Ns = (len(r["p"]) - 2) // 2; beta = np.exp(r["p"][0]); ks = np.exp(r["p"][1:1 + Ns])
            extra = f"; beta {beta:.2f}, kappa_n {np.round(np.sort(ks)[::-1], 3).tolist()}, invariants beta^2 kappa_n^2 {np.round(np.sort(beta ** 2 * ks ** 2)[::-1], 3).tolist()}"
        out.append(f"   {name:18s}: {r['k']:3d} numbers; ln p {r['ev']:.1f}; ln p - (k/2) ln(Tn) {r['bic']:.1f}{'  <- chosen' if name == best else ''}; record rms error {r['err']:.4f}; "
                   f"frames rms {r['fr']:.2f} px, lost {100 * r['lost']:.1f}%; D {r['D']:.3f}; sigma {r['sig']:.4f}; {r['it']} turns{extra}")
    FIG[sname] = dict(true=true_m, rows={nm: (r['m'], r['bic'], r['err'], r['p']) for nm, r in rows}, best=best)
    print("\n".join(out[-7:]))
open("check_soliton_template_results.txt", "w").write("\n".join(out))

import pickle; pickle.dump(FIG, open("fig_data_solitons.pkl", "wb"))
