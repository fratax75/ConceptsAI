"""
check_loop_hard.py -- the loop of the first step on harder cases (equation check section 12, part 1), 2026-12-03.
(1) Several structures in one record, one frame: a ring of 128, the reference record holds three Gaussian structures (heights 1, 0.6, 0.8; the first two overlapping, 4 apart,
    width 2; the third 30 away), the frame walks with D* = 1, white Gaussian background sigma* = 0.5, T = 400. Three starts: the point of the first way; a random reference record;
    the point with D far too small (0.05). Three loops: plain EM, SQUAREM, and deterministic annealing (temperature 6, 4, 3, 2, 1.5, 1.2, 30 turns each) then EM.
(2) Two frame parameters: images of 32 x 32, the reference record holds two structures (a round one and an elongated one), the frame walks in the plane with D* = (1, 1),
    sigma* = 0.5, T = 300; the loop estimates D_x and D_y separately; start: the point, D = (4, 4).
Usage: python3 check_loop_hard.py
"""
import numpy as np
from loop_lib import *
rng = np.random.default_rng(5); out = []
# ---------------- (1) ----------------
N, T = 128, 400; Dstar, sig_star = 1.0, 0.5; x = np.arange(N); d = ring_dist(N)
def gb(c, h, w): dd = (x - c + N / 2) % N - N / 2; return h * np.exp(-0.5 * (dd / w) ** 2)
true_m = gb(0, 1.0, 2.0) + gb(4, 0.6, 2.0) + gb(34, 0.8, 2.0)
c = 20.0; Z = np.zeros((T, N)); tc = []
for t in range(T):
    c = (c + rng.normal(0, np.sqrt(2 * Dstar))) % N; tc.append(c); Z[t] = np.roll(true_m, int(round(c))) + sig_star * rng.standard_normal(N)
tc = np.round(np.array(tc)) % N
FZ = F(Z); sumZ2 = np.sum(Z ** 2, 1)[:, None]
def L_of(m, sig, tau=1.0):
    corr = iF(FZ * np.conj(F(m))[None, :]); return (-0.5 * (sumZ2 - 2 * corr + np.sum(m ** 2)) / sig ** 2 - 0.5 * N * np.log(2 * np.pi * sig ** 2)) / tau
def themap(th, tau=1.0):
    m, sig, D = th[:N], np.exp(th[N]), np.exp(th[N + 1]); K = kernel1(D, N)
    post, msd, ev = forward_backward(L_of(m, sig, tau), F(K), [F(K * d ** 2)], (N,))
    m2 = iF(np.conj(F(post)) * FZ).mean(0)
    res = sumZ2 - 2 * iF(FZ * np.conj(F(m2))[None, :]) + np.sum(m2 ** 2); s2 = np.sqrt((post * res).sum() / (T * N))
    return np.concatenate([m2, [np.log(s2), np.log(D_from_msd(msd[0], N))]]), ev
def evaluate(th):
    m, sig, D = th[:N], np.exp(th[N]), np.exp(th[N + 1]); K = kernel1(D, N)
    post, _, ev = forward_backward(L_of(m, sig), F(K), [F(K * d ** 2)], (N,))
    cc = iF(F(m) * np.conj(F(true_m))); sh = int(np.argmax(cc)); mm = np.roll(m, -sh)
    fr = (np.argmax(post, 1) - sh - tc + N / 2) % N - N / 2
    return ev, D, sig, np.sqrt(np.mean((mm - true_m) ** 2)), np.sqrt(np.mean((fr - np.median(fr)) ** 2))
allv = Z.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med))
pt = np.zeros(N); pt[0] = 3 * mad
starts = {"point, D = 5": np.concatenate([pt, [np.log(mad), np.log(5.0)]]),
          "random reference record, D = 5": np.concatenate([0.3 * rng.standard_normal(N), [np.log(mad), np.log(5.0)]]),
          "point, D = 0.05 (far too small)": np.concatenate([pt, [np.log(mad), np.log(0.05)]])}
truth = np.concatenate([true_m, [np.log(sig_star), np.log(Dstar)]])
evt = evaluate(themap(truth)[0])[0]
out.append(f"(1) three structures (1, 0.6 overlapping, 0.8), one frame; D* = {Dstar}, sigma* = {sig_star}; MAD start sigma = {mad:.3f}; evidence of the loop started at the truth {evt:.2f}")
for sname, th0 in starts.items():
    for lname, runner in (("EM", lambda th: plain(themap, th)), ("SQUAREM", lambda th: squarem(themap, th)),
                          ("annealing + EM", lambda th: plain(themap, th, tau_schedule=[6, 4, 3, 2, 1.5, 1.2]))):
        th, nm, evs = runner(th0)
        ev, D, sig, terr, ferr = evaluate(th)
        out.append(f"   start: {sname:32s} | {lname:15s}: {nm:4d} maps; ln p {ev:.2f} ({ev - evt:+.2f} from the truth's loop); D {D:.3f}, sigma {sig:.4f}; template rms error {terr:.3f}; frames rms {ferr:.2f} px")
print("\n".join(out))
# ---------------- (2) two frame parameters ----------------
n, T2 = 32, 300; Dst2 = (1.0, 1.0); sig2 = 0.5
g = np.arange(n); X, Y = np.meshgrid(g, g, indexing="ij"); dg = ring_dist(n); DX, DY = np.meshgrid(dg, dg, indexing="ij")
def blob(cx, cy, h, wx, wy, th=0.0):
    dx = (X - cx + n / 2) % n - n / 2; dy = (Y - cy + n / 2) % n - n / 2; u = np.cos(th) * dx + np.sin(th) * dy; v = -np.sin(th) * dx + np.cos(th) * dy
    return h * np.exp(-0.5 * (u ** 2 / wx ** 2 + v ** 2 / wy ** 2))
true2 = blob(0, 0, 1.0, 1.5, 1.5) + blob(6, 3, 0.8, 1.2, 3.0, 0.5)
cx, cy = 10.0, 10.0; Z2 = np.zeros((T2, n * n)); tcs = []
for t in range(T2):
    cx = (cx + rng.normal(0, np.sqrt(2 * Dst2[0]))) % n; cy = (cy + rng.normal(0, np.sqrt(2 * Dst2[1]))) % n
    tcs.append((round(cx) % n, round(cy) % n)); Z2[t] = (np.roll(np.roll(true2, int(round(cx)), 0), int(round(cy)), 1) + sig2 * rng.standard_normal((n, n))).ravel()
tcs = np.array(tcs); FZ2 = np.fft.fft2(Z2.reshape(T2, n, n)); sumZ22 = np.sum(Z2 ** 2, 1)[:, None]
def K2(Dx, Dy):
    k = np.exp(-DX ** 2 / (4 * Dx) - DY ** 2 / (4 * Dy)); return k / k.sum()
def themap2(th, tau=1.0):
    m = th[:n * n].reshape(n, n); sig, Dx, Dy = np.exp(th[n * n:])
    corr = np.real(np.fft.ifft2(FZ2 * np.conj(np.fft.fft2(m))[None])).reshape(T2, -1)
    L = (-0.5 * (sumZ22 - 2 * corr + np.sum(m ** 2)) / sig ** 2 - 0.5 * n * n * np.log(2 * np.pi * sig ** 2)) / tau
    K = K2(Dx, Dy); post, msd, ev = forward_backward(L, np.fft.fft2(K), [np.fft.fft2(K * DX ** 2), np.fft.fft2(K * DY ** 2)], (n, n))
    P = post.reshape(T2, n, n); m2 = np.real(np.fft.ifft2(np.conj(np.fft.fft2(P)) * FZ2)).mean(0)
    res = sumZ22 - 2 * np.real(np.fft.ifft2(FZ2 * np.conj(np.fft.fft2(m2))[None])).reshape(T2, -1) + np.sum(m2 ** 2)
    s2 = np.sqrt((post * res).sum() / (T2 * n * n))
    return np.concatenate([m2.ravel(), np.log([s2, D_from_msd(msd[0], n), D_from_msd(msd[1], n)])]), ev
allv = Z2.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med))
p0 = np.zeros(n * n); p0[0] = 3 * mad
th0 = np.concatenate([p0, np.log([mad, 4.0, 4.0])])
res2 = []
for lname, runner in (("EM", lambda th: plain(themap2, th)), ("SQUAREM", lambda th: squarem(themap2, th))):
    th, nm, evs = runner(th0); m = th[:n * n].reshape(n, n); sig, Dx, Dy = np.exp(th[n * n:])
    cc = np.real(np.fft.ifft2(np.fft.fft2(m) * np.conj(np.fft.fft2(true2)))); i, j = np.unravel_index(np.argmax(cc), cc.shape)
    mm = np.roll(np.roll(m, -i, 0), -j, 1)
    out.append(f"(2) two frame parameters, {n} x {n}, T = {T2}, D* = {Dst2}, sigma* = {sig2}, start: point, D = (4, 4), sigma from the MAD {mad:.3f} | {lname}: {nm} maps; "
               f"D = ({Dx:.3f}, {Dy:.3f}), sigma {sig:.4f}; template rms error {np.sqrt(np.mean((mm - true2) ** 2)):.3f} (heights {mm.max():.2f}); evidence monotone {np.all(np.diff(evs) > -1e-6)}")
    print(out[-1])
open("check_loop_hard_results.txt", "w").write("\n".join(out))
