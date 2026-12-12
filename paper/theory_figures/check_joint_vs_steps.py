"""
check_joint_vs_steps.py -- the two steps of the game done in turn, or as one maximisation (equation check section 15, part 1), 2026-12-03.
A stream on a ring of 127 (odd: the shifts in Fourier space are exact). The known concept Q is the shift; the new concept R is a shift at another rate, R = a p, unknown a.
  record    z_t = (m carried by s_t) + sigma_z e_t,            weak: sigma_z = 1.5, m a bump of height 1 and width 3;
  response  F_t = (r carried by a s_t) + sigma_F eta_t,         a* = -2 (the response moves twice as fast and the other way), r two bumps, sigma_F = 0.5;
  the frame walks with D* = 1; T = 300. Unknowns: m, sigma_z, D (first step); r, a, sigma_F (second step).
(S) In two steps: the loop of the first step on the records alone, to its end; then, with those posteriors of the frames frozen, the loop of the second step on the responses
    (r the responses carried back by a s and averaged over the posteriors; a by a search on a grid, refined; sigma_F).
(J) As one: the same function, Eq. 16, made largest in everything together: the posterior of each frame given the record AND the response (the operator of Eq. 21 with the l of
    Eq. 27), and the closures of all the unknowns at each turn. Started from the end of (S), and from scratch.
Reported: a, the error of m and of r, the frames, D, and ln p(z, F) of each solution.
Usage: python3 check_joint_vs_steps.py
"""
import numpy as np
from loop_lib import ring_dist, kernel1, D_from_msd, forward_backward
rng = np.random.default_rng(41); out = []
N, T = 127, 300; x = np.arange(N); d = ring_dist(N); k = np.fft.fftfreq(N)            # cycles per pixel
Dst, a_st, sz_st, sF_st = 1.0, -2.0, 1.5, 0.5
def gb(c, h, w): dd = (x - c + N / 2) % N - N / 2; return h * np.exp(-0.5 * (dd / w) ** 2)
true_m = gb(0, 1.0, 3.0); true_r = gb(0, 1.0, 2.0) + gb(10, 0.8, 2.0)
def fshift(v, sh): return np.real(np.fft.ifft(np.fft.fft(v) * np.exp(-2j * np.pi * k * sh)))
c = 0.0; s_true = []; Z = np.zeros((T, N)); Fr = np.zeros((T, N))
for t in range(T):
    c = c + rng.normal(0, np.sqrt(2 * Dst)); st = int(round(c)); s_true.append(st)
    Z[t] = fshift(true_m, st) + sz_st * rng.standard_normal(N); Fr[t] = fshift(true_r, a_st * st) + sF_st * rng.standard_normal(N)
s_true = np.array(s_true); emp_D = np.mean(np.diff(s_true) ** 2) / 2
S = (x + N // 2) % N - N // 2                                                            # the frames, as signed shifts
FZ = np.fft.fft(Z); FF = np.fft.fft(Fr); sZ2 = np.sum(Z ** 2, 1)[:, None]; sF2 = np.sum(Fr ** 2, 1)[:, None]
def Lz(m, sz):
    corr = np.real(np.fft.ifft(FZ * np.conj(np.fft.fft(m))[None, :]))                  # corr[t, j] = sum_x z_t(x) m(x - j), j the frame S[j] (mod N)
    return -0.5 * (sZ2 - 2 * corr + np.sum(m ** 2)) / sz ** 2 - 0.5 * N * np.log(2 * np.pi * sz ** 2)
def phase(a): return np.exp(-2j * np.pi * np.outer(a * S, k))                          # (frame, k): e^{-2 pi i k a s}
def LF(r, a, sF):
    Rs = np.real(np.fft.ifft(np.fft.fft(r)[None, :] * phase(a), axis=1))                 # r carried by a s, for every frame
    return -0.5 * (sF2 - 2 * Fr @ Rs.T + np.sum(r ** 2)) / sF ** 2 - 0.5 * N * np.log(2 * np.pi * sF ** 2)
def closure_r(post, a): W = post @ np.conj(phase(a)); return np.real(np.fft.ifft((FF * W).mean(0)))
def search_a(post, r, a0=None):
    def obj(a):
        Rs = np.real(np.fft.ifft(np.fft.fft(r)[None, :] * phase(a), axis=1)); return np.sum(post * (Fr @ Rs.T))
    grid = np.arange(-3, 3.001, 0.1) if a0 is None else np.arange(a0 - 0.3, a0 + 0.301, 0.05)
    a = grid[np.argmax([obj(g) for g in grid])]; fine = np.arange(a - 0.06, a + 0.0601, 0.005); return fine[np.argmax([obj(g) for g in fine])]
def fb(L, D):
    K = kernel1(D, N); return forward_backward(L, np.fft.fft(K), [np.fft.fft(K * d ** 2)], (N,))
def step1_closures(post, msd):
    m = np.real(np.fft.ifft(np.conj(np.fft.fft(post)) * FZ)).mean(0)
    sz = np.sqrt((post * (sZ2 - 2 * np.real(np.fft.ifft(FZ * np.conj(np.fft.fft(m))[None, :])) + np.sum(m ** 2))).sum() / (T * N))
    return m, sz, D_from_msd(msd[0], N)
def sF_of(post, r, a): return np.sqrt(np.sum(post * -2 * sF_of.helper(r, a)) / (T * N)) if False else np.sqrt(np.sum(post * (sF2 - 2 * Fr @ np.real(np.fft.ifft(np.fft.fft(r)[None, :] * phase(a), axis=1)).T + np.sum(r ** 2))) / (T * N))
def evidence(m, sz, D, r, a, sF): return fb(Lz(m, sz) + LF(r, a, sF), D)[2]
def report(name, m, sz, D, r, a, sF, turns):
    post, _, ev = fb(Lz(m, sz) + LF(r, a, sF), D)
    cc = np.real(np.fft.ifft(np.fft.fft(m) * np.conj(np.fft.fft(true_m)))); g = int(np.argmax(cc)); g = (g + N // 2) % N - N // 2   # gauge: m = true_m carried by g
    em = np.sqrt(np.mean((fshift(m, -g) - true_m) ** 2)); er = np.sqrt(np.mean((fshift(r, -a * g) - true_r) ** 2)) if abs(a) > 0.2 else np.nan
    fr = (S[np.argmax(post, 1)] - g - s_true + N / 2) % N - N / 2
    out.append(f"  {name:38s}: {turns:4d} turns; a = {a:+.3f} (true {a_st}); D = {D:.3f} (walk {emp_D:.3f}); sigma_z {sz:.3f}, sigma_F {sF:.3f}; error of m {em:.3f}, of r {er:.3f}; "
               f"frames: rms {np.sqrt(np.mean(fr[np.abs(fr) <= 5] ** 2)):.2f} px, lost (> 5 px) {100 * np.mean(np.abs(fr) > 5):.1f}%; ln p(z, F) {ev:.1f}")
    print(out[-1])
out.append(f"record weak (sigma_z {sz_st}, bump height 1 width 3), response strong (sigma_F {sF_st}), a* = {a_st}, D* = {Dst}, T = {T}")
allz = Z.ravel(); madz = 1.4826 * np.median(np.abs(allz - np.median(allz))); allF = Fr.ravel(); madF = 1.4826 * np.median(np.abs(allF - np.median(allF)))
# (S) two steps
m = np.zeros(N); m[0] = 3 * madz; sz, D = madz, 4.0; evs = []
for it in range(500):
    post, msd, ev = fb(Lz(m, sz), D); evs.append(ev); m, sz, D = step1_closures(post, msd)
    if it > 3 and abs(evs[-1] - evs[-2]) < 1e-4: break
t1 = it + 1; post1, _, _ = fb(Lz(m, sz), D)
r = np.zeros(N); r[0] = 3 * madF; a = search_a(post1, r); sF = madF
for it in range(200):
    r_old = r.copy(); r = closure_r(post1, a); a = search_a(post1, r, a); sF = sF_of(post1, r, a)
    if np.max(np.abs(r - r_old)) < 1e-6: break
report("(S) two steps", m, sz, D, r, a, sF, t1 + it + 1); S_sol = (m.copy(), sz, D, r.copy(), a, sF)
# (J) one maximisation
def joint(m, sz, D, r, a, sF, maxit=500, global_turns=0):
    evs = []
    for it in range(maxit):
        post, msd, ev = fb(Lz(m, sz) + LF(r, a, sF), D); evs.append(ev)
        m, sz, D = step1_closures(post, msd); r = closure_r(post, a); a = search_a(post, r, None if it < global_turns else a); sF = sF_of(post, r, a)
        if it > max(3, global_turns) and abs(evs[-1] - evs[-2]) < 1e-4: break
    return m, sz, D, r, a, sF, it + 1, evs
m2, sz2, D2, r2, a2, sF2_, nt, evs = joint(*S_sol)
report("(J) one maximisation, from the end of (S)", m2, sz2, D2, r2, a2, sF2_, nt)
out[-1] += f"; evidence monotone {np.all(np.diff(evs) > -1e-3)}"
m0 = np.zeros(N); m0[0] = 3 * madz; r0 = np.zeros(N); r0[0] = 3 * madF
post_flat = np.full((T, N), 1.0 / N); a0 = 1.0
m3, sz3, D3, r3, a3, sF3, nt3, evs3 = joint(m0, madz, 4.0, r0, a0, madF)
report("(J) one maximisation, from scratch (a = 1)", m3, sz3, D3, r3, a3, sF3, nt3)
out[-1] += f"; evidence monotone {np.all(np.diff(evs3) > -1e-3)}  [a searched near its last value only]"
m4, sz4, D4, r4, a4, sF4, nt4, evs4 = joint(m0, madz, 4.0, r0, a0, madF, global_turns=15)
report("(J) one maximisation, from scratch (a = 1)", m4, sz4, D4, r4, a4, sF4, nt4)
out[-1] += f"; evidence monotone after the first 15 turns {np.all(np.diff(evs4[15:]) > -1e-3)}  [a searched on the whole grid for the first 15 turns]"
open("check_joint_vs_steps_results.txt", "w").write("\n".join(out))
