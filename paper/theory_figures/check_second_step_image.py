"""
check_second_step_image.py -- the second step of the game on real content: a new concept learned from pairs, in two steps or as one (equation check section 15, part 3), 2026-12-03.
Real content: two 33 x 33 patches of the photograph "camera" of scikit-image (scaled to [0, 1]); motion and response simulated. The frame walks in the plane, D* = 1.5.
  record    z_t = (patch A carried by s_t)        + sigma_z e_t,  weak:   sigma_z = 1.2 (3.5 times the content);
  response  F_t = (patch B carried by M s_t)      + sigma_F eta_t, strong: sigma_F = 0.15;
  the new concept: R^k = M_kl p_l, M = a (cos phi, -sin phi; sin phi, cos phi), a* = 2, phi* = 90 degrees (the response moves faster and at right angles: a second camera turned
  by a quarter and closer). The shifts by M s are done in Fourier space (exact, sub-pixel). T = 200. On a periodic grid of frames the new concept must respect the period: M is taken with whole entries ((0, -2), (2, 0)), so that
  s and s + n give the same response (a first run with a* = 1.5 broke this, the walk wandering beyond the grid, and a was not found). Unknowns: patch A, sigma_z, D; patch B, a, phi, sigma_F. Nothing given.
(S) two steps: the loop of the first step on the records alone, to its end; then, the posteriors frozen, the loop of the second on the responses (patch B by the responses carried back,
    a and phi by a search, coarse then fine).
(J) one maximisation of Eq. 16 in everything, the posterior of each frame given record and response; started from the end of (S), and from scratch (a and phi searched on the whole
    grid for the first 10 turns).
Usage: python3 check_second_step_image.py
"""
import numpy as np, skimage.data
from loop_lib import ring_dist, D_from_msd, forward_backward
rng = np.random.default_rng(51); out = []
im = skimage.data.camera().astype(float) / 255.0
n, T = 33, 200; A_true = im[80:80 + n, 144:144 + n].copy(); B_true = im[160:160 + n, 32:32 + n].copy()      # two patches of high contrast (rms 0.35, 0.38)
Dst, a_st, phi_st, sz_st, sF_st = 1.5, 2.0, 90.0, 1.2, 0.15
kk = np.fft.fftfreq(n); KY, KX = np.meshgrid(kk, kk, indexing="ij"); Kf = np.stack([KY.ravel(), KX.ravel()], 1)     # (n^2, 2)
sg = ring_dist(n); SY, SX = np.meshgrid(sg, sg, indexing="ij"); Sf = np.stack([SY.ravel(), SX.ravel()], 1)             # frames (n^2, 2), signed
def Mmat(a, phi): c, s_ = np.cos(np.deg2rad(phi)), np.sin(np.deg2rad(phi)); return a * np.array([[c, -s_], [s_, c]])
def fshift2(img, sh): return np.real(np.fft.ifft2(np.fft.fft2(img) * np.exp(-2j * np.pi * (KY * sh[0] + KX * sh[1]))))
cy = cx = 0.0; st = []; Z = np.zeros((T, n, n)); Fr = np.zeros((T, n, n)); Mt = Mmat(a_st, phi_st)
for t in range(T):
    cy += rng.normal(0, np.sqrt(2 * Dst)); cx += rng.normal(0, np.sqrt(2 * Dst)); s = np.array([round(cy), round(cx)]); st.append(s)
    Z[t] = np.roll(np.roll(A_true, s[0], 0), s[1], 1) + sz_st * rng.standard_normal((n, n)); Fr[t] = fshift2(B_true, Mt @ s) + sF_st * rng.standard_normal((n, n))
st = np.array(st); empD = [np.mean(np.diff(st[:, i]) ** 2) / 2 for i in range(2)]
Zf = Z.reshape(T, -1); FZ = np.fft.fft2(Z).reshape(T, -1); FF = np.fft.fft2(Fr).reshape(T, -1); sZ2 = np.sum(Zf ** 2, 1)[:, None]; sF2 = np.sum(Fr.reshape(T, -1) ** 2, 1)[:, None]
DYg, DXg = SY, SX
def K2(D): k = np.exp(-(DYg ** 2 + DXg ** 2) / (4 * D)); return k / k.sum()
def fb(L, D):
    K = K2(D); return forward_backward(L, np.fft.fft2(K), [np.fft.fft2(K * (DYg ** 2 + DXg ** 2) / 2)], (n, n))
def Lz(A, sz):
    corr = np.real(np.fft.ifft2((FZ * np.conj(np.fft.fft2(A).ravel())[None]).reshape(T, n, n))).reshape(T, -1)
    return -0.5 * (sZ2 - 2 * corr + np.sum(A ** 2)) / sz ** 2 - 0.5 * n * n * np.log(2 * np.pi * sz ** 2)
def phaseM(a, phi): return np.exp(-2j * np.pi * (Sf @ Mmat(a, phi).T) @ Kf.T)          # (frame, k)
def corrF(B, a, phi):
    C = np.conj(FF) * np.fft.fft2(B).ravel()[None]; return np.real(C @ phaseM(a, phi).T) / (n * n)        # F_t . (B carried by M s)
def LF(B, a, phi, sF): return -0.5 * (sF2 - 2 * corrF(B, a, phi) + np.sum(B ** 2)) / sF ** 2 - 0.5 * n * n * np.log(2 * np.pi * sF ** 2)
def closure_A(post):
    return np.real(np.fft.ifft2((np.conj(np.fft.fft2(post.reshape(T, n, n)).reshape(T, -1)) * FZ).reshape(T, n, n))).mean(0)
def closure_B(post, a, phi):
    W = post @ np.conj(phaseM(a, phi)); return np.real(np.fft.ifft2((FF * W).mean(0).reshape(n, n)))
def search(post, B, a0=None, phi0=None):
    G = post.T @ np.conj(FF); Bh = np.fft.fft2(B).ravel()[None]                          # G[s, k] = sum_t post_t(s) conj(F_t(k)): the objective for each (a, phi) is one sum
    obj = lambda a, phi: np.real(np.sum(G * Bh * phaseM(a, phi)))
    if a0 is None:
        cand = [(a, p) for a in np.arange(0.5, 2.51, 0.25) for p in np.arange(0, 360, 15)]
    else:
        cand = [(a, p) for a in np.arange(a0 - 0.1, a0 + 0.101, 0.05) for p in np.arange(phi0 - 6, phi0 + 6.01, 3)]
    a, p = max(cand, key=lambda q: obj(*q))
    fine = [(a_, p_) for a_ in np.arange(a - 0.04, a + 0.041, 0.01) for p_ in np.arange(p - 2, p + 2.01, 0.5)]
    return max(fine, key=lambda q: obj(*q))
def sig_of(post, L_like_res): return np.sqrt(np.sum(post * L_like_res) / (T * n * n))
def resF(B, a, phi): return sF2 - 2 * corrF(B, a, phi) + np.sum(B ** 2)
def resZ(A): return sZ2 - 2 * np.real(np.fft.ifft2((FZ * np.conj(np.fft.fft2(A).ravel())[None]).reshape(T, n, n))).reshape(T, -1) + np.sum(A ** 2)
SAVE = {}
def report(name, A, sz, D, B, a, phi, sF, turns, extra=""):
    post, _, ev = fb(Lz(A, sz) + LF(B, a, phi, sF), D)
    cc = np.real(np.fft.ifft2(np.fft.fft2(A) * np.conj(np.fft.fft2(A_true)))); gy, gx = np.unravel_index(np.argmax(cc), cc.shape); g = np.array([(gy + n // 2) % n - n // 2, (gx + n // 2) % n - n // 2])
    eA = np.sqrt(np.mean((np.roll(np.roll(A, -g[0], 0), -g[1], 1) - A_true) ** 2))
    eB = np.sqrt(np.mean((fshift2(B, -(Mmat(a, phi) @ g)) - B_true) ** 2))
    fr = Sf[np.argmax(post, 1)] + g - st; fr = (fr + n / 2) % n - n / 2; err = np.sqrt(np.sum(fr ** 2, 1))
    out.append(f"  {name:44s}: {turns:3d} turns; a = {a:.3f}, phi = {phi:.1f} deg (true {a_st}, {phi_st}); D = {D:.3f} (walk {np.mean(empD):.3f}); sigma_z {sz:.3f}, sigma_F {sF:.3f}; "
               f"error of patch A {eA:.4f}, of patch B {eB:.4f} (content rms {A_true.std():.3f}, {B_true.std():.3f}); frames: lost (> 2 px) {100 * np.mean(err > 2):.1f}%, rms of the rest {np.sqrt(np.mean(err[err <= 2] ** 2)) if np.any(err <= 2) else float('nan'):.2f} px; "
               f"ln p(z, F) {ev:.1f}{extra}")
    SAVE[name] = dict(A=np.roll(np.roll(A, -g[0], 0), -g[1], 1), B=fshift2(B, -(Mmat(a, phi) @ g)), eA=eA, eB=eB, ev=ev, a=a, phi=phi, D=D, lost=np.mean(err > 2))
    print(out[-1])
out.append(f"real content (camera, two 33 x 33 patches), D* = {Dst}, record sigma_z = {sz_st} (weak), response sigma_F = {sF_st}, new concept M = {a_st} x turn by {phi_st} deg, T = {T}")
madz = 1.4826 * np.median(np.abs(np.diff(Z, axis=1))) / np.sqrt(2); madF = 1.4826 * np.median(np.abs(np.diff(Fr, axis=1))) / np.sqrt(2)
A = np.zeros((n, n)); A[0, 0] = 3 * madz; sz, D = madz, 4.0; evs = []
for it in range(300):
    post, msd, ev = fb(Lz(A, sz), D); evs.append(ev); A = closure_A(post); sz = sig_of(post, resZ(A)); D = max(msd[0] / 2, 0.05) if False else D_from_msd(msd[0], n)
    if it > 3 and abs(evs[-1] - evs[-2]) < 1e-3: break
t1 = it + 1; post1, _, _ = fb(Lz(A, sz), D)
B = np.zeros((n, n)); B[0, 0] = 3 * madF; a, phi = search(post1, B); sF = madF
for it in range(100):
    B_old = B.copy(); B = closure_B(post1, a, phi); a, phi = search(post1, B, a, phi); sF = sig_of(post1, resF(B, a, phi))
    if np.max(np.abs(B - B_old)) < 1e-5: break
report("(S) two steps", A, sz, D, B, a, phi, sF, t1 + it + 1)
def joint(A, sz, D, B, a, phi, sF, maxit=200, global_turns=0):
    evs = []
    for it in range(maxit):
        post, msd, ev = fb(Lz(A, sz) + LF(B, a, phi, sF), D); evs.append(ev)
        A = closure_A(post); sz = sig_of(post, resZ(A)); D = D_from_msd(msd[0], n)
        B = closure_B(post, a, phi); a, phi = search(post, B, None if it < global_turns else a, None if it < global_turns else phi); sF = sig_of(post, resF(B, a, phi))
        if it > max(3, global_turns) and abs(evs[-1] - evs[-2]) < 1e-3: break
    return A, sz, D, B, a, phi, sF, it + 1, evs
res = joint(A, sz, D, B, a, phi, sF); report("(J) one maximisation, from the end of (S)", *res[:8], extra=f"; evidence monotone {np.all(np.diff(res[8]) > -1e-2)}")
A0 = np.zeros((n, n)); A0[0, 0] = 3 * madz; B0 = np.zeros((n, n)); B0[0, 0] = 3 * madF
res = joint(A0, madz, 4.0, B0, 1.0, 0.0, madF, global_turns=10); report("(J) one maximisation, from scratch", *res[:8], extra=f"; evidence monotone after the first 10 turns {np.all(np.diff(res[8][10:]) > -1e-2)}")
open("check_second_step_image_results.txt", "w").write("\n".join(out))

import pickle; pickle.dump(dict(SAVE=SAVE, A_true=A_true, B_true=B_true, Z0=Z[0], F0=Fr[0], empD=np.mean(empD)), open("fig_data_second_step.pkl", "wb"))
