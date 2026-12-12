"""
check_loop_video.py -- the loop of the first step on a real video (equation check section 14, part 3), 2026-12-03.
Data: realshort.mp4 of the test images of imageio (github.com/imageio/imageio-binaries), 36 frames of 240 x 320, a hand-held camera looking at a still scene (a plant by a window):
the frames move because the hand moves. Grey levels in [0, 1]. Nothing is known: not the scene, not the noise, not the step.
Model: the scene S is larger than a record; record t is the window of S at the frame s_t (two shifts, integers, |s| <= R), plus a white Gaussian background sigma:
z_t = S[R + s_t : R + s_t + h, ...] + e_t. The records are the central h x w = 160 x 224 window of each frame. The frame walks with a mean step v (the hand drifts) and D:
p(s_{t+1} - s_t) ~ exp(-(d - v)^2 / 4D), per axis, on the grid of frames (periodic, R = 32, wide enough for the drift).
E step: for every frame, the correlation of the record with the windows of S (FFT, 'valid'), the norm of each window (a box sum), the pass forwards and backwards.
M step (exact): S = the records placed at their frames, averaged over the posteriors (with the coverage of each pixel); sigma = the mean square residual; v and D = the posterior
mean and variance of the step between consecutive frames.
Start: S = the first record placed at the centre, sigma from the MAD of the differences of neighbouring pixels, D = 4, v = 0. Loop: EM and SQUAREM-free (plain) only, the map being large.
Reference: the frame-to-frame shifts by phase correlation (scikit-image), accumulated.
Usage: python3 check_loop_video.py
"""
import numpy as np, imageio.v3 as iio
from scipy.signal import fftconvolve
from skimage.registration import phase_cross_correlation
from loop_lib import forward_backward
out = []
V = iio.imread("data/realshort.mp4").astype(float).mean(-1) / 255.0; T, H, W = V.shape
h, w, R = 160, 224, 32
y0, x0 = (H - h) // 2, (W - w) // 2; Z = V[:, y0:y0 + h, x0:x0 + w].copy()
G = 2 * R + 1; g = np.arange(G) - R
dist = (np.arange(G) + G // 2) % G - G // 2                                    # signed step on the periodic grid of frames
DY, DX = np.meshgrid(dist, dist, indexing="ij")
def kern(Dy, Dx, vy, vx):
    k = np.exp(-(DY - vy) ** 2 / (4 * Dy) - (DX - vx) ** 2 / (4 * Dx)); return k / k.sum()
sumZ2 = np.sum(Z ** 2, (1, 2)); ones = np.ones((h, w))
def estep(S, sig, Dy, Dx, vy, vx, tau=1.0):
    win2 = fftconvolve(S ** 2, ones, mode="valid")                            # |window of S at each frame|^2, (G, G)
    L = np.stack([-(sumZ2[t] - 2 * fftconvolve(S, Z[t][::-1, ::-1], mode="valid") + win2) / (2 * sig ** 2) for t in range(T)]).reshape(T, -1) - 0.5 * h * w * np.log(2 * np.pi * sig ** 2)
    L = L / tau
    # the grid of frames as an image: index (i, j) <-> frame (g[i], g[j]); the step kernel is applied by FFT with the kernel centred at index 0
    K = kern(Dy, Dx, vy, vx); fts = [np.fft.fft2(K * DY), np.fft.fft2(K * DX), np.fft.fft2(K * DY ** 2), np.fft.fft2(K * DX ** 2)]
    post, mom, ev = forward_backward(L, np.fft.fft2(K), fts, (G, G))
    return post, mom, ev, L
def mstep(post, mom):
    P = post.reshape(T, G, G)
    num = sum(fftconvolve(P[t], Z[t], mode="full") for t in range(T)); cov = fftconvolve(P.sum(0), ones, mode="full")     # record t placed at the window of each frame
    S = np.where(cov > 1e-6, num / np.maximum(cov, 1e-6), 0.0)
    my, mx, m2y, m2x = mom; vy, vx = my, mx; Dy, Dx = max((m2y - my ** 2) / 2, 0.05), max((m2x - mx ** 2) / 2, 0.05)
    return S, vy, vx, Dy, Dx
def sigma_of(S, post):
    win2 = fftconvolve(S ** 2, ones, mode="valid")
    res = np.stack([sumZ2[t] - 2 * fftconvolve(S, Z[t][::-1, ::-1], mode="valid") + win2 for t in range(T)]).reshape(T, -1)
    return np.sqrt((post * res).sum() / (T * h * w))
dif = np.concatenate([(Z[:, 1:, :] - Z[:, :-1, :]).ravel(), (Z[:, :, 1:] - Z[:, :, :-1]).ravel()])
sig = 1.4826 * np.median(np.abs(dif - np.median(dif))) / np.sqrt(2)
def run(start, schedule):
    S = np.pad(Z[0], R, mode="edge") if start == "first record, edges extended" else np.pad(Z[0], R, mode="constant")
    sg = sig; Dy = Dx = 4.0; vy = vx = 0.0; evs = []; turns = 0
    for tau in schedule:
        for _ in range(5):
            post, mom, ev, L = estep(S, sg, Dy, Dx, vy, vx, tau); S, vy, vx, Dy, Dx = mstep(post, mom); sg = sigma_of(S, post); turns += 1
    for it in range(100):
        post, mom, ev, L = estep(S, sg, Dy, Dx, vy, vx); evs.append(ev); turns += 1
        S, vy, vx, Dy, Dx = mstep(post, mom); sg = sigma_of(S, post)
        if it > 2 and abs(evs[-1] - evs[-2]) < 1e-3: break
    post, mom, ev, L = estep(S, sg, Dy, Dx, vy, vx)
    pm = post.reshape(T, G, G); mean_fr = np.stack([(pm * g[None, :, None]).sum((1, 2)), (pm * g[None, None, :]).sum((1, 2))], 1)
    spread = np.sqrt(np.stack([(pm * (g[None, :, None] - mean_fr[:, 0, None, None]) ** 2).sum((1, 2)), (pm * (g[None, None, :] - mean_fr[:, 1, None, None]) ** 2).sum((1, 2))], 1)).mean(0)
    a = mean_fr - mean_fr[0]; b = -(ref - ref[0]); sgn = 1.0 if np.sum((a - b) ** 2) < np.sum((a + b) ** 2) else -1.0
    dev = np.sqrt(np.mean(np.sum((a - sgn * b) ** 2, 1)))
    cover = fftconvolve(pm.sum(0), ones, mode="full")
    out.append(f"  start: {start}; annealing {schedule if schedule else 'none'}: {turns} turns; ln p {ev:.1f}; evidence monotone after the annealing {np.all(np.diff(evs) > -1e-3)}; sigma {sg:.4f}; "
               f"step: v = ({vy:.2f}, {vx:.2f}) px, D = ({Dy:.3f}, {Dx:.3f}) px^2; frames: spread ({spread[0]:.2f}, {spread[1]:.2f}) px, path ({np.ptp(a[:, 0]):.0f}, {np.ptp(a[:, 1]):.0f}) px, "
               f"against the accumulated phase correlation rms {dev:.2f} px; scene covered {np.mean(cover > 0.5) * 100:.0f}%")
    print(out[-1]); return S
ref = [np.zeros(2)]
for t in range(1, T): ref.append(ref[-1] + phase_cross_correlation(Z[t - 1], Z[t], upsample_factor=10)[0])
ref = np.array(ref); steps_ref = np.diff(-(ref - ref[0]), axis=0)
out.append(f"realshort.mp4: {T} frames of {H} x {W}, records the central {h} x {w}; frames |s| <= {R}; sigma from the MAD of the differences {sig:.4f}, D = 4, v = 0")
out.append(f"  phase correlation (reference): mean step ({steps_ref[:, 0].mean():.2f}, {steps_ref[:, 1].mean():.2f}) px, half the variance of the step ({steps_ref[:, 0].var() / 2:.3f}, {steps_ref[:, 1].var() / 2:.3f}) px^2 (up to a common sign)")
run("first record, zeros around", [])
run("first record, edges extended", [])
S = run("first record, edges extended", [100, 30, 10, 3, 1.5])
np.savez("fig_data_video_shift.npz", S=S)
iio.imwrite("check_loop_video_scene.png", (np.clip(S, 0, 1) * 255).astype(np.uint8))
open("check_loop_video_results.txt", "w").write("\n".join(out)); print("\n".join(out))
