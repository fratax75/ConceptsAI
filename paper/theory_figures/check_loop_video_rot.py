"""
check_loop_video_rot.py -- the real video with a turn among the frame parameters (equation check section 14, part 3b), 2026-12-03.
As check_loop_video.py (realshort.mp4, the central 160 x 224 window, frames |s| <= 32), but the frame is (s_y, s_x, theta): a hand turns as well as it moves. Each record is turned
back by -theta about its centre (linear interpolation, with the mask of the pixels that stay inside) and compared with the window of the scene at s; theta on 17 values from -12 to
+12 degrees. The step: a mean v and a D for each of the three parameters. The scene: the records turned back and placed at their frames, averaged over the posteriors.
Start: the scene the first record with its edges extended; an annealing 100, 30, 10, 3, 1.5 then the plain loop.
Usage: python3 check_loop_video_rot.py [largest angle, default 12; 21 for the wider run]
"""
import numpy as np, imageio.v3 as iio
from scipy.signal import fftconvolve
from scipy.ndimage import rotate
from skimage.registration import phase_cross_correlation
from loop_lib import forward_backward
out = []
V = iio.imread("data/realshort.mp4").astype(float).mean(-1) / 255.0; T, H, W = V.shape
h, w, R = 160, 224, 32; y0, x0 = (H - h) // 2, (W - w) // 2; Z = V[:, y0:y0 + h, x0:x0 + w].copy()
import sys
AMAX = float(sys.argv[1]) if len(sys.argv) > 1 else 12.0
angles = np.arange(-AMAX, AMAX + 0.01, 1.5); NA = len(angles); G = 2 * R + 1; g = np.arange(G) - R
ZR = np.stack([[rotate(Z[t], -a, reshape=False, order=1, mode="constant") for a in angles] for t in range(T)])        # (T, NA, h, w)
MR = np.stack([rotate(np.ones((h, w)), -a, reshape=False, order=1, mode="constant") > 0.999 for a in angles]).astype(float)
ZR = ZR * MR[None]
nA = MR.reshape(NA, -1).sum(1); sumZR2 = np.sum(ZR ** 2, (2, 3))                                                       # (T, NA)
dist = (np.arange(G) + G // 2) % G - G // 2; dA = (np.arange(NA) + NA // 2) % NA - NA // 2
DY, DX, DA = np.meshgrid(dist, dist, dA, indexing="ij")
def kern(D, v):
    k = np.exp(-(DY - v[0]) ** 2 / (4 * D[0]) - (DX - v[1]) ** 2 / (4 * D[1]) - (DA - v[2]) ** 2 / (4 * D[2])); return k / k.sum()
def lik(S, sig, tau=1.0):
    L = np.zeros((T, G, G, NA))
    for a in range(NA):
        win2 = fftconvolve(S ** 2, MR[a][::-1, ::-1], mode="valid")
        for t in range(T):
            L[t, :, :, a] = -(sumZR2[t, a] - 2 * fftconvolve(S, ZR[t, a][::-1, ::-1], mode="valid") + win2) / (2 * sig ** 2) - 0.5 * nA[a] * np.log(2 * np.pi * sig ** 2)
    return L.reshape(T, -1) / tau
def loop(schedule):
    S = np.pad(Z[0], R, mode="edge"); dif = np.concatenate([(Z[:, 1:] - Z[:, :-1]).ravel(), (Z[:, :, 1:] - Z[:, :, :-1]).ravel()])
    sig = 1.4826 * np.median(np.abs(dif - np.median(dif))) / np.sqrt(2); D = np.array([4.0, 4.0, 2.0]); v = np.zeros(3); evs = []; turns = 0
    for tau in schedule + [1.0] * 60:
        K = kern(D, v); fts = [np.fft.fftn(K * A) for A in (DY, DX, DA, DY ** 2, DX ** 2, DA ** 2)]
        post, mom, ev = forward_backward(lik(S, sig, tau), np.fft.fftn(K), fts, (G, G, NA)); turns += 1
        P = post.reshape(T, G, G, NA)
        num = sum(fftconvolve(P[t, :, :, a], ZR[t, a], mode="full") for t in range(T) for a in range(NA))
        cov = sum(fftconvolve(P[:, :, :, a].sum(0), MR[a], mode="full") for a in range(NA))
        S = np.where(cov > 1e-6, num / np.maximum(cov, 1e-6), np.pad(Z[0], R, mode="edge"))
        res = 0.0; npx = 0.0
        for a in range(NA):
            win2 = fftconvolve(S ** 2, MR[a][::-1, ::-1], mode="valid")
            for t in range(T):
                r = sumZR2[t, a] - 2 * fftconvolve(S, ZR[t, a][::-1, ::-1], mode="valid") + win2; res += np.sum(P[t, :, :, a] * r); npx += P[t, :, :, a].sum() * nA[a]
        sig = np.sqrt(res / npx)
        m1 = np.array(mom[:3]); m2 = np.array(mom[3:]); v = m1; D = np.maximum((m2 - m1 ** 2) / 2, 0.02)
        if tau == 1.0:
            evs.append(ev)
            if len(evs) > 3 and abs(evs[-1] - evs[-2]) < 1e-3: break
    return S, sig, D, v, post, evs, turns
S, sig, D, v, post, evs, turns = loop([100.0, 30.0, 10.0, 3.0, 1.5])
P = post.reshape(T, G, G, NA)
mean_fr = np.stack([(P * g[None, :, None, None]).sum((1, 2, 3)), (P * g[None, None, :, None]).sum((1, 2, 3)), (P * angles[None, None, None, :]).sum((1, 2, 3))], 1)
ref = [np.zeros(2)]
for t in range(1, T): ref.append(ref[-1] + phase_cross_correlation(Z[t - 1], Z[t], upsample_factor=10)[0])
ref = np.array(ref); a_ = mean_fr[:, :2] - mean_fr[0, :2]; b_ = -(ref - ref[0]); sgn = 1.0 if np.sum((a_ - b_) ** 2) < np.sum((a_ + b_) ** 2) else -1.0
out.append(f"realshort.mp4 with a turn, angles -{AMAX:g} to +{AMAX:g} degrees in steps of 1.5: {turns} turns; ln p {evs[-1]:.1f}; evidence monotone in the plain loop {np.all(np.diff(evs) > -1e-3)}; sigma {sig:.4f} (shifts alone: 0.0860)")
out.append(f"  step: v = ({v[0]:.2f} px, {v[1]:.2f} px, {v[2] * 1.5:.2f} deg), D = ({D[0]:.3f} px^2, {D[1]:.3f} px^2, {D[2] * 2.25:.3f} deg^2)")
out.append(f"  turn of the camera along the video: from {mean_fr[:, 2].min():.1f} to {mean_fr[:, 2].max():.1f} degrees; path of the shifts ({np.ptp(a_[:, 0]):.0f}, {np.ptp(a_[:, 1]):.0f}) px, "
           f"against the accumulated phase correlation (shifts only) rms {np.sqrt(np.mean(np.sum((a_ - sgn * b_) ** 2, 1))):.2f} px")
np.savez(f"fig_data_video_rot{int(AMAX)}.npz", S=S, mean_fr=mean_fr, ref=ref, evs=np.array(evs), sig=sig, D=D, v=v, Z0=Z[0], Z17=Z[17], Z35=Z[35])
iio.imwrite("check_loop_video_rot_scene.png" if AMAX == 12.0 else f"check_loop_video_rot{int(AMAX)}_scene.png", (np.clip(S, 0, 1) * 255).astype(np.uint8))
open("check_loop_video_rot_results.txt" if AMAX == 12.0 else f"check_loop_video_rot{int(AMAX)}_results.txt", "w").write("\n".join(out)); print("\n".join(out))
