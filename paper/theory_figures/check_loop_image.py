"""
check_loop_image.py -- the loop on a real image (equation check section 13, part 3), 2026-12-03.
The content is real: a 48 x 48 patch of the photograph "camera" of scikit-image (the cameraman, his head and the camera), scaled to [0, 1]. The motion is simulated: the patch,
taken as periodic, is shifted by a frame that walks with D* = (1.5, 1.5); a white Gaussian background sigma* = 0.15; T = 200. Unlike the structures so far, the content fills the
record: the bulk of the values is not the background.
Starts for sigma: (a) the MAD of all the values (the rule for localised structures); (b) the MAD of the differences of neighbouring pixels over sqrt(2), the rule for content that fills
the record. Starts for the reference record: (i) a point (the first way); (ii) the first record itself. D = (4, 4). Loop: EM and SQUAREM.
Reported: D, sigma, the reference record against the true patch (rms per pixel, up to a shift), and the frames.
Usage: python3 check_loop_image.py; python3 check_loop_image.py 0.6 (appends the noisier case)
"""
import numpy as np, skimage.data
from loop_lib import ring_dist, D_from_msd, forward_backward, squarem, plain
rng = np.random.default_rng(23); out = []
im = skimage.data.camera().astype(float) / 255.0
n, T = 48, 200; patch = im[70:70 + n, 200:200 + n].copy(); Dst = (1.5, 1.5)
import sys; sig_star = float(sys.argv[1]) if len(sys.argv) > 1 else 0.15
cx = cy = 0.0; Z = np.zeros((T, n, n)); tf = []
for t in range(T):
    cx += rng.normal(0, np.sqrt(2 * Dst[0])); cy += rng.normal(0, np.sqrt(2 * Dst[1])); ix, iy = int(round(cx)) % n, int(round(cy)) % n; tf.append((ix, iy))
    Z[t] = np.roll(np.roll(patch, ix, 0), iy, 1) + sig_star * rng.standard_normal((n, n))
tf = np.array(tf); emp = [np.mean(((np.diff(tf[:, k]) + n / 2) % n - n / 2) ** 2) / 2 for k in range(2)]
Z2 = Z.reshape(T, -1); FZ = np.fft.fft2(Z); sumZ2 = np.sum(Z2 ** 2, 1)[:, None]
dg = ring_dist(n); DX, DY = np.meshgrid(dg, dg, indexing="ij")
def K2(Dx, Dy): k = np.exp(-DX ** 2 / (4 * Dx) - DY ** 2 / (4 * Dy)); return k / k.sum()
def themap(th, tau=1.0):
    m = th[:n * n].reshape(n, n); sig, Dx, Dy = np.exp(th[n * n:])
    corr = np.real(np.fft.ifft2(FZ * np.conj(np.fft.fft2(m))[None])).reshape(T, -1)
    L = (-0.5 * (sumZ2 - 2 * corr + np.sum(m ** 2)) / sig ** 2 - 0.5 * n * n * np.log(2 * np.pi * sig ** 2)) / tau
    K = K2(Dx, Dy); post, msd, ev = forward_backward(L, np.fft.fft2(K), [np.fft.fft2(K * DX ** 2), np.fft.fft2(K * DY ** 2)], (n, n))
    P = post.reshape(T, n, n); m2 = np.real(np.fft.ifft2(np.conj(np.fft.fft2(P)) * FZ)).mean(0)
    res = sumZ2 - 2 * np.real(np.fft.ifft2(FZ * np.conj(np.fft.fft2(m2))[None])).reshape(T, -1) + np.sum(m2 ** 2)
    s2 = np.sqrt((post * res).sum() / (T * n * n))
    return np.concatenate([m2.ravel(), np.log([s2, D_from_msd(msd[0], n), D_from_msd(msd[1], n)])]), ev
allv = Z.ravel(); mad_all = 1.4826 * np.median(np.abs(allv - np.median(allv)))
dif = np.concatenate([(Z - np.roll(Z, 1, 1)).ravel(), (Z - np.roll(Z, 1, 2)).ravel()]); mad_dif = 1.4826 * np.median(np.abs(dif - np.median(dif))) / np.sqrt(2)
out.append(f"real content (camera, 48 x 48), simulated walk D* = {Dst} (rounded walk {emp[0]:.3f}, {emp[1]:.3f}), sigma* = {sig_star}, T = {T}; "
           f"sigma from the MAD of all values {mad_all:.3f}, from the MAD of the differences {mad_dif:.3f}")
def score(th):
    m = th[:n * n].reshape(n, n); cc = np.real(np.fft.ifft2(np.fft.fft2(m) * np.conj(np.fft.fft2(patch)))); i, j = np.unravel_index(np.argmax(cc), cc.shape)
    return np.sqrt(np.mean((np.roll(np.roll(patch, i, 0), j, 1) - m) ** 2))
p0 = np.zeros((n, n)); p0[0, 0] = 3 * mad_dif
for sname, sig0 in (("sigma from all values", mad_all), ("sigma from the differences", mad_dif)):
    for mname, m0 in (("point", p0), ("first record", Z[0])):
        th0 = np.concatenate([m0.ravel(), np.log([sig0, 4.0, 4.0])])
        for lname, runner in (("EM", lambda th: plain(themap, th, tol=1e-4, maxit=600)), ("SQUAREM", lambda th: squarem(themap, th, tol=1e-4, maxit=300))):
            th, nm, evs = runner(th0); sig, Dx, Dy = np.exp(th[n * n:])
            out.append(f"  {sname:27s}, {mname:12s} | {lname:7s}: {nm:4d} maps; D = ({Dx:.3f}, {Dy:.3f}), sigma {sig:.4f}; reference record rms error {score(th):.4f} "
                       f"(the content has rms {patch.std():.3f}; one record's noise {sig_star}, averaged over {T}: {sig_star / np.sqrt(T):.4f}); ln p {evs[-1]:.1f}")
            print(out[-1])
open("check_loop_image_results.txt", "a" if len(sys.argv) > 1 else "w").write("\n".join(out))
