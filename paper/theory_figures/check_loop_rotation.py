"""
check_loop_rotation.py -- the loop with three frame parameters, two shifts and a rotation (equation check section 13, part 1), 2026-12-03.
Images of 32 x 32 (33 x 33 for the exact turns: an odd size keeps the Fourier shifts of real images exact and the centre of the quarter turns on a pixel); the reference record is an asymmetric object of three blobs; a record is the object turned by an angle theta about the centre (linear interpolation) and then shifted
(periodically), plus a white Gaussian background sigma* = 0.4. The frame (x, y, theta) walks: D* = (1, 1) pixel^2 for the shifts and D_theta* = 0.5 (index of angle)^2 for the angle,
on 24 angles (15 degrees each). T = 200. The grid of frames is 32 x 32 x 24, periodic in all three; the step is a product kernel applied by a 3D FFT, and the loop estimates the
three components of D separately.
Start from the data alone: sigma from the MAD of all values, D = (3, 3, 2), the reference record a point at the centre.
E step: for each angle, the correlation of each record with the turned reference record by 2D FFT; the pass forwards and backwards on the 3D grid.
M step: the reference record = the records carried back by the shift and turned back by the angle, averaged over the posterior; sigma; the three components of D.
Reported: D, sigma, the reference record against the truth (up to the gauge: a shift and a turn), the frames, the turns of EM and of SQUAREM.
Usage: python3 check_loop_rotation.py (turns by linear interpolation); python3 check_loop_rotation.py fourier (exact turns by three shears in Fourier space)
"""
import numpy as np
from scipy.ndimage import rotate
from loop_lib import ring_dist, D_from_msd, forward_backward, squarem, plain
rng = np.random.default_rng(13); out = []
n, NA, T = (33 if (len(__import__('sys').argv) > 1 and __import__('sys').argv[1] == 'fourier') else 32), 24, 200; Dst = (1.0, 1.0, 0.5); sig_star = 0.4
g = np.arange(n); X, Y = np.meshgrid(g, g, indexing="ij"); c0 = n // 2
def blob(cx, cy, h, w): return h * np.exp(-0.5 * ((X - cx) ** 2 + (Y - cy) ** 2) / w ** 2)
true_m = blob(c0, c0, 1.0, 1.3) + blob(c0 + 6, c0, 0.7, 1.3) + blob(c0, c0 + 4, 0.5, 1.0)
angles = 360.0 * np.arange(NA) / NA
import sys
EXACT = len(sys.argv) > 1 and sys.argv[1] == "fourier"
def shear(im, k, axis):
    """shift row (axis=0: each column j shifted along axis 0 by k*(j - c)) by a phase in Fourier space: unitary on the periodic grid"""
    nn = im.shape[0]; fr = np.fft.fftfreq(nn); cc = np.arange(nn) - nn // 2
    if axis == 0: return np.real(np.fft.ifft(np.fft.fft(im, axis=0) * np.exp(-2j * np.pi * fr[:, None] * k * cc[None, :]), axis=0))
    return np.real(np.fft.ifft(np.fft.fft(im, axis=1) * np.exp(-2j * np.pi * fr[None, :] * k * cc[:, None]), axis=1))
def turn_fourier(im, a):
    q = int(np.round(a / 90.0)); r = np.deg2rad(a - 90.0 * q); im = np.rot90(im, q % 4, axes=(0, 1))
    t = -np.tan(r / 2); return shear(shear(shear(im, t, 0), np.sin(r), 1), t, 0)   # three shears (Unser et al. 1995): exactly invertible, turn(-a) the inverse and the adjoint
turn = (lambda im, a: turn_fourier(im, a)) if EXACT else (lambda im, a: rotate(im, a, reshape=False, order=1, mode="wrap"))
cx = cy = 0.0; ca = 0.0; Z = np.zeros((T, n, n)); tf = []
for t in range(T):
    cx += rng.normal(0, np.sqrt(2 * Dst[0])); cy += rng.normal(0, np.sqrt(2 * Dst[1])); ca += rng.normal(0, np.sqrt(2 * Dst[2]))
    ix, iy, ia = int(round(cx)) % n, int(round(cy)) % n, int(round(ca)) % NA; tf.append((ix, iy, ia))
    Z[t] = np.roll(np.roll(turn(true_m, angles[ia]), ix, 0), iy, 1) + sig_star * rng.standard_normal((n, n))
tf = np.array(tf)
emp = [np.mean(((np.diff(tf[:, k]) + m_ / 2) % m_ - m_ / 2) ** 2) / 2 for k, m_ in ((0, n), (1, n), (2, NA))]
FZ = np.fft.fft2(Z); sumZ2 = np.sum(Z ** 2, (1, 2))
dx = ring_dist(n); da = ring_dist(NA); DXg, DYg, DAg = np.meshgrid(dx, dx, da, indexing="ij")
shape = (n, n, NA)
def kern(Dx, Dy, Da):
    k = np.exp(-DXg ** 2 / (4 * Dx) - DYg ** 2 / (4 * Dy) - DAg ** 2 / (4 * Da)); return k / k.sum()
def themap(th, tau=1.0):
    m = th[:n * n].reshape(n, n); sig, Dx, Dy, Da = np.exp(th[n * n:])
    L = np.zeros((T, n, n, NA))
    for a in range(NA):
        ma = turn(m, angles[a]); corr = np.real(np.fft.ifft2(FZ * np.conj(np.fft.fft2(ma))[None]))
        L[..., a] = -0.5 * (sumZ2[:, None, None] - 2 * corr + np.sum(ma ** 2)) / sig ** 2
    L = (L.reshape(T, -1) - 0.5 * n * n * np.log(2 * np.pi * sig ** 2)) / tau
    K = kern(Dx, Dy, Da); Kf = np.fft.fftn(K)
    post, msd, ev = forward_backward(L, Kf, [np.fft.fftn(K * DXg ** 2), np.fft.fftn(K * DYg ** 2), np.fft.fftn(K * DAg ** 2)], shape)
    P = post.reshape(T, n, n, NA); m2 = np.zeros((n, n)); res = 0.0
    for a in range(NA):
        back = np.real(np.fft.ifft2(np.conj(np.fft.fft2(P[..., a])) * FZ)).sum(0)          # carried back by the shift, weighted
        m2 += turn(back, -angles[a])
    m2 /= T
    for a in range(NA):
        ma = turn(m2, angles[a]); corr = np.real(np.fft.ifft2(FZ * np.conj(np.fft.fft2(ma))[None]))
        res += np.sum(P[..., a] * (sumZ2[:, None, None] - 2 * corr + np.sum(ma ** 2)))
    s2 = np.sqrt(res / (T * n * n))
    return np.concatenate([m2.ravel(), np.log([s2, D_from_msd(msd[0], n), D_from_msd(msd[1], n), D_from_msd(msd[2], NA)])]), ev
allv = Z.ravel(); med = np.median(allv); mad = 1.4826 * np.median(np.abs(allv - med))
p0 = np.zeros((n, n)); p0[c0, c0] = 3 * mad
th0 = np.concatenate([p0.ravel(), np.log([mad, 3.0, 3.0, 2.0])])
out.append(f"three frame parameters (two shifts, one turn on {NA} angles), {n} x {n}, T = {T}; D* = {Dst} (rounded walk: {emp[0]:.3f}, {emp[1]:.3f}, {emp[2]:.3f}); sigma* = {sig_star}; "
           f"start: sigma from the MAD {mad:.3f}, D = (3, 3, 2), a point at the centre")
for lname, runner in (("EM", lambda th: plain(themap, th, tol=1e-4, maxit=400)), ("SQUAREM", lambda th: squarem(themap, th, tol=1e-4, maxit=200))):
    th, nm, evs = runner(th0); m = th[:n * n].reshape(n, n); sig, Dx, Dy, Da = np.exp(th[n * n:])
    best = (1e9, 0, 0, 0)
    for a in range(NA):                                                          # the gauge: the reference record found up to a turn and a shift
        tm = turn(true_m, angles[a]); cc = np.real(np.fft.ifft2(np.fft.fft2(m) * np.conj(np.fft.fft2(tm)))); i, j = np.unravel_index(np.argmax(cc), cc.shape)
        e = np.sqrt(np.mean((np.roll(np.roll(tm, i, 0), j, 1) - m) ** 2))
        if e < best[0]: best = (e, a, i, j)
    out.append(f"  {lname}: {nm} maps; D = ({Dx:.3f}, {Dy:.3f}, {Da:.3f}), sigma {sig:.4f}; reference record rms error {best[0]:.3f} (up to a turn of {angles[best[1]]:.0f} degrees and a shift); "
               f"peak {m.max():.2f} (true 1.00); evidence monotone {np.all(np.diff(evs) > -1e-3)} (largest fall {max(0.0, -np.diff(evs).min()):.3g}); ln p {evs[-1]:.1f}")
    print(out[-1])
open("check_loop_rotation_fourier_results.txt" if EXACT else "check_loop_rotation_results.txt", "w").write("\n".join(out))
