"""Checks for docs/theory/algebra.md, sections 5 to 7: records as representations of the algebra of the concepts.

Every number quoted in the note comes from here (results in check_algebra_note_results.txt).
Convention: p = d/dx, [p, x] = 1; a cut at degree d keeps the functions of the harmonic oscillator of degree <= d.

    python3 check_algebra_note.py [folder with the runs of the Python prototype, for part E]
"""
import os
import sys
import time

import numpy as np
from math import comb, factorial
from scipy.linalg import expm, qr
from scipy.optimize import minimize

out = []


def P(s=""):
    print(s)
    out.append(s)


rng = np.random.default_rng(7)

# ================================================================ A. the oscillator basis: what a cut keeps exact
P("A. The basis of the harmonic oscillator: x and p of band one, the cut at a degree")


def ladder(n):
    """a with a[k, k+1] = sqrt(k+1) on n functions; x = (a + a^T)/sqrt2, p = (a - a^T)/sqrt2 so that [p, x] = 1."""
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    return a, (a + a.T) / np.sqrt(2), (a - a.T) / np.sqrt(2)


n = 12
a, x, p = ladder(n)
C = p @ x - x @ p - np.eye(n)
P(f"  1D, {n} functions: [p, x] - 1 is zero except the last diagonal entry, {C[-1, -1]:.0f} (the trace of a commutator is zero);")
P(f"    largest entry elsewhere {np.abs(C[:-1, :-1]).max():.1e}; x symmetric to {np.abs(x - x.T).max():.1e}, p antisymmetric to {np.abs(p + p.T).max():.1e}")


def cut2d(d):
    """The 2D basis of total degree <= d: the pairs (i, j), i + j <= d, and the selection from the product basis of (d+1)^2."""
    pairs = [(i, j) for i in range(d + 1) for j in range(d + 1 - i)]
    idx = [i * (d + 1) + j for i, j in pairs]
    return pairs, idx


def ops2d(d, margin):
    """x1, x2, p1, p2 on the product basis of degree <= d + margin in each coordinate (the margin keeps a product exact)."""
    m = d + margin + 1
    a, x, p = ladder(m)
    I = np.eye(m)
    return np.kron(x, I), np.kron(I, x), np.kron(p, I), np.kron(I, p), m


def restrict(A, d, m):
    """A matrix on the product basis of m functions per coordinate, restricted to total degree <= d."""
    pairs = [(i, j) for i in range(d + 1) for j in range(d + 1 - i)]
    idx = [i * m + j for i, j in pairs]
    return A[np.ix_(idx, idx)], pairs


d = 10
X1, X2, P1, P2, m = ops2d(d, 2)
for how in ("restrict x and p to the cut, then multiply", "multiply on the cut plus the degree of the concept (2), then restrict"):
    if how.startswith("restrict"):
        x1, pairs = restrict(X1, d, m); x2, _ = restrict(X2, d, m); p1, _ = restrict(P1, d, m); p2, _ = restrict(P2, d, m)
        J = x1 @ p2 - x2 @ p1
    else:
        J, pairs = restrict(X1 @ P2 - X2 @ P1, d, m)
    deg = np.array([i + j for i, j in pairs])
    off = np.abs(J[deg[:, None] != deg[None, :]]).max()
    anti = np.abs(J + J.T).max()
    R = expm(0.7 * J)
    orth = np.abs(R.T @ R - np.eye(len(pairs))).max()
    top = np.abs(J[deg == d][:, deg == d] - restrict(X1 @ P2 - X2 @ P1, d, m)[0][deg == d][:, deg == d]).max()
    P(f"  2D, degree <= {d} ({len(pairs)} functions), J = x p_y - y p_x, {how}:")
    P(f"    antisymmetric to {anti:.1e}; entries between different degrees {off:.1e}; exp(0.7 J) orthogonal to {orth:.1e}; error at the top degree {top:.1e}")
# the exact form: J = a_x^T a_y - a_y^T a_x, block diagonal by degree
X1, X2, P1, P2, m = ops2d(d, 1)
J1, pairs = restrict(X1 @ P2 - X2 @ P1, d, m)
H1, _ = restrict(X1 @ X1 - P1 @ P1, d, m)  # x^2 - p^2 = 2 a^T a + 1: the number operator of the first coordinate
H2, _ = restrict(X2 @ X2 - P2 @ P2, d, m)
M12, _ = restrict(X1 @ X2 - P1 @ P2, d, m)  # the fourth generator of u(2)
P(f"    x^2 - p_x^2 is diagonal to {np.abs(H1 - np.diag(np.diag(H1))).max():.1e} with entries 2i+1 (i the degree in x): {np.diag(H1)[:5]}")
cm = lambda A, B: A @ B - B @ A
u2 = [J1, H1, H2, M12]
names = ["J", "x^2-p_x^2", "y^2-p_y^2", "xy-p_xp_y"]
worst = 0
V = np.array([g.ravel() for g in u2]).T
for i in range(4):
    for j in range(4):
        c = cm(u2[i], u2[j]).ravel()
        sol = np.linalg.lstsq(V, c, rcond=None)[0]
        worst = max(worst, np.abs(V @ sol - c).max())
P(f"    the four degree-preserving generators J, x^2-p_x^2, y^2-p_y^2, xy-p_xp_y close under the commutator on the cut: remainder {worst:.1e} (the algebra u(2))")
P(f"    [J, x^2-p_x^2] = -2 (xy - p_xp_y)? remainder {np.abs(cm(J1, H1) + 2 * M12).max():.1e}")

# a non-compact concept on a cut: the shift and the dilation of a smooth function, error at the top degree
P("  A non-compact concept on a cut (1D): the shift e^{s p} and the unitary dilation e^{s(xp+1/2)} of a smooth function")
L, N = 16.0, 6401
xs = np.linspace(-L, L, N)
dx = xs[1] - xs[0]
f = np.exp(-((xs - 0.3) ** 2) / 0.5) + 0.5 * np.exp(-((xs + 0.8) ** 2) / 0.3)


def hermite_functions(xs, nmax):
    """phi_0 .. phi_nmax on the points xs, by the recurrence phi_{n+1} = (sqrt(2/(n+1)) x phi_n - sqrt(n/(n+1)) phi_{n-1})."""
    phi = np.zeros((nmax + 1, len(xs)))
    phi[0] = np.pi ** -0.25 * np.exp(-(xs ** 2) / 2)
    if nmax >= 1:
        phi[1] = np.sqrt(2) * xs * phi[0]
    for k in range(1, nmax):
        phi[k + 1] = np.sqrt(2 / (k + 1)) * xs * phi[k] - np.sqrt(k / (k + 1)) * phi[k - 1]
    return phi


phi = hermite_functions(xs, 80)
P(f"    the sampled functions are orthonormal to {np.abs(phi @ phi.T * dx - np.eye(81)).max():.1e} (81 functions on {N} points)")
for s in (0.1, 0.5, 1.0):
    line = f"    s = {s}: "
    for dcut in (10, 20, 40, 60):
        c = phi[: dcut + 1] @ f * dx                      # the coefficients of f
        rec_err = np.linalg.norm(f - c @ phi[: dcut + 1]) / np.linalg.norm(f)
        _, xx, pp = ladder(dcut + 1)                       # restricted x, p on the cut
        cs = expm(s * pp) @ c                              # the shift on the cut
        shifted = np.interp(xs + s, xs, f, left=0, right=0)  # the exact shifted function f(x+s)
        err_shift = np.linalg.norm(shifted - cs @ phi[: dcut + 1]) / np.linalg.norm(f)
        Dm = xx @ pp + 0.5 * np.eye(dcut + 1)
        cd = expm(s * Dm) @ c
        dil = np.exp(s / 2) * np.interp(np.exp(s) * xs, xs, f, left=0, right=0)  # e^{s/2} f(e^s x)
        err_dil = np.linalg.norm(dil - cd @ phi[: dcut + 1]) / np.linalg.norm(f)
        norm_change = abs(np.linalg.norm(cs) / np.linalg.norm(c) - 1)
        line += f"d={dcut}: f itself {rec_err:.1e}, shift {err_shift:.1e}, dilation {err_dil:.1e}, |norm change| {norm_change:.0e};  "
    P(line)
P("    (the norm never changes: p and xp+1/2 are exactly antisymmetric on the cut; what the cut costs is the shape at the top degree)")

# ================================================================ B. the background: when the records enter through the kernel alone
P("")
P("B. The background: Gaussian, a function of the norm, or one value at a time")
Nr = 64
t_ring = np.arange(Nr)
z = np.exp(-((t_ring - 30) ** 2) / 18.0)           # a record on a ring
# two residuals, both orthogonal to z, of equal norm: one on two pixels, one spread over all
e1 = np.zeros(Nr); e1[5] = 1.0; e1[50] = -1.0
e2 = rng.standard_normal(Nr)
for e in (e1, e2):
    e -= z * (e @ z) / (z @ z)
e1 /= np.linalg.norm(e1); e2 /= np.linalg.norm(e2)
e1 *= 0.6; e2 *= 0.6
zA, zB = z + e1, z + e2
P(f"  Two records z' = z + e with the same norms and the same inner product with z: |z'| {np.linalg.norm(zA):.6f} and {np.linalg.norm(zB):.6f},"
  f" <z|z'> {z @ zA:.6f} and {z @ zB:.6f}")
sig = 0.15
nu = 3.0
lam_gauss = lambda e: -(e ** 2).sum() / (2 * sig ** 2)
lam_student = lambda e: -(nu + 1) / 2 * np.log1p(e ** 2 / (nu * sig ** 2)).sum()
lam_laplace = lambda e: -np.abs(e).sum() / sig
for name, lam in (("Gaussian", lam_gauss), ("Student-t (nu=3)", lam_student), ("Laplace", lam_laplace)):
    P(f"    log p(z'|z) with a {name} background, one value at a time: {lam(zA - z):.4f} for the residual on two pixels, {lam(zB - z):.4f} for the spread one")
P("    (same kernel, different potential: a background that is not Gaussian is not a function of the pair kernel)")

# IRLS: the closure with a Student-t background is a weighted least squares with the weights -lambda'(e)/e, iterated
P("  The closure for the held record with a Student-t background, Eq. (23): iterated weighted least squares against a direct maximisation")
T = 5
shifts = [0, 3, -4, 7, -2]
records = []
for s0 in shifts:
    noise = sig * rng.standard_t(nu, Nr)
    records.append(np.roll(z, s0) + noise)
records = np.array(records)
back = np.array([np.roll(r, -s0) for r, s0 in zip(records, shifts)])  # the records carried back (unitary: a roll)
zbar = back.mean(0)                                                   # the Gaussian closure: the plain average
for it in range(60):
    e = back - zbar
    w = (nu + 1) / (nu * sig ** 2 + e ** 2)                           # -lambda'(e)/e for the Student-t
    zbar_new = (w * back).sum(0) / w.sum(0)
    step = np.abs(zbar_new - zbar).max()
    zbar = zbar_new
    if step < 1e-12:
        break
obj = lambda v: -sum(lam_student(b - v) for b in back)
res = minimize(obj, back.mean(0), method="L-BFGS-B", options={"maxiter": 2000, "ftol": 1e-15, "gtol": 1e-12})
P(f"    IRLS: {it + 1} iterations to 1e-12; |held record (IRLS) - held record (L-BFGS)| = {np.abs(zbar - res.x).max():.1e};"
  f" the Gaussian average differs from it by {np.abs(back.mean(0) - zbar).max():.3f} (largest), against a scene of contrast 1")

# the weighted kernel from a table of moments, when the weight is a polynomial in x
P("  The weighted pair kernel <z| w(x) e^{s p} |z'> from the moments <z| w x^a p^b |z'>, w a polynomial in x")
Lw, Nw = 8.0, 2048
xw = np.linspace(-Lw, Lw, Nw, endpoint=False)
dxw = xw[1] - xw[0]
k = 2 * np.pi * np.fft.fftfreq(Nw, dxw)
zw = np.exp(-((xw - 0.4) ** 2) / 0.8)
z2 = lambda x_: np.exp(-((x_ + 0.5) ** 2) / 0.6) * (1 + 0.3 * x_)
zw2 = z2(xw)
deriv = lambda g, b: np.real(np.fft.ifft((1j * k) ** b * np.fft.fft(g)))   # spectral derivative on the periodic box
w = 1 + 0.2 * xw - 0.05 * xw ** 2                                          # the weight field, a polynomial of degree two
for s in (0.1, 0.3, 1.0):
    exact = (zw * w * z2(xw + s)).sum() * dxw
    series = sum(s ** b / factorial(b) * (zw * w * deriv(zw2, b)).sum() * dxw for b in range(0, 16))
    P(f"    s = {s}: exact {exact:.12f}, from 16 moments {series:.12f}, relative difference {abs(exact - series) / abs(exact):.1e}")

# ================================================================ C. the derivative of the kernel with respect to a coefficient of the concept
P("")
P("C. The derivative of <z| e^{s(Q + c X)} |z'> with respect to c at c = 0 (the second step, Eq. 14, in the kernel)")
d = 8
X1, X2, P1, P2, m = ops2d(d, 2)
Q, pairs = restrict(X1 @ P2 - X2 @ P1, d, m)   # the turn
Xg, _ = restrict(P1, d, m)                     # the direction: a shift
B = len(pairs)
u = rng.standard_normal(B); v = rng.standard_normal(B)
s = 0.8
kernel = lambda c: u @ expm(s * (Q + c * Xg)) @ v
fd = (kernel(1e-5) - kernel(-1e-5)) / 2e-5
# Duhamel: d/dc e^{s(Q+cX)} = int_0^s e^{uQ} X e^{(s-u)Q} du, by a Gauss-Legendre quadrature
gl_x, gl_w = np.polynomial.legendre.leggauss(40)
us = s * (gl_x + 1) / 2
duh = sum(wq * (u @ expm(uu * Q) @ Xg @ expm((s - uu) * Q) @ v) for uu, wq in zip(us, gl_w)) * s / 2
P(f"    Duhamel {duh:.12f}, finite difference {fd:.12f}, difference {abs(duh - fd):.1e}")
degs = np.array([i + j for i, j in pairs])
for kind, uu_, vv_ in (("records of every degree up to 8", u, v), ("smooth records (coefficients falling as e^{-degree})", u * np.exp(-degs), v * np.exp(-degs))):
    for s_small in (0.1, 0.01):
        kernel_s = lambda c: uu_ @ expm(s_small * (Q + c * Xg)) @ vv_
        fd_s = (kernel_s(1e-6) - kernel_s(-1e-6)) / 2e-6
        first = s_small * (uu_ @ Xg @ vv_)
        second = first + s_small ** 2 / 2 * (uu_ @ (Q @ Xg + Xg @ Q) @ vv_)
        P(f"    {kind}, s = {s_small}: exact {fd_s:.10f}; s <z|X|z'> = {first:.10f} (relative error {abs(first - fd_s) / abs(fd_s):.1e});"
          f" with the next term s^2/2 <z|QX+XQ|z'> = {second:.10f} ({abs(second - fd_s) / abs(fd_s):.1e})")

# ================================================================ D. counts of numbers
P("")
P("D. Counts: a concept, its matrix, a record, the moments")
Npix = 40 * 56 * 3
Tn = 36
for dd in (6, 10):
    mono = comb(dd + 4, 4)  # monomials x^a p^b in two coordinates with |a| + |b| <= d
    P(f"    degree {dd}: {mono} monomials of two coordinates; the table of the turn has 2 entries; the records of the prototype {Tn} x {Npix} = {Tn * Npix} numbers;"
      f" the moments of all pairs {Tn}^2 x {mono} = {Tn * Tn * mono}; of the {Tn - 1} consecutive pairs {(Tn - 1) * mono}")
P(f"    the matrix of one implementation on the pixels of one channel: {(40 * 56) ** 2} entries, never stored (a resampling); in a basis of B functions a concept of degree q is a band matrix: at most (B x number of monomials of degree <= q) entries")

# ================================================================ E. the degree that a real picture asks for
P("")
P("E. The degree a picture asks for, in the basis of the oscillator (relative error of the reconstruction, grey, best scale of the basis among a few)")
runs = sys.argv[1] if len(sys.argv) > 1 else ""


def hermite2d_on_grid(ny, nx, dmax, scale):
    """The 2D oscillator functions of total degree <= dmax sampled on a ny x nx grid centred, with x in units of `scale` pixels."""
    ys = (np.arange(ny) - (ny - 1) / 2) / scale
    xs_ = (np.arange(nx) - (nx - 1) / 2) / scale
    hy = hermite_functions(ys, dmax)
    hx = hermite_functions(xs_, dmax)
    cols = []
    for i in range(dmax + 1):
        for j in range(dmax + 1 - i):
            cols.append(np.outer(hy[i], hx[j]).ravel())
    return np.array(cols).T  # (pixels, functions)


pictures = []
if runs:
    for name, key in (("stream_coarse4_interp3", "true_scene"), ("video_coarse2", "scene")):
        path = os.path.join(runs, name, "result.npz")
        if os.path.exists(path):
            dat = np.load(path)
            pic = dat[key].mean(-1)
            cover = dat["cover"]
            pictures.append((name, pic, cover))
if not pictures:
    P("    (no runs given: skipped)")
from scipy.ndimage import gaussian_filter
for name, pic, cover in pictures:
    ny, nx = pic.shape
    seen = (cover > 0).ravel()
    P(f"    {name}: {ny} x {nx} pixels ({ny * nx}), {int(seen.sum())} of them seen; the fit is on the pixels seen")
    for smooth in (0.0, 1.0, 2.0):
        g = gaussian_filter(pic, smooth) if smooth > 0 else pic
        g = (g - g.ravel()[seen].mean()).ravel()[seen]
        line = f"      smoothed by {smooth:.0f} pixel(s): " if smooth > 0 else "      as it is:               "
        for dmax in (10, 20, 30, 40, 50):
            best = None
            for scale in (ny / 2 / np.sqrt(2 * dmax + 1) * fct for fct in (0.8, 1.0, 1.3, 1.7)):
                A = hermite2d_on_grid(ny, nx, dmax, scale)[seen]
                Qm, Rm = qr(A, mode="economic")
                c = Qm.T @ g
                err = np.linalg.norm(g - Qm @ c) / np.linalg.norm(g)
                if best is None or err < best[0]:
                    best = (err, scale, A.shape[1])
            line += f"d={dmax} ({best[2]}): {best[0]:.3f};  "
        P(line)

# ================================================================ F. the frame of a turn in Fourier modes
P("")
P("F. The frame of a compact concept without a grid: the evidence operator for an angle, in Fourier modes of the angle")
Mfine = 1024
th = np.linspace(0, 2 * np.pi, Mfine, endpoint=False)
ell = 3.0 * np.cos(th - 0.4) + 0.8 * np.cos(3 * th)       # a smooth potential of the angle
pi0 = np.exp(-2 * np.cos(th - 2.0)); pi0 /= pi0.sum()
Dang = 0.02
mfreq = np.fft.fftfreq(Mfine, 1 / Mfine)
step_fine = lambda pi_: np.exp(ell) * np.real(np.fft.ifft(np.exp(-Dang * mfreq ** 2) * np.fft.fft(pi_)))
ref = step_fine(pi0)
for nm in (9, 17, 33, 65):
    # keep the modes |m| <= (nm-1)/2 of pi and of e^ell; the diffusion is diagonal, the potential a convolution of the modes
    keep = np.abs(mfreq) <= (nm - 1) / 2
    pim = np.where(keep, np.fft.fft(pi0), 0)
    pim = np.exp(-Dang * mfreq ** 2) * pim
    Em = np.where(keep, np.fft.fft(np.exp(ell)), 0)
    prod = np.fft.fft(np.real(np.fft.ifft(pim)) * np.real(np.fft.ifft(Em)))
    prod = np.where(keep, prod, 0)
    approx = np.real(np.fft.ifft(prod))
    P(f"    {nm} modes: relative error of one step of the operator {np.linalg.norm(approx - ref) / np.linalg.norm(ref):.1e}")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_algebra_note_results.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")
