"""
check_first_way_chain.py -- the first way in closed form as the initial guess of the numerics (Section 3.6), 2026-12-03.

The learner of the first way, ell = gamma z, exact operator S_z = e^{gamma z/2} e^{D p^2} e^{gamma z/2} on a periodic grid (spectral step).
The chain in closed form, from the record alone (no eigenvalue problem):
  1. smooth the record at the scale b and take its local maxima above a threshold: the structures and their places;
  2. fit each structure on the raw record by a well of Poschl and Teller, h / cosh^2(kappa (s - s0)), least squares in a window (in 2D: along the two axes of the structure,
     taken from the Hessian of the smoothed record at the maximum);
  3. nu from h = b^2 nu (nu + 1) kappa^2; then the eigenvalue of L_b = b^2 p^2 + z, mu = b^2 kappa^2 nu^2 (in 2D the sum over the axes, the parabola-exact mean field),
     the evidence per sample gamma mu, and psi ~ cosh^{-nu}(kappa (s - s0)) (in 2D the product over the axes).
Compared with the exact operator: the evidence per sample (log of the eigenvalues), the places (centres of psi_n^2), the overlaps; over many records, the error of the place
against the true place, for the chain and for the exact posterior; and as an initial guess: the iterations of LOBPCG to the leading eigenvectors from the guess and from random vectors.
Usage: python3 check_first_way_chain.py
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.sparse.linalg import LinearOperator, lobpcg, eigsh
out = []
rng = np.random.default_rng(3)

def lobpcg_iters(Sop, X0, tol=1e-6, maxiter=500):
    _, _, hist = lobpcg(Sop, X0, largest=True, tol=tol, maxiter=maxiter, retResidualNormsHistory=True)
    return len(hist)
def pt(s, h, k, s0): return h / np.cosh(k * (s - s0)) ** 2

# ---------------- one frame parameter ----------------
N = 240; s = np.arange(N, dtype=float); k = 2 * np.pi * np.fft.fftfreq(N)
gamma, b2 = 0.1, 14.0; D = gamma * b2; sig = 0.25
structs = [(1.0, 3.0, 50.0), (0.8, 3.5, 64.0), (1.2, 4.0, 150.0)]           # height, width (Gaussian), true place; the first two overlap
def record(rng):
    z = sum(u * np.exp(-0.5 * ((s - c) / w) ** 2) for u, w, c in structs); return z, z + sig * rng.standard_normal(N)
def S_dense(z):
    half = np.exp(gamma * z / 2); K = np.real(np.fft.ifft(np.exp(-D * k ** 2)[:, None] * np.fft.fft(np.eye(N), axis=0), axis=0))
    return half[:, None] * K * half[None, :]
def chain1d(z):
    zs = gaussian_filter(z, np.sqrt(b2) / 2, mode="wrap"); thr = 4 * sig / np.sqrt(np.sqrt(b2))
    peaks = [i for i in range(N) if zs[i] == maximum_filter(zs, size=7, mode="wrap")[i] and zs[i] > thr]
    res = []
    for i in peaks:
        win = (np.arange(i - 12, i + 13)) % N; sw = s[i] + np.arange(-12, 13)
        try:
            (h, kk, s0), _ = curve_fit(pt, sw, z[win], p0=[zs[i], 0.3, s[i]], maxfev=5000)
        except RuntimeError:
            continue
        kk = abs(kk); nu = 0.5 * (-1 + np.sqrt(1 + 4 * h / (b2 * kk ** 2))); mu = b2 * kk ** 2 * nu ** 2
        psi = np.cosh(kk * (((s - s0 + N / 2) % N) - N / 2)) ** (-nu); psi /= np.linalg.norm(psi)
        res.append(dict(place=s0 % N, h=h, kappa=kk, nu=nu, lam=gamma * mu, psi=psi))
    return sorted(res, key=lambda r: -r["lam"])
def centre(p):                                                                   # circular centre of a density on the ring
    ang = 2 * np.pi * s / N; c = (p * np.exp(1j * ang)).sum(); return (np.angle(c) * N / (2 * np.pi)) % N
z0, z = record(rng); S = S_dense(z); v, w = np.linalg.eigh(S); v, w = v[::-1], w[:, ::-1]
ch = chain1d(z)
out.append(f"1D: ring of {N}, structures (height, width, place) {structs}, white background sigma = {sig}; gamma = {gamma}, b^2 = {b2}, D = {D}; the chain finds {len(ch)} structures")
for r in ch:
    ov = np.abs(w[:, :6].T @ r["psi"]); m = int(np.argmax(ov))
    out.append(f"   structure at {r['place']:.2f}: nu = {r['nu']:.2f}, kappa = {r['kappa']:.3f}; evidence per sample, chain {r['lam']:.4f}, Rayleigh quotient of the guess {np.log(r['psi'] @ S @ r['psi']):.4f} / exact (eigenfunction {m}) {np.log(v[m]):.4f}; "
               f"place, chain {r['place']:.2f} / centre of exact psi^2 {centre(w[:, m] ** 2):.2f}; overlap {ov[m]:.4f}")
Sop = LinearOperator((N, N), matvec=lambda x: S @ x, matmat=lambda X: S @ X, dtype=float)
G = np.stack([r["psi"] for r in ch], 1); R = rng.standard_normal((N, len(ch)))
out.append(f"   LOBPCG to the {len(ch)} leading eigenvectors (tol 1e-6): from the chain {lobpcg_iters(Sop, G)} iterations, from random vectors {lobpcg_iters(Sop, R)}")
def ritz(Sm, G):
    Q, _ = np.linalg.qr(G); T = Q.T @ (Sm @ Q); e, U = np.linalg.eigh((T + T.T) / 2); return e[::-1], (Q @ U)[:, ::-1]
e_r, W_r = ritz(S, G)
for m in range(len(ch)):
    ov = np.abs(w[:, :6].T @ W_r[:, m]); j = int(np.argmax(ov))
    out.append(f"   Ritz in the span of the {len(ch)} guesses (one application of S each): evidence {np.log(e_r[m]):.4f} / exact {np.log(v[j]):.4f}; overlap with exact eigenfunction {j} {ov[j]:.4f}; centre {centre(W_r[:, m] ** 2):.2f} / {centre(w[:, j] ** 2):.2f}")
out.append(f"   LOBPCG from the Ritz vectors: {lobpcg_iters(Sop, W_r)} iterations")
# many records: the error of the place, for each structure
E = {c: dict(chain=[], exact=[]) for _, _, c in structs}
for rep in range(200):
    z0, z = record(rng); S = S_dense(z); v, w = np.linalg.eigh(S); v, w = v[::-1], w[:, ::-1]; ch = chain1d(z)
    for u, wd, c in structs:
        d = lambda x: ((x - c + N / 2) % N) - N / 2
        cc = [r for r in ch if abs(d(r["place"])) < 6]
        if cc: E[c]["chain"].append(d(cc[0]["place"]))
        near = np.abs(d(s)) < 8; wt = [(w[:, m] ** 2)[near].sum() for m in range(6)]; m = int(np.argmax(wt))
        if wt[m] > 0.5: E[c]["exact"].append(d(centre(w[:, m] ** 2)))
for u, wd, c in structs:
    rc, re_ = np.array(E[c]["chain"]), np.array(E[c]["exact"])
    out.append(f"   200 records, structure at {c:.0f}: place by the chain, bias {rc.mean():+.2f}, rms {np.sqrt((rc ** 2).mean()):.2f} px (found {len(rc)}); "
               f"centre of the exact eigenfunction on it, bias {re_.mean():+.2f}, rms {np.sqrt((re_ ** 2).mean()):.2f} px (found {len(re_)})")
# ---------------- two frame parameters ----------------
n = 64; g = np.arange(n, dtype=float); X, Y = np.meshgrid(g, g, indexing="ij"); kx = 2 * np.pi * np.fft.fftfreq(n); K2 = kx[:, None] ** 2 + kx[None, :] ** 2
gamma, b2 = 0.1, 6.0; D = gamma * b2; sig = 0.15
th = np.deg2rad(30)
def wrap(d): return (d + n / 2) % n - n / 2
def record2(rng):
    dx, dy = wrap(X - 20), wrap(Y - 22); u = np.cos(th) * dx + np.sin(th) * dy; vv = -np.sin(th) * dx + np.cos(th) * dy
    z = 1.0 * np.exp(-0.5 * (u ** 2 / 3.0 ** 2 + vv ** 2 / 6.0 ** 2))                                  # tilted ellipse
    dx, dy = wrap(X - 44), wrap(Y - 42)
    z = z + 0.9 * np.exp(-0.5 * ((dy - 0.08 * dx ** 2) ** 2 / 2.5 ** 2 + dx ** 2 / 6.0 ** 2))         # curved structure
    return z, z + sig * rng.standard_normal((n, n))
def Sop2(z):
    half = np.exp(gamma * z / 2).ravel(); prop = np.exp(-D * K2)
    f = lambda x: half * np.real(np.fft.ifft2(prop * np.fft.fft2((half * x).reshape(n, n)))).ravel()
    return LinearOperator((n * n, n * n), matvec=f, matmat=lambda Xm: np.stack([f(c) for c in Xm.T], 1), dtype=float)
def chain2d(z):
    zs = gaussian_filter(z, np.sqrt(b2) / 2, mode="wrap"); thr = 0.4
    mx = (zs == maximum_filter(zs, size=9, mode="wrap")) & (zs > thr); res = []
    for i, j in zip(*np.nonzero(mx)):
        H = np.array([[zs[(i + 1) % n, j] - 2 * zs[i, j] + zs[i - 1, j], (zs[(i + 1) % n, (j + 1) % n] - zs[(i + 1) % n, j - 1] - zs[i - 1, (j + 1) % n] + zs[i - 1, j - 1]) / 4],
                      [0, zs[i, (j + 1) % n] - 2 * zs[i, j] + zs[i, j - 1]]]); H[1, 0] = H[0, 1]
        ev, V = np.linalg.eigh(H)                                                   # axes of the structure
        psi = np.ones((n, n)); mu = 0.0; place = np.array([i, j], float); pars = []
        for a in range(2):
            t = np.arange(-14, 15); pts = np.array([i, j])[:, None] + V[:, a][:, None] * t[None, :]
            vals = z[np.round(pts[0]).astype(int) % n, np.round(pts[1]).astype(int) % n]
            try:
                (h, kk, t0), _ = curve_fit(pt, t.astype(float), vals, p0=[zs[i, j], 0.25, 0.0], maxfev=5000)
            except RuntimeError:
                h, kk, t0 = zs[i, j], 0.25, 0.0
            kk = abs(kk); place = place + V[:, a] * t0; pars.append((h, kk, t0))
        for a, (h, kk, t0) in enumerate(pars):
            nu = 0.5 * (-1 + np.sqrt(1 + 4 * h / (b2 * kk ** 2)))
            coord = V[0, a] * wrap(X - place[0]) + V[1, a] * wrap(Y - place[1]); psi = psi * np.cosh(kk * coord) ** (-nu)
        res.append(dict(place=place % n, psi=(psi / np.linalg.norm(psi)).ravel()))
    return res
z0, z = record2(rng); So = Sop2(z); v, w = eigsh(So, k=4, which="LA"); i_ = np.argsort(v)[::-1]; v, w = v[i_], w[:, i_]; ch = chain2d(z)
out.append(f"2D: {n} x {n} periodic, a tilted ellipse (widths 3, 6 at 30 degrees, at (20,22)) and a curved structure (at (44,42)), sigma = {sig}; gamma = {gamma}, b^2 = {b2}, D = {D}; the chain finds {len(ch)}")
def centre2(p):
    p = p.reshape(n, n); return np.array([centre_n(p.sum(1)), centre_n(p.sum(0))])
def centre_n(q): ang = 2 * np.pi * np.arange(n) / n; return (np.angle((q * np.exp(1j * ang)).sum()) * n / (2 * np.pi)) % n
for r in ch:
    ov = np.abs(w.T @ r["psi"]); m = int(np.argmax(ov)); Rq = r["psi"] @ (So @ r["psi"])
    out.append(f"   structure at ({r['place'][0]:.1f}, {r['place'][1]:.1f}): evidence per sample, Rayleigh quotient of the product guess {np.log(Rq):.4f} (a lower bound) / exact {np.log(v[m]):.4f}; "
               f"centre of exact psi^2 ({centre2(w[:, m] ** 2)[0]:.1f}, {centre2(w[:, m] ** 2)[1]:.1f}); overlap {ov[m]:.4f}")
Gm = np.stack([r["psi"] for r in ch], 1); Rm = rng.standard_normal((n * n, len(ch)))
Q, _ = np.linalg.qr(Gm); T = Q.T @ (So @ Q); e2, U2 = np.linalg.eigh((T + T.T) / 2); Wr2 = (Q @ U2)[:, ::-1]; e2 = e2[::-1]
for m in range(len(ch)):
    ov = np.abs(w.T @ Wr2[:, m]); j = int(np.argmax(ov))
    out.append(f"   Ritz in the span of the guesses: evidence {np.log(e2[m]):.4f} / exact {np.log(v[j]):.4f}; overlap {ov[j]:.4f}")
out.append(f"   LOBPCG to the {len(ch)} leading eigenvectors (tol 1e-6): from the chain {lobpcg_iters(So, Gm)} iterations, from random vectors {lobpcg_iters(So, Rm)}")
open("check_first_way_chain_results.txt", "w").write("\n".join(out)); print("\n".join(out))
