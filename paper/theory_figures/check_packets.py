"""
check_packets.py -- mean fields beyond the product of Hartree: the Gaussian packet, and the sum of packets. Equation check section 17, 2026-12-03.

Leading term L = D p^2 + ell (the limit of small samples), a record that is held.
(A) ONE PACKET. The Gaussian packet psi^2 = N(m, C): lambda_G(m, C) = <ell>_{N(m,C)} - (1/4) D tr(C^-1), made largest in m and C; at the maximum <grad ell> = 0 and
    C^-1 D C^-1 = -2 <grad grad ell>. Against the product of Hartree (in the axes of the frame), Hartree in the axes of the packet, and the exact, on the two cases of
    check_mean_fields.py (curved structure; tilted ellipse).
(B) A SUM OF PACKETS. Two structures apart. A single product started broad; one product on each structure and the 2x2 problem of Ritz in their span; the weights of the two
    packets in the posterior of the frame after T samples from a flat prior, exact (e^{TL} applied) against W_a ~ e^{T lambda_a} (int Phi_a)^2.
(C) MANY FRAME PARAMETERS. ell = N h0 exp(-r^2 / (2 w^2 N)) in N frame parameters: exact (radial equation), Gaussian packet, Hartree product; the error against N.
(D) THE PACKETS OF A BACKGROUND ALONE. One frame parameter, ell = white noise of strength W (<ell ell'> = W delta): the number of eigenvalues above lambda for each unit of
    length against (sqrt(lambda)/pi) exp(-(8/3) sqrt(D) lambda^(3/2) / W) (units D = W = 1); and a structure with lambda_s in that background: how often the leading
    eigenfunction sits on the structure, against exp(-L N(lambda_s)).
Usage: python3 check_packets.py
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, expm_multiply
from scipy.linalg import eigh, eigvalsh_tridiagonal, eigh_tridiagonal
from scipy.optimize import minimize, minimize_scalar
from scipy.special import airy
out = []
def P(s):
    out.append(s); print(s, flush=True)

# ---------------------------------------------------------------- (A) one packet
n, Lb, D = 161, 20.0, 0.5; h = Lb / (n - 1); g = (np.arange(n) - n // 2) * h; U, V = np.meshgrid(g, g, indexing="ij")
L1 = (sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1]) / h ** 2).toarray()
Lap2 = sp.kron(sp.csr_matrix(L1), sp.identity(n)) + sp.kron(sp.identity(n), sp.csr_matrix(L1))
def top1(ell1, k=1):
    v, w = eigh(D * L1 + np.diag(ell1)); return v[::-1][:k], w[:, ::-1][:, :k] / np.sqrt(h)
def full(ell2, k=1):
    L = (D * Lap2 + sp.diags(ell2.ravel())).tocsc()
    v, w = eigsh(L, k=k, sigma=ell2.max() + 0.5, which="LM"); i_ = np.argsort(v)[::-1]; v = v[i_]; w = w[:, i_]
    psi = [w[:, j].reshape(n, n) / h * np.sign(w[:, j].sum()) for j in range(k)]; return v, psi, L
def rq(Psi, L): x = Psi.ravel(); return x @ (L @ x) / (x @ x)
def hartree(ell2, c0=(0.0, 0.0), wid=1.0, its=120):
    gy = np.exp(-(g - c0[1]) ** 2 / (2 * wid ** 2)); gy /= np.sqrt((gy ** 2).sum() * h)
    f = np.exp(-(g - c0[0]) ** 2 / (2 * wid ** 2)); f /= np.sqrt((f ** 2).sum() * h)
    for _ in range(its):
        _, f = top1((ell2 * gy[None, :] ** 2).sum(1) * h); f = f[:, 0] * np.sign(f[:, 0].sum())
        _, gy = top1((ell2 * f[:, None] ** 2).sum(0) * h); gy = gy[:, 0] * np.sign(gy[:, 0].sum())
    return np.outer(f, gy)
def gauss(m, C):
    Ci = np.linalg.inv(C); dx, dy = U - m[0], V - m[1]
    w = np.exp(-0.25 * (Ci[0, 0] * dx ** 2 + 2 * Ci[0, 1] * dx * dy + Ci[1, 1] * dy ** 2)); return w / np.sqrt((w ** 2).sum() * h * h)       # psi, psi^2 = N(m, C)
def packet(ell2, L, m0, c0=1.0):
    def unpack(x):
        Lc = np.array([[np.exp(x[2]), 0.0], [x[3], np.exp(x[4])]]); return x[:2], Lc @ Lc.T
    r = minimize(lambda x: -rq(gauss(*unpack(x)), L), [m0[0], m0[1], 0.5 * np.log(c0), 0.0, 0.5 * np.log(c0)], method="Nelder-Mead",
                 options=dict(xatol=1e-7, fatol=1e-11, maxiter=6000, maxfev=6000))
    m, C = unpack(r.x); return -r.fun, m, C
def stats(psi):
    p = psi ** 2; p = p / p.sum(); m = np.array([(p * U).sum(), (p * V).sum()])
    C = np.array([[(p * (U - m[0]) ** 2).sum(), (p * (U - m[0]) * (V - m[1])).sum()], [0, (p * (V - m[1]) ** 2).sum()]]); C[1, 0] = C[0, 1]; return m, C
cases = (("curved structure", lambda x, y: 2.0 * np.exp(-0.5 * ((y - 0.35 * x ** 2) ** 2 / 0.6 ** 2 + x ** 2 / 2.5 ** 2))),
         ("tilted ellipse", lambda x, y: 2.0 * np.exp(-0.5 * ((np.cos(0.6) * x + np.sin(0.6) * y) ** 2 / 1.0 + (-np.sin(0.6) * x + np.cos(0.6) * y) ** 2 / 2.5 ** 2))),
         ("parabola in tilted axes (cut at the edge of the grid)", lambda x, y: 2.0 - 0.5 * (0.9 * (np.cos(0.6) * x + np.sin(0.6) * y) ** 2 + 0.15 * (-np.sin(0.6) * x + np.cos(0.6) * y) ** 2)))
P("(A) ONE PACKET: the product of Hartree, the Gaussian packet, the exact. D = 0.5, two frame parameters.")
for name, fun in cases:
    ell = fun(U, V); lam, psi, L = full(ell); lam0, psi0 = lam[0], psi[0]; m_ex, C_ex = stats(psi0)
    PH = hartree(ell); lamH = rq(PH, L); mH, CH = stats(PH)
    lamG, mG, CG = packet(ell, L, m_ex); PG = gauss(mG, CG)
    # the stationarity of the packet: C^-1 D C^-1 = -2 <grad grad ell>, by the gradient of the grid
    pG = PG ** 2 * h * h; H11 = (np.gradient(np.gradient(ell, h, axis=0), h, axis=0) * pG).sum(); H22 = (np.gradient(np.gradient(ell, h, axis=1), h, axis=1) * pG).sum()
    H12 = (np.gradient(np.gradient(ell, h, axis=0), h, axis=1) * pG).sum(); Ci = np.linalg.inv(CG); lhs = D * Ci @ Ci; rhs = -2 * np.array([[H11, H12], [H12, H22]])
    # Hartree in the axes of the packet
    ev, R = np.linalg.eigh(CG); X = mG[0] + R[0, 0] * U + R[0, 1] * V; Y = mG[1] + R[1, 0] * U + R[1, 1] * V; ellR = fun(X, Y)
    lamR, psiR, LR = full(ellR); PHR = hartree(ellR); lamHR = rq(PHR, LR)
    ov = lambda A, B: ((A * B).sum() * h * h) ** 2 / ((A ** 2).sum() * h * h * (B ** 2).sum() * h * h)
    P(f"  {name}: exact lambda_0 {lam0:.5f} (in the turned axes {lamR[0]:.5f}); Hartree {lamH:.5f} (misses {lam0 - lamH:.5f}); Gaussian packet {lamG:.5f} (misses {lam0 - lamG:.5f}); "
      f"Hartree in the axes of the packet {lamHR:.5f} (misses {lamR[0] - lamHR:.5f})")
    P(f"     overlap^2 with the exact psi_0: Hartree {ov(PH, psi0):.4f}, packet {ov(PG, psi0):.4f}, Hartree in the axes of the packet {ov(PHR, psiR[0]):.4f}; "
      f"centre: exact ({m_ex[0]:.3f}, {m_ex[1]:.3f}), Hartree ({mH[0]:.3f}, {mH[1]:.3f}), packet ({mG[0]:.3f}, {mG[1]:.3f})")
    P(f"     covariance of the posterior (11, 12, 22): exact ({C_ex[0,0]:.3f}, {C_ex[0,1]:.3f}, {C_ex[1,1]:.3f}), Hartree ({CH[0,0]:.3f}, {CH[0,1]:.3f}, {CH[1,1]:.3f}), "
      f"packet ({CG[0,0]:.3f}, {CG[0,1]:.3f}, {CG[1,1]:.3f}); stationarity D C^-1 C^-1 = -2<grad grad ell>: ({lhs[0,0]:.4f}, {lhs[0,1]:.4f}, {lhs[1,1]:.4f}) "
      f"against ({rhs[0,0]:.4f}, {rhs[0,1]:.4f}, {rhs[1,1]:.4f})")

# ---------------------------------------------------------------- (B) a sum of packets
P("(B) A SUM OF PACKETS: two structures apart, D = 0.5.")
bump = lambda x, y, c, hh, w=1.2: hh * np.exp(-((x - c[0]) ** 2 + (y - c[1]) ** 2) / (2 * w ** 2))
a_, b_ = (-4.0, -2.0), (4.0, 2.0)
for hA, hB in ((2.0, 1.8), (2.0, 2.0)):
    ell = bump(U, V, a_, hA) + bump(U, V, b_, hB); lam, psi, L = full(ell, k=3)
    dA = (U - a_[0]) ** 2 + (V - a_[1]) ** 2 < 3.5 ** 2; dB = (U - b_[0]) ** 2 + (V - b_[1]) ** 2 < 3.5 ** 2                # the two packets: discs of radius 3.5
    mass = lambda p: ((p * dA).sum() / (p * (dA | dB)).sum(), (p * dB).sum() / (p * (dA | dB)).sum())
    PHg = hartree(ell, (0.0, 0.0), wid=6.0); lamHg = rq(PHg, L)
    PA = hartree(ell, a_); PB = hartree(ell, b_); lamA, lamB = rq(PA, L), rq(PB, L)
    xa, xb = PA.ravel(), PB.ravel(); Hm = np.array([[xa @ (L @ xa), xa @ (L @ xb)], [xb @ (L @ xa), xb @ (L @ xb)]]) * h * h
    Om = np.array([[xa @ xa, xa @ xb], [xb @ xa, xb @ xb]]) * h * h; rv, rc = eigh(Hm, Om); rv = rv[::-1]; rc = rc[:, ::-1]
    PS = rc[0, 0] * PA + rc[1, 0] * PB
    P(f"  heights {hA}, {hB}: exact lambda_0, lambda_1, lambda_2 = {lam[0]:.6f}, {lam[1]:.6f}, {lam[2]:.4f}; mass of psi_0^2 on A, B = {mass(psi[0] ** 2)[0]:.4f}, {mass(psi[0] ** 2)[1]:.4f}")
    P(f"     one product started broad: lambda {lamHg:.6f}, mass on A, B = {mass(PHg ** 2)[0]:.4f}, {mass(PHg ** 2)[1]:.4f}; one product on each: {lamA:.6f}, {lamB:.6f}; "
      f"overlap of the two {Om[0,1]:.2e}")
    P(f"     sum of the two packets (Ritz): {rv[0]:.6f}, {rv[1]:.6f}; splitting exact {lam[0] - lam[1]:.3e}, Ritz {rv[0] - rv[1]:.3e}; mass of the sum on A, B = "
      f"{mass(PS ** 2)[0]:.4f}, {mass(PS ** 2)[1]:.4f}")
    if hA != hB:
        ones = np.ones(n * n); Ts = [5, 20, 50, 100]; res = expm_multiply(L, ones, start=0, stop=100, num=101, endpoint=True)
        sA, sB = PA.sum() * h * h, PB.sum() * h * h; mA, mB = (PA * dA).sum() * h * h, (PB * dB).sum() * h * h
        for T in Ts:
            piT = res[T].reshape(n, n); wA = np.exp(T * lamA) * sA * mA; wB = np.exp(T * lamB) * sB * mB
            P(f"     after T = {T:3d} samples from a flat prior: mass of the posterior of the frame on A, B exact {mass(piT)[0]:.4f}, {mass(piT)[1]:.4f}; "
              f"packets with W ~ e^(T lambda) (int Phi)^2: {wA / (wA + wB):.4f}, {wB / (wA + wB):.4f}")

# ---------------------------------------------------------------- (C) many frame parameters
P("(C) MANY FRAME PARAMETERS: ell = N h0 exp(-r^2/(2 w^2 N)), h0 = 1, w = 1, D = 0.5; lambda_0 / N.")
h0, w_, D = 1.0, 1.0, 0.5
lim = -minimize_scalar(lambda c: -(h0 * np.exp(-c / (2 * w_ ** 2)) - D / (4 * c)), bounds=(1e-3, 20), method="bounded").fun
def exact_N(N):
    if N == 1:
        nn = 4001; R = 30.0; hh = 2 * R / (nn - 1); r = (np.arange(nn) - nn // 2) * hh
        v = eigvalsh_tridiagonal(-2 * D / hh ** 2 + N * h0 * np.exp(-r ** 2 / (2 * w_ ** 2 * N)), D / hh ** 2 * np.ones(nn - 1), select="i", select_range=(nn - 1, nn - 1)); return v[0]
    nn = 40000; R = 12.0 * np.sqrt(N) + 20; hh = R / nn; r = (np.arange(nn) + 1) * hh                      # u(0) = 0, u = r^((N-1)/2) psi
    d = -2 * D / hh ** 2 + N * h0 * np.exp(-r ** 2 / (2 * w_ ** 2 * N)) - D * (N - 1) * (N - 3) / (4 * r ** 2)
    return eigvalsh_tridiagonal(d, D / hh ** 2 * np.ones(nn - 1), select="i", select_range=(nn - 1, nn - 1))[0]
def gauss_N(N):
    f = lambda c: -(N * h0 * (1 + c / (w_ ** 2 * N)) ** (-N / 2) - D * N / (4 * c)); r = minimize_scalar(f, bounds=(1e-2, 3), method="bounded"); return -r.fun, r.x
def hartree_N(N):
    nn = 2001; R = 25.0; hh = 2 * R / (nn - 1); s = (np.arange(nn) - nn // 2) * hh; e = np.exp(-s ** 2 / (2 * w_ ** 2 * N)); psi = np.exp(-s ** 2 / 4); psi /= np.sqrt((psi ** 2).sum() * hh)
    for _ in range(200):
        m = (psi ** 2 * e).sum() * hh
        v, wv = eigh_tridiagonal(-2 * D / hh ** 2 + N * h0 * m ** (N - 1) * e, D / hh ** 2 * np.ones(nn - 1), select="i", select_range=(nn - 1, nn - 1)); psi = np.abs(wv[:, 0]) / np.sqrt(hh)
    m = (psi ** 2 * e).sum() * hh; kin = D * (np.diff(psi) ** 2).sum() / hh; return N * h0 * m ** N - N * kin
P(f"  the limit of many frame parameters, max over c of h0 exp(-c/2w^2) - D/(4c): {lim:.5f}")
for N in (1, 3, 5, 10, 20, 50, 100, 300):
    ex = exact_N(N); gG, c = gauss_N(N); hH = hartree_N(N)
    P(f"  N = {N:3d}: exact {ex / N:.5f}; Gaussian packet {gG / N:.5f} (misses {ex - gG:.4f} in all, {100 * (ex - gG) / ex:.2f}%), variance of each coordinate {c:.3f}; "
      f"Hartree {hH / N:.5f} (misses {ex - hH:.4f} in all, {100 * (ex - hH) / ex:.2f}%)")

# ---------------------------------------------------------------- (D) the packets of a background alone
P("(D) THE PACKETS OF A BACKGROUND ALONE: one frame parameter, ell white of strength W = 1, D = 1, length 400, spacing 0.1; 400 backgrounds.")
rng = np.random.default_rng(3); D, W, a, Lg = 1.0, 1.0, 0.1, 400.0; nn = int(Lg / a); s = (np.arange(nn) - nn // 2) * a; off = D / a ** 2 * np.ones(nn - 1); nrep = 400
tops = np.array([eigvalsh_tridiagonal(-2 * D / a ** 2 + rng.normal(0, np.sqrt(W / a), nn), off, select="i", select_range=(nn - 40, nn - 1)) for _ in range(nrep)])
Nth = lambda lam: 1.0 / (2 ** (1 / 3) * np.pi ** 2 * (airy(2 ** (2 / 3) * lam)[0] ** 2 + airy(2 ** (2 / 3) * lam)[2] ** 2))
for lam in (1.0, 1.25, 1.5, 1.75, 2.0, 2.25):
    cnt = (tops > lam).sum() / nrep / Lg
    P(f"  eigenvalues above {lam:.2f} for each unit of length: counted {cnt:.2e}; exact formula of the white potential {Nth(lam):.2e}; its tail (sqrt(lam)/pi) exp(-(8/3) lam^1.5) {np.sqrt(lam) / np.pi * np.exp(-8 / 3 * lam ** 1.5):.2e}")
P(f"  the largest eigenvalue of a background alone over the length 400: median {np.median(tops[:, -1]):.3f}, from L N(lambda) = ln 2: "
  f"{[x for x in np.linspace(0.5, 3, 2501) if Lg * Nth(x) < np.log(2)][0]:.3f}")
P("  a structure in that background, ell = 2 D kappa^2 / cosh^2(kappa s) + background, lambda_s = D kappa^2: how often psi_0 sits on the structure (centre within 3/kappa)")
for lam_s in (1.0, 1.5, 2.0, 2.5, 3.0):
    k = np.sqrt(lam_s / D); on = 0; lam_top = []
    for _ in range(200):
        e = rng.normal(0, np.sqrt(W / a), nn)
        v, wv = eigh_tridiagonal(-2 * D / a ** 2 + 2 * D * k ** 2 / np.cosh(k * s) ** 2 + e, off, select="i", select_range=(nn - 1, nn - 1)); p = wv[:, 0] ** 2
        on += abs((p * s).sum()) < 3 / k; lam_top.append(v[0])
    naive = np.exp(-Lg * Nth(lam_s)); dl = rng.normal(0, np.sqrt(W * k / 3), 20000); smear = np.mean(np.exp(-Lg * Nth(np.maximum(lam_s + dl, 0.05))))
    P(f"    lambda_s = {lam_s:.1f}: on the structure in {on / 200:.3f} of the backgrounds; exp(-L N(lambda_s)) = {naive:.3f}; with the first-order spread of lambda_s by the background "
      f"(variance W kappa/3) {smear:.3f}; mean of lambda_0 {np.mean(lam_top):.3f}")
open("check_packets_results.txt", "w").write("\n".join(out) + "\n")
