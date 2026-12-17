"""Script D of algebra.md section 11.2: the records without reflection of the finite-step operator of the evidence.

The operator at finite step is the integral operator
    (S psi)(s) = e^{g z(s)/2} int K_g(s - s') e^{g z(s')/2} psi(s') ds',   K_g(x) = (4 pi g)^{-1/2} exp(-x^2 / 4g),
with z the record (log-likelihood of the held record over the frame coordinate s, in units of g) and g the step (D = g for b = 1).
Far from the record S is the Gaussian smoothing, whose plane waves e^{iks} have the eigenvalue Lambda(k) = e^{-g k^2}.  A scattering
state at that eigenvalue is e^{iks} + R(k) e^{-iks} on the left and T(k) e^{iks} on the right; the record is without reflection when
R(k) = 0 for every k: all of it is in the bound levels, which the learner keeps as invariants and places.

Part 1.  R(k) for the KdV soliton z0 = 2 k^2 sech^2(k s), and for the corrected shapes that make the reduced second-order operators of
script B reflectionless through the Liouville transformation: to order g^2 (L3) and to order g^4 (L3 + R4).  Expected: |R| = O(g^2),
O(g^4), O(g^6).

Part 2.  The exact record without reflection at a finite step, by least squares on R(k_j) = 0 over a set of k_j, with the bound level
held at log(Lambda_0)/g = kappa^2, starting from the g^4 shape: existence at finite step, and the distance from the g^4 shape.

Run: python3 check_finite_step_soliton.py > check_finite_step_soliton_results.txt
"""
import numpy as np
from scipy.linalg import eigh, lstsq
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
import time

kap = 1.0
L, h = 21.0, 0.05
N = int(round(2 * L / h)) + 1
s = -L + h * np.arange(N)
k_int = 2 * np.pi * np.fft.fftfreq(N, d=h)
INNER = 17.0            # the localized part of the scattered wave is unknown on |s| <= INNER
SCUT, WCUT = 11.0, 1.5  # the plane waves are switched on by smooth cutoffs centred at -SCUT (left) and +SCUT (right), width WCUT

KFILT = 14.0            # spectral filter: the records have no content beyond |k| ~ 10 (sech^2 decays as e^{-pi k/2}), roundoff does
def deriv(f, n=1):
    return np.real(np.fft.ifft((1j * k_int) ** n * np.exp(-(k_int / KFILT) ** 16) * np.fft.fft(f)))

def kernel(g):
    return h * np.exp(-(s[:, None] - s[None, :]) ** 2 / (4 * g)) / np.sqrt(4 * np.pi * g)

def S_matrix(zeta, g):
    E = np.exp(g * zeta / 2)
    return E[:, None] * kernel(g) * E[None, :]

def reflection(S, g, k, zeta=None):
    """R(k), T(k) and the residual of the scattering equation (S - Lambda) psi = 0 on the line, with
    psi = e^{iks} + R theta_L e^{-iks} + T' theta_R e^{iks} + w,  w localized on |s| <= INNER, theta the cutoffs.
    The kernel on the plane waves and on the cutoffs is analytic; every quadrature is over a decaying function."""
    from scipy.special import erfc
    Lam = np.exp(-g * k ** 2)
    E = np.exp(np.log(np.diag(S)) / 2) if zeta is None else np.exp(g * zeta / 2)   # not used: E passed through zeta
    E = np.exp(g * zeta / 2)
    K = kernel(g)
    thL = 0.5 * erfc((s + SCUT) / WCUT); thR = 0.5 * erfc((SCUT - s) / WCUT)
    phi = np.exp(1j * k * s); phim = np.exp(-1j * k * s)
    sig = np.sqrt(WCUT ** 2 + 4 * g)
    # (S - Lam) applied to the incoming plane wave: localized
    P0 = E * (Lam * phi + K @ ((E - 1) * phi)) - Lam * phi
    # (S - Lam) applied to theta_L e^{-iks}: K(theta_L e^{-iks}) = Lam e^{-iks} erfc((s - 2 i g k + SCUT)/sig)/2
    KthL = Lam * phim * 0.5 * erfc((s - 2j * g * k + SCUT) / sig)
    PR = E * (KthL + K @ ((E - 1) * thL * phim)) - Lam * thL * phim
    KthR = Lam * phi * 0.5 * erfc((SCUT - s - 2j * g * k) / sig)
    PT = E * (KthR + K @ ((E - 1) * thR * phi)) - Lam * thR * phi
    cols = np.abs(s) <= INNER
    Aw = (E[:, None] * K[:, cols] * E[None, cols]).astype(complex) - Lam * np.eye(N)[:, cols]
    A = np.hstack([Aw, PR[:, None], PT[:, None]])
    u, res, rank, sv = lstsq(A, -P0, lapack_driver='gelsd')
    resid = np.linalg.norm(A @ u + P0) / max(np.linalg.norm(P0), 1e-300)
    return u[-2], 1 + u[-1], resid

def bound_level(S, g):
    lam = eigh((S + S.T) / 2, eigvals_only=True)[-1]
    return np.log(lam) / g

def corrected_shapes():
    """z2(s), z4(s) such that z = z0 + g^2 z2 + g^4 z4 makes the reduced operator of script B, after the Liouville
    transformation, the Schrodinger operator with the soliton potential z0 in the Liouville coordinate y, to O(g^4).
    Derived symbolically from f, h of the reduced operator; y4 (nonlocal) by a cumulative integral."""
    import sympy as sp
    ss, gg = sp.symbols('s g')
    Z0 = 2 * kap ** 2 / sp.cosh(kap * ss) ** 2
    d = lambda e, n=1: sp.diff(e, ss, n)
    Z2 = -d(Z0) ** 2 / 12
    a = d(Z0, 2) / 3                                                           # f = 1 + g^2 a + g^4 b
    b = d(Z2, 2) / 3 + (2 * d(Z0) * d(Z0, 3) + 8 * d(Z0, 2) ** 2 + d(Z0, 6)) / 60
    f = 1 + gg ** 2 * a + gg ** 4 * b
    Uf = f ** sp.Rational(1, 4) * d(f * d(f ** sp.Rational(-1, 4)))              # the Liouville term, exact in f
    Uf4 = sp.series(Uf, gg, 0, 5).removeO().coeff(gg, 4)
    Uf2 = sp.series(Uf, gg, 0, 3).removeO().coeff(gg, 2)
    assert sp.simplify(Uf2 + d(Z0, 4) / 12) == 0                                   # U_f at order 2 is minus the fourth derivative over 12
    h4 = (d(Z2, 4) - 2 * d(Z0) * d(Z2)) / 12 - (4 * d(Z0) ** 2 * d(Z0, 2) - 20 * d(Z0, 2) * d(Z0, 4) - 16 * d(Z0, 3) ** 2 - d(Z0, 8)) / 240
    y2 = -d(Z0) / 6
    fm_4 = -b / 2 + sp.Rational(3, 8) * a ** 2                                   # the g^4 part of f^{-1/2}
    # z4 = z0' y4 + z0'' y2^2 / 2 - Uf4 - h4   (h4 without the z4 term), y4 = int_0^s fm_4
    local = d(Z0, 2) * y2 ** 2 / 2 - Uf4 - h4
    F = {k: sp.lambdify(ss, e, 'numpy') for k, e in dict(z0=Z0, z2=Z2, z0p=d(Z0), fm4=fm_4, local=local).items()}
    fm4 = F['fm4'](s) * np.ones(N)
    from scipy.integrate import cumulative_simpson
    y4 = cumulative_simpson(fm4, dx=h, initial=0.0); y4 = y4 - y4[N // 2]
    z4 = F['z0p'](s) * y4 + F['local'](s)
    return F['z2'](s) * np.ones(N), z4, sp.simplify(local), sp.simplify(fm_4)

z0 = lambda y: 2 * kap ** 2 / np.cosh(kap * y) ** 2
ks = [0.5, 1.0, 1.5, 2.0, 3.0]

print("Part 1. The reflection |R(k)| of the finite-step operator through the soliton and its corrected shapes")
print("   (the residual of the scattering equation and |R|^2 + |T|^2 are printed as checks at k = 1)")
t0 = time.time()
z2, z4, local4, fm4 = corrected_shapes()
print("   z2 = -z0'^2 / 12;  z4 = z0' y4 + (local), y4 = int_0^s [", fm4, "] ds")
print("   max|z2| =", f"{np.max(np.abs(z2)):.4f}", " max|z4| =", f"{np.max(np.abs(z4)):.3f}")
table = {}
for g in [0.05, 0.1, 0.2]:
    print(f"\n g = {g}:")
    print(f"   shape      max|z - z0|   bound level/kappa^2   " + "  ".join(f"|R({k})|" for k in ks))
    for name, zeta in [("z0 (soliton)", z0(s)), ("order g^2", z0(s) + g ** 2 * z2), ("order g^4", z0(s) + g ** 2 * z2 + g ** 4 * z4)]:
        S = S_matrix(zeta, g)
        lev = bound_level(S, g)
        Rs = []
        for k in ks:
            R, T, resid = reflection(S, g, k, zeta)
            Rs.append(abs(R))
            if k == 1.0:
                chk = f"resid {resid:.1e}, |R|^2+|T|^2 = {abs(R) ** 2 + abs(T) ** 2:.6f}"
        table[(g, name)] = Rs
        print(f"   {name:12s}  {np.max(np.abs(zeta - z0(s))):.3e}     {lev / kap ** 2:.6f}        " + "  ".join(f"{r:.2e}" for r in Rs) + f"   [{chk}]")
print("\n   ratios of |R(1)| when g doubles (0.05 -> 0.1 -> 0.2): ",
      "; ".join(f"{name}: {table[(0.1, name)][1] / table[(0.05, name)][1]:.1f}, {table[(0.2, name)][1] / table[(0.1, name)][1]:.1f}"
                for name in ["z0 (soliton)", "order g^2", "order g^4"]),
      "   (4, 16, 64 for O(g^2), O(g^4), O(g^6))")
print(f"   [{time.time() - t0:.0f} s]")

# ---------------------------------------------------------------- Part 2: the exact record without reflection at a finite step
print("\nPart 2. The exact record without reflection at a finite step, by Gauss-Newton on R(k_j) = 0 with the bound level held")
NB = 10
basis = np.array([(1 / np.cosh(kap * s) ** 2) * np.tanh(kap * s) ** (2 * m) for m in range(NB)])   # even, decaying as the record
ks2 = np.linspace(0.3, 3.6, 12)

def residuals(c, g, zstart):
    zeta = zstart + c @ basis
    S = S_matrix(zeta, g)
    out = []
    for k in ks2:
        R, T, _ = reflection(S, g, k, zeta)
        out += [R.real, R.imag]
    out.append(bound_level(S, g) / kap ** 2 - 1.0)          # the bound level held at kappa^2
    return np.array(out)

for g in [0.4, 0.8]:
    t0 = time.time()
    zstart = z0(s) + g ** 2 * z2                              # the g^2 shape as the start
    r0 = residuals(np.zeros(NB), g, zstart)
    sol = least_squares(residuals, np.zeros(NB), args=(g, zstart), method='lm', xtol=1e-12, ftol=1e-12, max_nfev=200)
    zex = zstart + sol.x @ basis
    S = S_matrix(zex, g)
    Rs = {k: abs(reflection(S, g, k, zex)[0]) for k in [0.5, 1.0, 1.5, 2.0, 3.0, 3.5]}
    print(f"\n g = {g}: start from the g^2 shape: max|R| = {np.max(np.abs(r0[:-1])):.2e}, bound level/kappa^2 = {1 + r0[-1]:.6f}")
    print(f"   after Gauss-Newton ({sol.nfev} evaluations, status {sol.status}): |R(k)| = " +
          ", ".join(f"{v:.1e}" for v in Rs.values()) + f" at k = {list(Rs)}; bound level/kappa^2 = {bound_level(S, g) / kap ** 2:.8f}")
    print(f"   distance of the exact record from the soliton: max|z - z0| = {np.max(np.abs(zex - z0(s))):.3e};"
          f" from the g^2 shape: {np.max(np.abs(zex - zstart)):.3e}  (z0 max = {np.max(z0(s)):.3f}); coefficients {np.round(sol.x, 5)}")
    print(f"   the record at s = 0, 1, 2, 3: " + ", ".join(f"{zex[np.argmin(np.abs(s - x))]:.5f}" for x in [0, 1, 2, 3])
          + "   (soliton: " + ", ".join(f"{z0(x):.5f}" for x in [0, 1, 2, 3]) + ")")
    print(f"   [{time.time() - t0:.0f} s]")
