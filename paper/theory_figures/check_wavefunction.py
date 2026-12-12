"""
check_wavefunction.py -- the wavefunction reading of Section 3.5, equation check section 6, 2026-12-03.

(1) CONTINUITY. A stream with records that change, on a line, small time step dt per sample: pi_{t+1} = e^{ell_t dt} e^{D dt p^2} pi_t, beta_t = e^{D dt p^2} e^{ell_{t+1} dt} beta_{t+1}.
    The posterior given all the records, p_t = pi_t beta_t / Z, obeys (p_{t+1} - p_t)/dt = -dJ/ds with J = D (pi dbeta/ds - beta dpi/ds) / Z, the potential ell cancelling:
    the continuity equation, with the current of quantum mechanics with pi, beta in the place of psi, psi*. Checked at an interior time for two values of dt.
    And the current against the drift: J = p v - D dp/ds with v = 2 D d ln(beta)/ds (the walk given the records, Section 3 of the equation check).
(2) THE STATIONARY STATE. For a held record, the leading term L = D p^2 + ell: lambda_0 = <ell>_{psi_0^2} - D int (psi_0')^2 (Rayleigh), and int (psi_0')^2 = I_F / 4, I_F the Fisher information of
    the posterior psi_0^2 about a shift of the frame: the evidence per sample = the average record minus D/4 times the Fisher information.
(3) UNCERTAINTY. Var_{psi_0^2}(s) * int (psi_0')^2 >= 1/4 (Heisenberg for a real psi, Delta s Delta p >= 1/2), equality for a Gaussian psi_0: harmonic record (equality),
    a non-quadratic record (strict).
(4) THE OTHER EIGENFUNCTIONS. One structure: psi_1 changes sign (not a probability). Two structures apart: psi_1 sits on the second structure and is positive there.
Usage: python3 check_wavefunction.py [number of grid points, default 1201, which writes the results file; 301 and 601 for the coarser grids]
"""
import numpy as np
from scipy.linalg import expm, eigh
out = []
import sys
NPTS = int(sys.argv[1]) if len(sys.argv) > 1 else 1201
x = np.linspace(-15, 15, NPTS); a = x[1] - x[0]; n = len(x)
Lap = (np.eye(n, k=1) + np.eye(n, k=-1) - 2 * np.eye(n)) / a ** 2; Lap[0, 0] = Lap[-1, -1] = -1 / a ** 2        # reflecting ends (no flux out)
grad = lambda f: np.gradient(f, a)
# (1) continuity
D = 0.5; rng = np.random.default_rng(7)
for dt in (0.02, 0.005):
    T = int(round(4.0 / dt)); K = expm(D * dt * Lap)
    centres = 3 * np.sin(np.linspace(0, 2, T + 2)); ells = [1.5 * np.exp(-0.5 * ((x - c) / 1.5) ** 2) for c in centres]
    pis = [np.exp(-0.5 * (x / 3) ** 2)]
    for t in range(1, T + 1): pis.append(np.exp(ells[t] * dt) * (K @ pis[-1]))
    betas = [np.ones(n)]
    for t in range(T, 0, -1): betas.insert(0, K.T @ (np.exp(ells[t] * dt) * betas[0]))
    t0 = T // 2; Z = (pis[t0] * betas[t0]).sum() * a
    p0 = pis[t0] * betas[t0] / Z; p1 = pis[t0 + 1] * betas[t0 + 1] / Z
    J = D * (pis[t0] * grad(betas[t0]) - betas[t0] * grad(pis[t0])) / Z
    lhs = (p1 - p0) / dt; rhs = -grad(J); inner = slice(n // 15, n - n // 15)
    v = 2 * D * grad(np.log(betas[t0])); J2 = p0 * v - D * grad(p0)
    out.append(f"(1) dt = {dt}: (p_t+1 - p_t)/dt against -dJ/ds, largest difference {np.max(np.abs(lhs - rhs)[inner]):.2e} (largest |dp/dt| {np.max(np.abs(lhs)):.2e}); "
               f"J against p v - D dp/ds with v = 2D dln(beta)/ds: {np.max(np.abs(J - J2)[inner]):.1e}; total probability {p0.sum() * a:.6f} -> {p1.sum() * a:.6f}")
# (2), (3) stationary state of L
for name, ell in (("harmonic record, ell = -s^2/2", -0.5 * x ** 2), ("non-quadratic record, a Gaussian bump", 2.0 * np.exp(-0.5 * (x / 1.0) ** 2))):
    for D in (0.1, 1.0):
        v, w = eigh(D * Lap + np.diag(ell)); psi = w[:, -1] / np.sqrt(a); psi *= np.sign(psi.sum()); p = psi ** 2
        kin = (grad(psi) ** 2).sum() * a; IF = (p * grad(np.log(p + 1e-300)) ** 2)[p > 1e-12].sum() * a
        lam_R = (p * ell).sum() * a - D * kin; m = (p * x).sum() * a; var = (p * (x - m) ** 2).sum() * a
        out.append(f"(2)(3) {name}, D = {D}: lambda_0 {v[-1]:.5f}; <ell> - D int psi'^2 = {lam_R:.5f}; int psi'^2 = {kin:.5f}, I_F/4 = {IF / 4:.5f}; Var * int psi'^2 = {var * kin:.4f} (>= 0.25)")
# (4) the other eigenfunctions
D = 0.5
for name, ell in (("one structure", 2.0 * np.exp(-0.5 * (x / 1.5) ** 2)), ("two structures apart", 2.0 * np.exp(-0.5 * ((x + 6) / 1.5) ** 2) + 1.6 * np.exp(-0.5 * ((x - 6) / 1.5) ** 2))):
    v, w = eigh(D * Lap + np.diag(ell)); p1 = w[:, -2]; p1 = p1 * np.sign(p1[np.argmax(np.abs(p1))])
    neg = (p1[p1 < 0] ** 2).sum() / (p1 ** 2).sum()
    out.append(f"(4) {name}: second eigenfunction, share of its weight where it is negative {neg:.2e}; centre of its square {(x * p1 ** 2).sum() / (p1 ** 2).sum():.2f}; lambda_0 - lambda_1 = {v[-1] - v[-2]:.4f}")
open(("check_wavefunction_results.txt" if NPTS == 1201 else f"check_wavefunction_results_{NPTS}_grid.txt"), "w").write("\n".join(out)); print("\n".join(out))
