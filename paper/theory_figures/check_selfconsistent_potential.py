"""
check_selfconsistent_potential.py -- the potential that makes the evidence largest under a quadratic cost is the soliton of the nonlinear Schroedinger equation (note of 2026-12-01,
after reading Krajenbrink & Le Doussal on the {P, Q} system).

The evidence per sample of a record that is held is lambda_0[ell], the largest eigenvalue of L = D p^2 + ell(s) (the leading term of the operator of the evidence), and by Eq. 26 of the
main text its derivative in the potential at a frame s is the posterior there, d lambda_0 / d ell(s) = psi_0(s)^2. Let the potential be free, with a quadratic cost:
        maximise   lambda_0[ell] - (1 / 2g) * integral of ell(s)^2 ds.
Stationarity: ell(s) = g psi_0(s)^2, the potential proportional to the posterior it produces, and then  D psi_0'' + g psi_0^3 = lambda_0 psi_0,  the stationary nonlinear Schroedinger
equation, whose normalised solution is the soliton
        psi_0(s) = sqrt(kappa / 2) / cosh(kappa (s - s_0)),   kappa = g / (4 D),   lambda_0 = D kappa^2 = g^2 / (16 D),   ell(s) = 2 D kappa^2 / cosh^2(kappa (s - s_0)).
The script iterates ell <- g psi_0[ell]^2 from a random start on a grid and compares with these formulas.
Usage: python3 check_selfconsistent_potential.py
"""
import numpy as np
out = []
for D, g in ((1.0, 4.0), (2.0, 4.0), (1.0, 8.0)):
    h = 0.05; s = np.arange(-20, 20, h); n = len(s); Lap = (-2 * np.eye(n) + np.eye(n, k=1) + np.eye(n, k=-1)) / h ** 2
    rng = np.random.default_rng(0); ell = 0.5 * np.exp(-0.5 * (s - 1.0) ** 2) + 0.05 * rng.random(n)
    for it in range(400):
        val, vec = np.linalg.eigh(D * Lap + np.diag(ell)); psi = vec[:, -1] / np.sqrt(h); psi *= np.sign(psi.sum()); new = g * psi ** 2
        if np.abs(new - ell).max() < 1e-10: break
        ell = 0.5 * ell + 0.5 * new
    kappa = g / (4 * D); s0 = (s * psi ** 2).sum() * h; exact = np.sqrt(kappa / 2) / np.cosh(kappa * (s - s0))
    out.append(f"D = {D:g}, g = {g:g}: {it + 1} iterations; lambda_0 = {val[-1]:.4f} (formula g^2/16D = {g * g / (16 * D):.4f}); largest difference of psi_0 from the soliton {np.abs(psi - exact).max():.1e} "
               f"(its maximum {exact.max():.3f}); width 1/kappa = {1 / kappa:.2f}")
open("check_selfconsistent_potential_results.txt", "w").write("\n".join(out)); print("\n".join(out))
