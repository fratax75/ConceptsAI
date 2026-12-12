"""
The threshold of the self-consistent solution for a general footprint and a general (normal) generator (Section 5.3).
At the second order, with the blur resummed as it is exact for a symmetry, w = e^{-Delta L/2} w*, L = Q^2 + 2 Q^dag Q, and the error closes on Delta = 1/I, I = <x^2> ||Q w||_h^2.
With E = <x^2> w*^T h w* the energy of the footprint and kappa^2(Delta) = ||Q w||_h^2 / ||w*||_h^2 its information on the frame per unit energy after the blur, the self-consistency is
  E Delta kappa^2(Delta) = 1,   so a solution exists only for E >= E_c = 1 / max_Delta [Delta kappa^2(Delta)].
For a normal generator with eigenvalues sigma + i beta (symmetric and antisymmetric parts commuting), a mode contributes Delta (sigma^2 + beta^2) e^{-Delta (3 sigma^2 + beta^2)} <= 1/e, so E_c >= e for
any footprint, and >= 3e for a purely symmetric generator. Checks: the Gaussian footprint on a shift (E_c = 3 sqrt 3); random footprints on a shift (E_c >= e); shift with a constant gain a
(normal), as a function of a; pure constant gain (E_c = 3e); shift with a constant smoothing nu (normal).
Usage: python3 make_threshold_general.py
"""
import numpy as np
M = 512; p = np.arange(M) - M / 2; k = 2 * np.pi * np.fft.fftfreq(M); out = []
def Ec(what, sigma, beta, Delta=np.logspace(-4, 4, 4000)):
    W = np.abs(what) ** 2; W = W / W.sum()
    vals = [d * np.sum(W * (sigma ** 2 + beta ** 2) * np.exp(-d * (3 * sigma ** 2 + beta ** 2))) for d in Delta]
    return 1 / max(vals)
for a in (2.0, 4.0, 8.0):
    w = np.exp(-p ** 2 / (2 * a ** 2)); what = np.fft.fft(np.fft.ifftshift(w))
    out.append(f"Gaussian footprint, width {a}, shift: E_c = {Ec(what, 0 * k, k):.3f} (3 sqrt 3 = {3 * np.sqrt(3):.3f})")
rng = np.random.default_rng(3); ecs = []
for _ in range(200):
    w = np.convolve(rng.standard_normal(M), np.exp(-np.arange(-20, 21) ** 2 / (2 * rng.uniform(1, 8) ** 2)), mode="same") * np.exp(-p ** 2 / (2 * rng.uniform(5, 60) ** 2))
    ecs.append(Ec(np.fft.fft(np.fft.ifftshift(w)), 0 * k, k))
out.append(f"200 random footprints, shift: E_c from {min(ecs):.2f} to {max(ecs):.2f}, median {np.median(ecs):.2f}; bound e = {np.e:.3f}")
w = np.cos(0.3 * p) * np.exp(-p ** 2 / (2 * 120 ** 2)); out.append(f"narrow-band footprint (a wave packet), shift: E_c = {Ec(np.fft.fft(np.fft.ifftshift(w)), 0 * k, k):.3f} (approaches e)")
w = np.exp(-p ** 2 / (2 * 4.0 ** 2)); what = np.fft.fft(np.fft.ifftshift(w))
for g in (0.0, 0.1, 0.25, 0.5):
    out.append(f"Gaussian width 4, shift with a constant gain a = {g}: E_c = {Ec(what, g + 0 * k, k):.3f}")
out.append(f"pure constant gain: E_c = {Ec(what, 1 + 0 * k, 0 * k):.3f} (3e = {3 * np.e:.3f})")
for nu in (0.0, 1.0, 2.0, 4.0):
    out.append(f"Gaussian width 4, shift with a constant smoothing nu = {nu} (eigenvalues sigma = -nu k^2, beta = -k): E_c = {Ec(what, -nu * k ** 2, k):.3f}")
open("threshold_general_results.txt", "w").write("\n".join(out)); print("\n".join(out))
