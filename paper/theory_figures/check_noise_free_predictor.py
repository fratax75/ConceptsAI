"""Checks for Section 2 of the main text and S1 of the SI after the rewrite of 2026-12-15 (exact targets, no noise).

A one-dimensional case on a periodic domain, with the operator A = -sigma^2 d^2 + lambda d^4 (uniform clouds, m = 2),
its Green's function on a grid, B fixed points: (1) the field P = sum_n mu_n G(., y_n) with mu = K^-1 F takes the targets
exactly; (2) it has the least energy E = P A P / 2 among the fields that take the targets (a random interpolant costs more);
(3) the evidence profiled over the scale beta, -(B/2) ln(F K^-1 F) - (1/2) ln det K + (B/2)(ln(B/2 pi) - 1), equals the
maximum over beta of the full evidence found numerically.
"""
import numpy as np

rng = np.random.default_rng(1)
n, Lbox = 512, 2 * np.pi
y = np.linspace(0, Lbox, n, endpoint=False)
k = 2 * np.pi * np.fft.fftfreq(n, d=Lbox / n)
sigma2, lam = 0.05, 1e-3
spectrum = sigma2 * k**2 + lam * k**4
spectrum[0] = 1e-6                                   # a small mass for the zero mode, so that A is invertible on the torus
G_hat = 1.0 / spectrum                               # the Green's function in Fourier space


def green(y1, y2):
    """G(y1, y2) on the periodic domain, by the inverse transform."""
    d = y1 - y2
    return np.real(np.sum(G_hat[None, :] * np.exp(1j * np.outer(d, k)), axis=1) / Lbox)


B = 12
idx = np.sort(rng.choice(n, B, replace=False))
yn = y[idx]
F = np.sin(yn) + 0.3 * np.cos(3 * yn)
K = np.array([[green(np.array([a]), np.array([b]))[0] for b in yn] for a in yn])
mu = np.linalg.solve(K, F)
P = sum(mu[j] * green(y, np.array([yn[j]])) for j in range(B))

print("1. The field passes through the fixed points: max |P(y_n) - F_n| =", np.max(np.abs(P[idx] - F)))


def energy(field):
    f_hat = np.fft.fft(field) * (Lbox / n)
    return np.real(np.sum(spectrum * np.abs(f_hat)**2)) / Lbox / 2


E0 = energy(P)
worse = 0
for trial in range(20):
    bump = rng.standard_normal(n)
    bump = np.real(np.fft.ifft(np.fft.fft(bump) * np.exp(-(k / 8)**2)))   # a smooth perturbation
    bump -= sum(np.linalg.solve(K, bump[idx])[j] * green(y, np.array([yn[j]])) for j in range(B))   # with zero value at the fixed points
    Q = P + 0.3 * bump / np.max(np.abs(bump)) if np.max(np.abs(bump)) > 0 else P
    worse += energy(Q) > E0 - 1e-12
print("2. Least energy among the interpolants: E(P) = %.4g; other interpolants cost more in %d of 20 trials" % (E0, worse))

sign, logdetK = np.linalg.slogdet(K)
q = F @ np.linalg.solve(K, F)
profiled = -B / 2 * np.log(q) - logdetK / 2 + B / 2 * (np.log(B / (2 * np.pi)) - 1)
betas = np.exp(np.linspace(np.log(1e-3), np.log(1e3), 20001))
full = -betas / 2 * q - logdetK / 2 + B / 2 * np.log(betas) - B / 2 * np.log(2 * np.pi)
print("3. The evidence profiled over the scale: formula %.6f, numerical maximum over beta %.6f, at beta = %.4g against B/(F K^-1 F) = %.4g"
      % (profiled, full.max(), betas[full.argmax()], B / q))
