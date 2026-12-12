"""
check_concept_with_potential.py -- a concept of the form p^2 + V(q), with the potential to be found (first look, for the draft subsection "Learning a concept").

The data are the values on a grid of step h of a function that obeys (p^2 + V(q)) F = 0 with V(q) = E - q^2: F(q) = (4 q^2 - 2) exp(-q^2 / 2), the third Hermite function, E = 5,
on -3 <= q <= 3, with an error of standard deviation `noise` on each value. The known concepts are p, here the second difference of three consecutive values, and q, the multiplication by
the coordinate. The new concept is sought as a combination of the words p^2, 1, q, q^2 (Eq. 18 of the main text):
    theta_0 (p^2 F) + theta_1 F + theta_2 q F + theta_3 q^2 F = 0   at every interior point of the grid,
and theta is the singular vector of least singular value of the matrix of the four columns. The truth is theta proportional to (1, 5, 0, -1).
Measured, median of 200 draws: theta_1/theta_0, theta_2/theta_0, theta_3/theta_0 for two steps of the grid and three sizes of the error.
Usage: python3 check_concept_with_potential.py
"""
import numpy as np
out = []
for h in (0.2, 0.1):
    q = np.arange(-3, 3 + h / 2, h); F0 = (4 * q ** 2 - 2) * np.exp(-q ** 2 / 2)
    for noise in (0.0, 1e-3, 1e-2):
        th = []
        for draw in range(200):
            rng = np.random.default_rng(draw); F = F0 + noise * rng.standard_normal(len(q)); d2 = (F[2:] - 2 * F[1:-1] + F[:-2]) / h ** 2; Fi, qi = F[1:-1], q[1:-1]
            A = np.stack([d2, Fi, qi * Fi, qi ** 2 * Fi], 1); A = A / np.linalg.norm(A, axis=0); v = np.linalg.svd(A)[2][-1] / np.linalg.norm(np.stack([d2, Fi, qi * Fi, qi ** 2 * Fi], 1), axis=0)
            th.append(v[1:] / v[0])
        m = np.median(th, 0); s = np.std(th, 0)
        out.append(f"step {h}, {len(q)} values, error {noise:g}: theta_1/theta_0 = {m[0]:.2f} +- {s[0]:.2f} (true 5), theta_2/theta_0 = {m[1]:+.2f} +- {s[1]:.2f} (true 0), theta_3/theta_0 = {m[2]:.2f} +- {s[2]:.2f} (true -1)")
open("check_concept_with_potential_results.txt", "w").write("\n".join(out)); print("\n".join(out))
