"""The invariants of a record without reflection are the power sums of its kappa's: N independent for N structures,
and the places carry none.  Two-soliton record of Eq. 12 (Kay-Moses) with D = 1, u = l/D; the KdV of the manuscript is
u_a = u''' + 6 u u', whose first invariants are I1 = int u, I2 = int u^2, I3 = int (u^3 - u'^2/2); for one soliton
2 k^2 sech^2(k s) they are 4k, 16k^3/3, 32k^5/5.  Run: python3 check_record_invariants.py > check_record_invariants_results.txt"""
import numpy as np
s = np.linspace(-40, 40, 160001); h = s[1] - s[0]
def record(kap, places):
    kap = np.array(kap, float); c2 = 2 * kap * np.exp(2 * kap * places)
    c = np.sqrt(c2)
    E = np.exp(-np.outer(kap, s))                                    # e^{-kappa_n s}
    A = (c[:, None] * c[None, :])[:, :, None] * (E[:, None, :] * E[None, :, :]) / (kap[:, None] + kap[None, :])[:, :, None]
    psi = np.empty((len(kap), s.size))
    for j in range(s.size):
        psi[:, j] = np.linalg.solve(np.eye(len(kap)) + A[:, :, j], c * E[:, j])
    return 4 * np.sum(kap[:, None] * psi ** 2, axis=0)
def invariants(u):
    up = np.gradient(u, h)
    return np.trapezoid(u, s), np.trapezoid(u ** 2, s), np.trapezoid(u ** 3 - up ** 2 / 2, s)
kap = [1.0, 0.6]
for places in ([0.0, 0.0], [-6.0, 5.0]):
    u = record(kap, np.array(places))
    I = invariants(u)
    P = (4 * sum(k for k in kap), 16 / 3 * sum(k ** 3 for k in kap), 32 / 5 * sum(k ** 5 for k in kap))
    print(f"two solitons, kappa = {kap}, places = {places}: max u = {u.max():.4f}")
    print(f"   I1 = {I[0]:.6f}  (4 sum k      = {P[0]:.6f});  I2 = {I[1]:.6f}  (16/3 sum k^3 = {P[1]:.6f});  I3 = {I[2]:.6f}  (32/5 sum k^5 = {P[2]:.6f})")
# from I1, I2 back to the kappa's: e1 = sum k, p3 = sum k^3 = e1^3 - 3 e1 e2  ->  e2, then the roots
u = record(kap, np.array([-6.0, 5.0])); I = invariants(u)
e1 = I[0] / 4; p3 = I[1] * 3 / 16; e2 = (e1 ** 3 - p3) / (3 * e1)
roots = np.roots([1, -e1, e2])
print(f"   from I1 and I2 alone: kappa = {np.sort(roots)[::-1]}  (true {sorted(kap, reverse=True)}); then I3 is fixed: 32/5 sum k^5 = {32 / 5 * sum(r ** 5 for r in roots):.6f} (measured {I[2]:.6f})")
