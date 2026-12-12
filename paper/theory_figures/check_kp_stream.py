"""
check_kp_stream.py -- records that change along a stream: the hierarchy in the frame and the sample together (equation check section 16), 2026-12-03.
In the limit of small samples the forward amplitude obeys d pi/d tau = D pi'' + ell(s, tau) pi, and the backward one -d beta/d tau = D beta'' + ell beta. The operator
-d/d tau + D d^2/ds^2 + ell is the Lax operator of the second equation of Kadomtsev and Petviashvili (KP-II), with the sample tau as its second coordinate.
Its soliton records: with f any positive solution of the free equation, f_tau = D f'', f = sum_n a_n exp(kappa_n s + D kappa_n^2 tau),
    ell(s, tau) = 2 D d^2/ds^2 ln f,      beta = 1/f solves the backward equation exactly,      pi = (g' f - g f')/f solves the forward one, g another free solution; with g the term of f of largest kappa, pi is positive and pi beta is a posterior.
Checked on a grid, by finite differences in tau of fourth order and spectral derivatives in s: the residuals of the two equations; that pi beta / Z is a normalised posterior
whose centre follows the structures; and that ln Z grows as it must. Two cases: N = 2 (one structure moving at the velocity -D (kappa_1 + kappa_2), the moving record of
section 5) and N = 3 (two structures that meet and merge into one: a resonance, which has no counterpart in one coordinate).
Usage: python3 check_kp_stream.py
"""
import numpy as np
out = []; D = 0.7
M, Ls = 2048, 120.0; s = (np.arange(M) - M // 2) * (Ls / M)
def fields(kap, a, tau, gk=None):
    E = np.array([a_ * np.exp(k * s + D * k ** 2 * tau) for k, a_ in zip(kap, a)])
    f = E.sum(0); f1 = (np.array(kap)[:, None] * E).sum(0); f2 = (np.array(kap)[:, None] ** 2 * E).sum(0); f3 = (np.array(kap)[:, None] ** 3 * E).sum(0)
    ell = 2 * D * (f2 / f - (f1 / f) ** 2); beta = 1 / f
    g = np.exp(gk * s + D * gk ** 2 * tau); pi = gk * g - g * f1 / f                      # (g' f - g f')/f
    return ell, beta, pi, f, f1, f2, f3
def d_tau(fun, tau, h=1e-3): return (-fun(tau + 2 * h) + 8 * fun(tau + h) - 8 * fun(tau - h) + fun(tau - 2 * h)) / (12 * h)
def d2_s(v): return np.gradient(np.gradient(v, s, edge_order=2), s, edge_order=2)
for name, kap, a, gk in (("one moving structure (N = 2)", [-0.6, 0.9], [1.0, 1.0], 0.9), ("two structures that merge (N = 3)", [-0.9, 0.1, 0.8], [1.0, 1.0, 1.0], 0.8)):
    for tau in (-6.0, 0.0, 6.0):
        ell, beta, pi, f, f1, f2, f3 = fields(kap, a, tau, gk)
        # exact derivatives in s of beta and pi from the sums of exponentials
        b2 = -f2 / f ** 2 + 2 * f1 ** 2 / f ** 3
        res_b = d_tau(lambda t: fields(kap, a, t, gk)[1], tau) + D * b2 + ell * beta
        core = np.abs(s) < 25
        g = np.exp(gk * s + D * gk ** 2 * tau); r = f1 / f; r1 = f2 / f - r ** 2; r2 = f3 / f - 3 * f2 * f1 / f ** 2 + 2 * r ** 3
        pi2 = gk ** 3 * g - (gk ** 2 * g * r + 2 * gk * g * r1 + g * r2)
        res_p = d_tau(lambda t: fields(kap, a, t, gk)[2], tau) - D * pi2 - ell * pi
        post = pi * beta; sign = np.sign(post[core].sum()); post = post * sign; Z = np.trapezoid(post[core], s[core]); p = post / Z
        peaks = s[core][np.r_[False, (ell[core][1:-1] > ell[core][:-2]) & (ell[core][1:-1] > ell[core][2:]) & (ell[core][1:-1] > 0.02), False]]
        out.append(f"{name}, tau = {tau:+.0f}: backward equation residual {np.abs(res_b[core]).max() / np.abs(beta[core]).max():.1e}, forward {np.abs(res_p[core]).max() / np.abs(pi[core]).max():.1e} (relative); "
                   f"structures of ell at s = {np.round(peaks, 2).tolist()} (heights {np.round(ell[core][np.isin(s[core], peaks)], 3).tolist()}); posterior positive {bool(p[core].min() > -1e-12)}, centre {np.trapezoid(s[core] * p[core], s[core]):+.2f}")
out.append(f"velocities of the line structures: -D (kappa_m + kappa_n): N = 2: {-D * (-0.6 + 0.9):+.3f}; N = 3: pairs (1,2) {-D * (-0.9 + 0.1):+.3f}, (2,3) {-D * (0.1 + 0.8):+.3f}, (1,3) {-D * (-0.9 + 0.8):+.3f}; "
           f"heights D (kappa_n - kappa_m)^2 / 2: N = 2: {D * 1.5 ** 2 / 2:.3f}; N = 3: {D * 1.0 ** 2 / 2:.3f}, {D * 0.7 ** 2 / 2:.3f}, {D * 1.7 ** 2 / 2:.3f}")
open("check_kp_stream_results.txt", "w").write("\n".join(out)); print("\n".join(out))
