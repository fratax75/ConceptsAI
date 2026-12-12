"""
Check of the general equation of the footprints at the second order in the error of the frame (Section 5.3): for any generator Q, any metric h of the background and any law of the
frames s_t, the exact average  w = <h_s>^-1 <h_s E> w*  (s = s_t - eps, eps ~ N(0, Delta), E = e^{eps Q}, h_s = e^{s Q^T} h e^{s Q}) against the second-order form
  <h_{s_t}> (w - w*) = -1/2 Delta <h_{s_t} Q^2 + 2 Q^T h_{s_t} Q> w*,
which near the reference frame reads w = (1 - 1/2 Delta L) w* with L = Q^2 + 2 Q^dag Q, Q^dag = h^-1 Q^T h. Random 6x6 h (positive) and Q = A + eta S with A h-antisymmetric and
S h-symmetric; laws of s_t: none, Gaussian of spread 0.5 and 1, and a half line (mean 1, spread 0.3) with a contracting S, the frame that loses information. The residual divided by Delta must
scale as Delta. Also the operator identities on a ring for a shift with a gain (Q = -D + a) and with a smoothing (Q = -D + nu D^2), D the spectral derivative.
Usage: python3 make_general_operator_check.py
"""
import numpy as np
from scipy.linalg import expm
rng = np.random.default_rng(1); M = 6; out = []
xe, we = np.polynomial.hermite_e.hermegauss(40); we = we / we.sum()
h = rng.standard_normal((M, M)); h = h @ h.T + M * np.eye(M); hi = np.linalg.inv(h)
B = rng.standard_normal((M, M)); A = 0.5 * (B - hi @ B.T @ h); C = rng.standard_normal((M, M)); S = 0.5 * (C + hi @ C.T @ h)
def exact(Q, D, sts, wst):
    L = np.zeros((M, M)); R = np.zeros((M, M))
    for st, ws in zip(sts, wst):
        for e, w in zip(np.sqrt(D) * xe, we):
            s = st - e; hs = expm(s * Q.T) @ h @ expm(s * Q); L += ws * w * hs; R += ws * w * hs @ expm(e * Q)
    return np.linalg.solve(L, R)
def second(Q, D, sts, wst):
    hb = sum(ws * expm(st * Q.T) @ h @ expm(st * Q) for st, ws in zip(sts, wst))
    K = sum(ws * (expm(st * Q.T) @ h @ expm(st * Q) @ Q @ Q + 2 * Q.T @ expm(st * Q.T) @ h @ expm(st * Q) @ Q) for st, ws in zip(sts, wst))
    return np.eye(M) - 0.5 * D * np.linalg.solve(hb, K)
cases = [("symmetry", A, 0.0, 0.0), ("A + 0.5 S", A + 0.5 * S, 0.0, 0.5), ("A + S", A + S, 0.0, 0.5), ("half line, contracting S", A - 0.5 * S @ S, 1.0, 0.3)]
for name, Q, mean, sig in cases:
    sts = [mean] if sig == 0 else list(mean + sig * xe); wst = [1.0] if sig == 0 else list(we)
    r = [np.abs(exact(Q, D, sts, wst) - second(Q, D, sts, wst)).max() / D for D in (1e-3, 1e-4)]
    out.append(f"{name:28s}: residual/Delta {r[0]:.1e} at Delta = 1e-3, {r[1]:.1e} at 1e-4 (ratio {r[0] / r[1]:.1f}, second order if ~10)")
Ng = 64; k = 2 * np.pi * np.fft.fftfreq(Ng, 1 / Ng) / Ng; F = np.fft.fft(np.eye(Ng), axis=0); Fi = np.linalg.inv(F); Dm = np.real(Fi @ np.diag(1j * k) @ F)
p = np.arange(Ng); a = 0.3 * np.cos(2 * np.pi * p / Ng); ap = Dm @ a; nu = 0.7
Qg = -Dm + np.diag(a); Lg = Qg @ Qg + 2 * Qg.T @ Qg; pred_g = -(Dm @ Dm + 2 * np.diag(a) @ Dm - np.diag(ap) - 3 * np.diag(a ** 2))
Qs = -Dm + nu * Dm @ Dm; Ls = Qs @ Qs + 2 * Qs.T @ Qs; pred_s = -(Dm @ Dm + 2 * nu * Dm @ Dm @ Dm - 3 * nu ** 2 * Dm @ Dm @ Dm @ Dm)
G = np.cumsum(a) * 1.0; G -= G.mean(); Ga = np.diag(np.exp(G)); Gai = np.diag(np.exp(-G))
ga = Ga @ (-Lg) @ Gai; pred_gauge = Dm @ Dm - 2 * np.diag(ap) - 4 * np.diag(a ** 2)
v = np.exp(-0.5 * ((p - 32) / 4.0) ** 2)
out.append(f"gain: |(Q^2 + 2Q^T Q) + (D^2 + 2aD - a' - 3a^2)| on a smooth profile {np.abs((Lg - pred_g) @ v).max() / np.abs(Lg @ v).max():.1e} (relative)")
out.append(f"smoothing: |(Q^2 + 2Q^T Q) + (D^2 + 2nu D^3 - 3nu^2 D^4)| {np.abs((Ls - pred_s) @ v).max() / np.abs(Ls @ v).max():.1e} (relative)")
out.append(f"gain, gauge v = e^(int a) w: |e^G(-L)e^-G - (D^2 - 2a' - 4a^2)| {np.abs((ga - pred_gauge) @ v).max() / np.abs(ga @ v).max():.1e} (relative; the cumulative sum stands for int a on the grid)")
open("general_operator_check_results.txt", "w").write("\n".join(out)); print("\n".join(out))
