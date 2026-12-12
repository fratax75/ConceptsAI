"""
Learning as geodesic motion (Section 4 of the main text; SI, Section "Learning as geodesic motion").

The rational predictor F_hat = N/P, N = a^nu x^nu (nu = 0..3), P = 1 + b^1 x + b^2 x^2, learns one channel F = tanh(8x) on a context uniform on [-1, 1]
(averages on a dense grid). The metric of the predictions is tilde gamma_AB = < d_A F_hat d_B F_hat > (called gamma in the code), the error E = 1/2 <(F - F_hat)^2>, and learning is the descent
    d beta^A / dt = - gamma^{AB} d_B E.
The paths of the descent from three starting points are compared with the geodesics of two metrics, through their geodesic curvature kappa_g
(zero for a geodesic travelled at a varying speed):
    the metric of the predictions itself, and the metric of the learning space  |grad <E>|^2 tilde gamma (called gamma_tilde in the code),
whose Christoffel symbols are those of gamma plus 1/2 (delta d ln phi + delta d ln phi - gamma gamma^-1 d ln phi), phi = |grad E|^2_gamma.
Also printed: the length of each path in gamma_tilde against the decrease of the error along it, which the geometry predicts to be equal.
"""
import numpy as np
from scipy.integrate import solve_ivp

x = np.linspace(-1, 1, 4001); avg = lambda u: np.trapezoid(u, x, axis=-1) / 2
F = np.tanh(8 * x)
m, q = 4, 2
Xa = np.stack([x ** k for k in range(m)]); Xb = np.stack([x ** (k + 1) for k in range(q)])

def parts(beta):
    a, b = beta[:m], beta[m:]
    N = a @ Xa; P = 1 + b @ Xb; Fh = N / P
    T = np.vstack([Xa / P, -N * Xb / P ** 2])
    D = len(beta); H = np.zeros((D, D, len(x)))
    for i in range(m):
        for k in range(q):
            H[i, m + k] = H[m + k, i] = -Xa[i] * Xb[k] / P ** 2
    for k in range(q):
        for l in range(q):
            H[m + k, m + l] = 2 * N * Xb[k] * Xb[l] / P ** 3
    return Fh, T, H

metric = lambda b: (lambda T: avg(T[:, None, :] * T[None, :, :]))(parts(b)[1])
def christoffel(b):
    _, T, H = parts(b); return np.einsum('ad,dbc->abc', np.linalg.inv(metric(b)), avg(T[:, None, None, :] * H[None, :, :, :]))
gradE = lambda b: (lambda p: -avg(p[1] * (F - p[0])))(parts(b))
E = lambda b: 0.5 * avg((F - parts(b)[0]) ** 2)
flow = lambda t, b: -np.linalg.solve(metric(b), gradE(b))
phi = lambda b: (lambda g: g @ np.linalg.solve(metric(b), g))(gradE(b))

def christoffel_conformal(b, h=1e-6):
    G = christoffel(b); gm = metric(b); D = len(b); I = np.eye(D)
    dl = np.array([(np.log(phi(b + h * e)) - np.log(phi(b - h * e))) / (2 * h) for e in I])
    up = np.linalg.solve(gm, dl)
    return G + 0.5 * (np.einsum('ab,c->abc', I, dl) + np.einsum('ac,b->abc', I, dl) - np.einsum('a,bc->abc', up, gm))

def kappa_g(v, acc, Gam, gm):
    a = acc + np.einsum('abc,b,c->a', Gam, v, v); n2 = v @ gm @ v
    ap = a - (a @ gm @ v) / n2 * v
    return np.sqrt(max(ap @ gm @ ap, 0)) / n2

for name, b0 in {"A": np.r_[0.0, 6.0, 0.0, -4.0, 0.0, 4.0], "B": np.r_[0.0, 3.0, 0.0, 0.0, 0.0, 1.0], "C": np.r_[0.1, 8.0, -0.1, -10.0, 0.0, 8.0]}.items():
    sol = solve_ivp(flow, (0, 8), b0, rtol=1e-11, atol=1e-13, dense_output=True)
    kg, kc = [], []
    for t in np.linspace(0.05, 4, 40):
        b = sol.sol(t); v = flow(t, b); eps = 1e-6
        acc = (flow(t, b + eps * v) - flow(t, b - eps * v)) / (2 * eps)
        gm = metric(b); kg.append(kappa_g(v, acc, christoffel(b), gm)); kc.append(kappa_g(v, acc, christoffel_conformal(b), phi(b) * gm))
    ts = np.linspace(0, 4, 4001); bs = sol.sol(ts).T; L = 0.0
    for i in range(len(ts) - 1):
        bm = (bs[i] + bs[i + 1]) / 2; d = bs[i + 1] - bs[i]; L += np.sqrt(phi(bm) * (d @ metric(bm) @ d))
    print(f"start {name}: kappa_g median in gamma {np.median(kg):.2e}, in gamma_tilde {np.median(kc):.2e} (max {max(kc):.1e});  "
          f"length in gamma_tilde {L:.6f}, decrease of E {E(bs[0]) - E(bs[-1]):.6f}")
