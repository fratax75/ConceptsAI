"""
Learning as a field, first numerical tests (Section 4.1 of the main text).

One component of the context, uniform on [-1, 1]; B samples (x_t, F_t), F_t = F(x_t) + noise of standard deviation 0.02.
The field minimises  U = 1/(2B) sum_t (F_t - F_hat(x_t))^2 + 1/2 int w(x) F_hat'(x)^2 dx,  w = p_bar Sigma  (Eq. (16)),
computed on a grid of M nodes (finite differences, the field interpolated linearly to the samples), with the weight w of the field term:
    uniform:  p_bar = 1/2 and Sigma = s^2 / 12, with s the mean spacing of the samples (the second moment of a Voronoi cell of length s);
    Voronoi:  w(x) = 1/B sum_t N(x; x_t, Sigma_t) Sigma_t, with Sigma_t = (a^2 - a b + b^2)/3 from the half-gaps a, b to the neighbours of sample t (Eq. (17)).
Tests:
  1. the discretisation converges: the field on grids of 250, 1000, 4000 nodes against a grid of 16000 nodes;
  2. the principle of the maximum: the number of extrema of the field between samples;
  3. the error on new contexts against the noise-free response, for tanh(8x), the rectifier max(0, x), |x| and sin(3 pi x), for B = 20, 50 and 200,
     compared with the best polynomial (degree chosen on the noise-free error, an oracle in its favour) and the interpolating cubic spline;
  4. the strength: the error on new contexts with the weight multiplied by alpha from 10^-2 to 10^4, and the best alpha.
"""
import numpy as np
from scipy.sparse import diags, csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.interpolate import CubicSpline
rng = np.random.default_rng(0)
xt_test = np.linspace(-1, 1, 4001)
funcs = {"tanh(8x)": lambda x: np.tanh(8 * x), "max(0,x)": lambda x: np.maximum(0, x), "|x|": lambda x: np.abs(x), "sin(3 pi x)": lambda x: np.sin(3 * np.pi * x)}

def weight(x, X, kind):
    Xs = np.sort(X); B = len(Xs)
    if kind == "uniform":
        s = 2.0 / B; return np.full_like(x, 0.5 * s ** 2 / 12)
    gaps = np.diff(Xs); a = np.r_[Xs[0] + 1, gaps / 2]; b = np.r_[gaps / 2, 1 - Xs[-1]]          # half-gaps, edges closed by the support
    a[0] = Xs[0] + 1; b[-1] = 1 - Xs[-1]
    S = (a ** 2 - a * b + b ** 2) / 3
    w = np.zeros_like(x)
    for xt, St in zip(Xs, S):
        w += np.exp(-(x - xt) ** 2 / (2 * St)) / np.sqrt(2 * np.pi * St) * St
    return w / B

def solve_field(X, Y, M, kind="uniform", alpha=1.0):
    g = np.linspace(-1, 1, M); h = g[1] - g[0]; B = len(X)
    mid = 0.5 * (g[1:] + g[:-1]); w = alpha * weight(mid, X, kind)
    L = diags([np.r_[w, 0] + np.r_[0, w], -w, -w], [0, 1, -1], shape=(M, M)) / h          # field term: sum w (du)^2 / h
    j = np.clip(((X + 1) / h).astype(int), 0, M - 2); f = (X - g[j]) / h                      # linear interpolation to the samples
    I = csr_matrix((np.r_[1 - f, f], (np.r_[np.arange(B), np.arange(B)], np.r_[j, j + 1])), shape=(B, M))
    A = (I.T @ I) / B + L; rhs = I.T @ Y / B
    return g, spsolve(A.tocsc(), rhs)

def test_error(g, u, F):
    return np.mean((np.interp(xt_test, g, u) - F(xt_test)) ** 2)

# 1. convergence of the discretisation
X = rng.uniform(-1, 1, 50); Y = np.tanh(8 * X) + 0.02 * rng.standard_normal(50)
gf, uf = solve_field(X, Y, 16000)
print("1. convergence (tanh(8x), B = 50): largest difference from the field on 16000 nodes:",
      ", ".join(f"M = {M}: {np.max(np.abs(np.interp(gf, *solve_field(X, Y, M)) - uf)):.1e}" for M in (250, 1000, 4000)))

# 2. principle of the maximum
for kind in ("uniform", "Voronoi"):
    g, u = solve_field(X, Y, 16000, kind); Xs = np.sort(X); extra = 0
    for lo, hi in zip(Xs[:-1], Xs[1:]):
        m = (g > lo + 1e-9) & (g < hi - 1e-9); du = np.diff(u[m])
        extra += np.sum(np.sign(du[1:]) * np.sign(du[:-1]) < 0) if m.sum() > 2 else 0
    print(f"2. {kind} clouds: extrema of the field strictly between samples: {extra} (over {len(Xs) - 1} intervals)")

# 3. errors on new contexts, and 4. the strength
print("3./4. error on new contexts (medians over 10 records); best multiplier of the strength")
for name, F in funcs.items():
    for B in (20, 50, 200):
        rows = []
        for rep in range(10):
            X = rng.uniform(-1, 1, B); Y = F(X) + 0.02 * rng.standard_normal(B)
            eu = test_error(*solve_field(X, Y, 4000, "uniform"), F); ev = test_error(*solve_field(X, Y, 4000, "Voronoi"), F)
            o = np.argsort(X); cs = CubicSpline(X[o], Y[o]); es = np.mean((cs(xt_test) - F(xt_test)) ** 2)
            ep = min(np.mean((np.polynomial.legendre.legval(xt_test, np.polynomial.legendre.legfit(X, Y, d)) - F(xt_test)) ** 2) for d in range(1, min(B - 2, 25)))
            alphas = 10.0 ** np.arange(-2, 4.01, 0.5); ea = [test_error(*solve_field(X, Y, 2000, "uniform", a), F) for a in alphas]
            rows.append((eu, ev, es, ep, alphas[int(np.argmin(ea))], min(ea)))
        r = np.median(np.array(rows), 0)
        print(f"   {name:12s} B={B:4d}: field uniform {r[0]:.2e}, Voronoi {r[1]:.2e} | cubic spline {r[2]:.2e} | best polynomial {r[3]:.2e} | best alpha {r[4]:.2g} (error {r[5]:.2e})")
