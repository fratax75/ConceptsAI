"""
Convexity tests for the rational predictor (Sections 4 and 5 of the main text).

One channel, one context component uniform on [-1, 1], noise 0.02, B samples. Rational predictor F_hat = N/P, N = a^nu x^nu (nu = 0..m-1),
P = 1 + (u0 + u1 x)^2 + (v x)^2, a denominator of degree 2 with P - 1 a sum of squares, so P >= 1 everywhere.
The error to minimise is the mean squared error on the record, E = 1/2 mean (y - N/P)^2.
Methods:
  (S)   surrogate: the linearised fit of Section 5, convex, rays + sum of squares, solved once (global minimum of the surrogate);
  (S+k) the surrogate refitted k = 3 times with the weight of the feedback, w = 1/P;
  (D)   descent of the true error (Levenberg-Marquardt, the natural-gradient descent of Section 4 with damped steps) over all coefficients,
        from 40 random starts;
  (V)   descent with the denominator alone as coordinate: for every denominator the numerator is the least-squares fit, convex and global,
        and the reduced error E(P) is descended, from 40 random starts;
  (S->D) the descent of the true error over all coefficients, started at the surrogate;
  (S->V) the descent over the denominator alone, the numerator solved exactly at every step, started at the denominator of the surrogate:
         the method of the main text.
Reported: the record error reached, the gap to the best found by any method, and for the multi-start methods the fraction of starts that reach
the best (within 1e-9 relative) and the number of distinct end values (local minima).
Second test: a denominator of degree 4, P = 1 + m^T L L^T m with m = (1, x, x^2) and L lower triangular, a numerator of degree 5, B = 1000,
for tanh(20x) and |x|: the descents (D) and (V) from 40 random starts, with the fraction that reach the best and the number of distinct end values.
Third test: the rectifier of neural networks, F = max(0, x), with a kink at zero, numerator degree 5 and denominator degree 4, B = 200 and 1000:
the method of the main text (convex start, then the descent over the denominator alone), against the best polynomial of degree 4 to 16 and the polynomial with as many coefficients, degree 11, with the
mean squared error of the prediction on new contexts (a dense grid, without the noise), and the descent over the denominator from 40 random starts.
Requires numpy, scipy and cvxpy.
"""
import numpy as np, cvxpy as cp
from scipy.optimize import least_squares
rng = np.random.default_rng(7)

def P_of(c, x):  u0, u1, v = c; return 1 + (u0 + u1 * x) ** 2 + (v * x) ** 2
def Xn(x, m):    return np.stack([x ** k for k in range(m)], 1)

def E_full(theta, x, y, m):
    a, c = theta[:m], theta[m:]; return 0.5 * np.mean((y - Xn(x, m) @ a / P_of(c, x)) ** 2)

def surrogate(x, y, m, iters=0):
    """linearised fit, rays + SOS on P - 1 (degree 2), refitted with w = 1/P"""
    Fm = Xn(x, m); G = np.stack([np.ones_like(x), x, x ** 2], 1); w = np.ones_like(x)
    for _ in range(iters + 1):
        Fw = Fm * w[:, None]; Y = (y[:, None] * G) * w[:, None]
        A = np.linalg.lstsq(Fw, Y, rcond=None)[0]; R = (Y - Fw @ A) / np.sqrt(len(x))
        b = cp.Variable(3); S = cp.Variable((2, 2), PSD=True)
        cons = [b[0] - 1 == S[0, 0], b[1] == 2 * S[0, 1], b[2] == S[1, 1]]
        cp.Problem(cp.Minimize(cp.sum_squares(R @ b)), cons).solve(solver="CLARABEL")
        bv = b.value; a = A @ bv; P = G @ bv; w = 1 / P
    # express P = 1 + (u0 + u1 x)^2 + (v x)^2 from the Gram matrix S = [[u0^2, u0 u1],[u0 u1, u1^2 + v^2]]
    s00, s01, s11 = max(bv[0] - 1, 0), bv[1] / 2, bv[2]
    u0 = np.sqrt(s00); u1 = s01 / u0 if u0 > 1e-12 else 0.0; v = np.sqrt(max(s11 - u1 ** 2, 0))
    return np.r_[a, u0, u1, v]

def descend_full(theta0, x, y, m):
    res = lambda th: (y - Xn(x, m) @ th[:m] / P_of(th[m:], x)) / np.sqrt(len(x))
    r = least_squares(res, theta0, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
    return r.x, E_full(r.x, x, y, m), r.nfev

def numerator_for(c, x, y, m):
    Fm = Xn(x, m) / P_of(c, x)[:, None]; return np.linalg.lstsq(Fm, y, rcond=None)[0]

def descend_reduced(c0, x, y, m):
    def res(c):
        a = numerator_for(c, x, y, m); return (y - Xn(x, m) @ a / P_of(c, x)) / np.sqrt(len(x))
    r = least_squares(res, c0, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
    a = numerator_for(r.x, x, y, m); th = np.r_[a, r.x]
    return th, E_full(th, x, y, m), r.nfev

cases = [("tanh(8x)", lambda x: np.tanh(8 * x), 4), ("1/(1+25x^2)", lambda x: 1 / (1 + 25 * x ** 2), 3)]
for name, Fun, m in cases:
    for B in (200, 1000):
        x = rng.uniform(-1, 1, B); y = Fun(x) + 0.02 * rng.standard_normal(B)
        out = {}
        th = surrogate(x, y, m, 0); out["S"] = E_full(th, x, y, m)
        th3 = surrogate(x, y, m, 3); out["S+3"] = E_full(th3, x, y, m)
        thd, Ed, nf = descend_full(th, x, y, m); out["S->D"] = Ed
        thv, Ev, nfv = descend_reduced(th[m:], x, y, m); out["S->V"] = Ev
        D = [descend_full(np.r_[rng.normal(0, 2, m), rng.normal(0, 3, 3)], x, y, m) for _ in range(40)]
        V = [descend_reduced(rng.normal(0, 3, 3), x, y, m) for _ in range(40)]
        best = min([out[k] for k in out] + [d[1] for d in D] + [v[1] for v in V])
        reach = lambda L: sum(abs(e - best) <= 1e-9 * best for _, e, _ in L)
        distinct = lambda L: len({round(e / best, 6) for _, e, _ in L})
        print(f"{name:12s} B={B:5d}  best record error {best:.6e}")
        for k in ("S", "S+3", "S->D", "S->V"):
            ev = {"S->D": f"   evaluations {nf}", "S->V": f"   evaluations {nfv}"}.get(k, "")
            print(f"   {k:5s} error {out[k]:.6e}   gap to best {(out[k] - best) / best:+.2e}" + ev)
        print(f"   D     reached the best from {reach(D)}/40 starts, {distinct(D)} distinct end values, median evaluations {np.median([d[2] for d in D]):.0f}")
        print(f"   V     reached the best from {reach(V)}/40 starts, {distinct(V)} distinct end values, median evaluations {np.median([v[2] for v in V]):.0f}")

# second test: higher degrees
def P4(c, x):
    L = np.zeros((3, 3)); L[np.tril_indices(3)] = c; mm = np.stack([np.ones_like(x), x, x ** 2]); return 1 + np.sum((L.T @ mm) ** 2, 0)
def E4(th, x, y, m): return 0.5 * np.mean((y - Xn(x, m) @ th[:m] / P4(th[m:], x)) ** 2)
def full4(th0, x, y, m):
    r = least_squares(lambda th: (y - Xn(x, m) @ th[:m] / P4(th[m:], x)) / np.sqrt(len(x)), th0, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=40000)
    return E4(r.x, x, y, m)
def num4(c, x, y, m): return np.linalg.lstsq(Xn(x, m) / P4(c, x)[:, None], y, rcond=None)[0]
def red4(c0, x, y, m):
    r = least_squares(lambda c: (y - Xn(x, m) @ num4(c, x, y, m) / P4(c, x)) / np.sqrt(len(x)), c0, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=40000)
    return E4(np.r_[num4(r.x, x, y, m), r.x], x, y, m)
rng2 = np.random.default_rng(11)
for name, Fun in (("tanh(20x)", lambda x: np.tanh(20 * x)), ("|x|", lambda x: np.abs(x))):
    m = 6; B = 1000; x = rng2.uniform(-1, 1, B); y = Fun(x) + 0.02 * rng2.standard_normal(B)
    D = [full4(np.r_[rng2.normal(0, 2, m), rng2.normal(0, 3, 6)], x, y, m) for _ in range(40)]
    V = [red4(rng2.normal(0, 3, 6), x, y, m) for _ in range(40)]
    best = min(D + V)
    for k, L in (("D", D), ("V", V)):
        print(f"{name:10s} numerator degree 5, denominator degree 4, B=1000, {k}: best {best:.4e}, reached by {sum(abs(e - best) <= 1e-6 * best for e in L)}/40, "
              f"{len({round(e / best, 4) for e in L})} distinct end values")

# third test: the rectifier
def surrogate4(x, y, m):
    """convex start with a denominator of degree 4: P - 1 = m^T S m, S >= 0 (3 x 3), rays + semi-definite programme"""
    Fm = Xn(x, m); G = np.stack([x ** k for k in range(5)], 1)
    A = np.linalg.lstsq(Fm, y[:, None] * G, rcond=None)[0]; R = (y[:, None] * G - Fm @ A) / np.sqrt(len(x))
    b = cp.Variable(5); S = cp.Variable((3, 3), PSD=True)
    cons = [b[0] - 1 == S[0, 0], b[1] == 2 * S[0, 1], b[2] == 2 * S[0, 2] + S[1, 1], b[3] == 2 * S[1, 2], b[4] == S[2, 2]]
    cp.Problem(cp.Minimize(cp.sum_squares(R @ b)), cons).solve(solver="CLARABEL")
    Sv = S.value; Lc = np.linalg.cholesky(Sv + 1e-12 * np.eye(3))
    return Lc[np.tril_indices(3)]
xt = np.linspace(-1, 1, 4001); relu = lambda x: np.maximum(0, x)
rng3 = np.random.default_rng(5)
for B in (200, 1000):
    x = rng3.uniform(-1, 1, B); y = relu(x) + 0.02 * rng3.standard_normal(B); m = 6
    polys = {}
    for d in (4, 8, 11, 12, 16):
        c = np.linalg.lstsq(np.polynomial.legendre.legvander(x, d), y, rcond=None)[0]
        polys[d] = np.mean((np.polynomial.legendre.legvander(xt, d) @ c - relu(xt)) ** 2)
    dbest = min(polys, key=polys.get)
    c0 = surrogate4(x, y, m)
    r = least_squares(lambda c: (y - Xn(x, m) @ num4(c, x, y, m) / P4(c, x)) / np.sqrt(len(x)), c0, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=40000)
    a = num4(r.x, x, y, m); test = np.mean((Xn(xt, m) @ a / P4(r.x, xt) - relu(xt)) ** 2); Erec = E4(np.r_[a, r.x], x, y, m)
    V = [red4(rng3.normal(0, 3, 6), x, y, m) for _ in range(40)]
    best = min(V + [Erec])
    print(f"rectifier B={B:5d}: best polynomial degree {dbest}, error on new contexts {polys[dbest]:.2e} (degree 11, 12 coefficients: {polys[11]:.2e});"
          f"  ratio of degrees 5 and 4 (12 coefficients), convex start then descent: {test:.2e}, {r.nfev} evaluations, record error at the best {abs(Erec - best) / best:.1e} relative;"
          f"  random starts reaching the same record error: {sum(abs(e - best) <= 1e-6 * best for e in V)}/40")
