"""Can the game leave the grid of the pixels? (user, 2026-12-10, 10:20). The examples of polynomial_concepts.md, section 8d.
1. A representation of x and p in which both are simple: the basis of the harmonic oscillator. What is exact and where the cut shows.
2. The turn in that basis against the turn on pixels.
3. The data as a table of moments <z| x^a p^b |z'>, with the same index as the table of a concept.
4. The first step of the game on the correlations between pairs of records.
Convention: p = d/dx, [p, x] = 1; a table {(a, b): c} is the sum of c x^a p^b with x to the left.
"""
import os
import numpy as np, sympy as sp
from math import comb, factorial, pi, sqrt
from numpy.polynomial.hermite import hermval
from scipy.linalg import expm
from scipy import ndimage

out = []
def P(s=""): print(s); out.append(s)
rng = np.random.default_rng(5)

def mul(A, B):
    """Product of two tables. Rule: p^b x^c = sum_k C(b,k) c!/(c-k)! x^(c-k) p^(b-k)."""
    C = {}
    for (a, b), u in A.items():
        for (c, d), v in B.items():
            for k in range(min(b, c) + 1):
                key = (a + c - k, b + d - k); C[key] = C.get(key, 0) + u * v * comb(b, k) * factorial(c) / factorial(c - k)
    return {k: v for k, v in C.items() if abs(v) > 1e-12}

# ---------------------------------------------------------------- 1. the basis of the oscillator
def ladder(N):
    a = np.diag(np.sqrt(np.arange(1, N)), 1)            # a |n> = sqrt(n) |n-1>, with a = (x + d/dx) / sqrt(2)
    return (a + a.T) / sqrt(2), (a - a.T) / sqrt(2)      # x, and p = d/dx
N = 10; X, Pm = ladder(N)
mp = np.linalg.matrix_power
band = lambda A: int(max(abs(i - j) for i in range(N) for j in range(N) if abs(A[i, j]) > 1e-12))
P("1. THE BASIS OF THE HARMONIC OSCILLATOR, %d functions" % N)
P("   x and p connect a coefficient to its two neighbours: band of x = %d, of p = %d, of x^2 p^2 = %d, of x p^3 = %d (a concept of degree d has a band d)"
  % (band(X), band(Pm), band(mp(X, 2) @ mp(Pm, 2)), band(X @ mp(Pm, 3))))
c = Pm @ X - X @ Pm
P("   [p, x] on the diagonal: %s : one everywhere but in the last place, where the cut shows (the trace of a commutator is zero)" % np.round(np.diag(c), 6).tolist())
lhs = mp(Pm, 2) @ mp(X, 2) - mp(X, 2) @ mp(Pm, 2); rhs = 4 * X @ Pm + 2 * np.eye(N); d = np.abs(lhs - rhs)
P("   [p^2, x^2] - (4xp + 2): largest entry in the first %d rows and columns %.1e ; in the last two %.2f" % (N - 2, d[:N - 2, :N - 2].max(), d.max()))

# ---------------------------------------------------------------- 2. the turn
P("2. THE TURN, J = x p_y - y p_x")
D = 10; N = D + 1; X, Pm = ladder(N); J = np.kron(X, Pm) - np.kron(Pm, X)
phi = lambda n, x: hermval(x, np.eye(N)[n]) * np.exp(-x**2 / 2) / sqrt(2.0**n * factorial(n) * sqrt(pi))
cf = np.zeros((N, N))
for i in range(N):
    for j in range(N - i): cf[i, j] = rng.normal() / (1 + i + j)
xs = np.linspace(-11, 11, 441); h = xs[1] - xs[0]; Phi = np.array([phi(n, xs) for n in range(N)])
def picture(cf, Xg, Yg):
    A = np.array([phi(n, Xg) for n in range(N)]); B = np.array([phi(n, Yg) for n in range(N)]); return np.einsum("ab,aij,bij->ij", cf, A, B)
th = np.deg2rad(10.0); Xg, Yg = np.meshgrid(xs, xs, indexing="ij")
turned = picture(cf, Xg * np.cos(th) - Yg * np.sin(th), Xg * np.sin(th) + Yg * np.cos(th))       # e^{theta J} f = f(x cos - y sin, x sin + y cos)
c_direct = np.einsum("ai,bj,ij->ab", Phi, Phi, turned) * h * h
U = expm(th * J); c_alg = (U @ cf.ravel()).reshape(N, N)
P("   a picture of %d coefficients (degree up to %d), turned by 10 degrees: the coefficients from the turned picture and from e^{theta J} on the coefficients differ by %.1e"
  % (int((np.abs(cf) > 0).sum()), D, np.abs(c_direct - c_alg).max()))
P("   in the basis: | U^T U - 1 | = %.1e ; there and back, relative change %.1e ; the degree of each term is kept (largest coefficient above degree %d: %.1e)"
  % (np.abs(U.T @ U - np.eye(N * N)).max(), np.linalg.norm(expm(-th * J) @ U @ cf.ravel() - cf.ravel()) / np.linalg.norm(cf),
     D, max(abs(c_alg[i, j]) for i in range(N) for j in range(N) if i + j > D)))
px = np.linspace(-8, 8, 64); Xp, Yp = np.meshgrid(px, px, indexing="ij"); img = picture(cf, Xp, Yp)
for order in (1, 3):
    t1 = ndimage.rotate(img, 10.0, reshape=False, order=order); t2 = ndimage.rotate(t1, -10.0, reshape=False, order=order)
    P("   the same picture on 64 x 64 pixels, interpolation of order %d: norm after the turn %.4f of the norm before ; there and back, relative change %.4f"
      % (order, np.linalg.norm(t1) / np.linalg.norm(img), np.linalg.norm(t2 - img) / np.linalg.norm(img)))

# ---------------------------------------------------------------- 3. the data as a table of moments
P("3. THE DATA AS A TABLE: M[a, b] = <z| x^a p^b |z'> = integral of z(x) x^a (d/dx)^b z'(x)")
x = sp.symbols("x"); grid = np.linspace(-15, 15, 12001); hg = grid[1] - grid[0]
integ = lambda expr: float(np.sum(sp.lambdify(x, expr, "numpy")(grid) * np.ones_like(grid)) * hg)
def records(w):
    z = sp.exp(-(x - sp.Rational(3, 10))**2 / (2 * w**2)) + sp.Rational(3, 5) * sp.exp(-(x + sp.Rational(11, 10))**2 / (2 * (sp.Rational(4, 5) * w)**2))
    z2 = sp.Rational(4, 5) * sp.exp(-(x - sp.Rational(1, 2))**2 / (2 * (sp.Rational(6, 5) * w)**2)) - sp.Rational(3, 10) * sp.exp(-(x + sp.Rational(7, 10))**2 / (2 * w**2))
    return z, z2
def table(z, z2, amax, bmax):
    return {(a, b): integ(z * x**a * sp.diff(z2, x, b)) for a in range(amax + 1) for b in range(bmax + 1)}
contract = lambda Q, M: sum(v * M[k] for k, v in Q.items())
act = lambda Q, g: sum(v * x**a * sp.diff(g, x, b) for (a, b), v in Q.items())
z, z2 = records(sp.Integer(1)); M = table(z, z2, 4, 6)
Q1 = {(1, 1): 1.0, (0, 2): 0.3, (0, 0): 0.5}; Q2 = {(2, 0): 0.2, (0, 1): 1.0}
P("   a concept on the data is the contraction of two tables: <z|Q|z'> = %.10f from the tables, %.10f from the functions" % (contract(Q1, M), integ(z * act(Q1, z2))))
P("   two concepts in a row, with the one rule of the product: <z|Q Q'|z'> = %.10f from the tables, %.10f from the functions ; three: %.10f against %.10f"
  % (contract(mul(Q1, Q2), M), integ(z * act(Q1, act(Q2, z2))), contract(mul(Q1, mul(Q2, Q1)), table(z, z2, 6, 8)), integ(z * act(Q1, act(Q2, act(Q1, z2))))))
P("   a shift that is not small needs the whole series: <z| e^{sp} |z'> = sum of s^b / b! M[0, b], kept up to b = 12")
for w in (sp.Integer(1), sp.Rational(3, 10)):
    z, z2 = records(w); M0 = [integ(z * sp.diff(z2, x, b)) for b in range(13)]; row = []
    for s in (0.1, 0.3, 1.0):
        exact = integ(z * z2.subs(x, x + s)); ser = sum(s**b / factorial(b) * M0[b] for b in range(13)); row.append("s = %.1f: %.1e" % (s, abs(ser - exact) / abs(exact)))
    P("     finest detail of the records %.1f: relative error  %s" % (float(w), " ; ".join(row)))
P("   the first order: a record and the same record shifted by s0; the shift from three moments, s = -M[0,1] / M[0,2]")
for w, s0 in [(sp.Integer(1), 0.05), (sp.Integer(1), 0.2), (sp.Integer(1), 1.0), (sp.Rational(3, 10), 0.2)]:
    z, _ = records(w); zs = z.subs(x, x - s0); M01 = integ(z * sp.diff(zs, x)); M02 = integ(z * sp.diff(zs, x, 2))
    P("     detail %.1f, s0 = %.2f: found %.4f" % (float(w), s0, -M01 / M02))

# ---------------------------------------------------------------- 4. the first step on pairs of records
P("4. THE FIRST STEP ON PAIRS OF RECORDS: a ring of 64, 5 records, shifts, Gaussian background")
L, T, sig = 64, 5, 0.3; scene = np.convolve(rng.normal(size=L), np.ones(5) / 5, mode="same")
zs = np.array([np.roll(scene, int(rng.integers(-6, 7))) + sig * rng.normal(size=L) for _ in range(T)])
q = rng.random((T, L)); q /= q.sum(1, keepdims=True)                                   # any posteriors over the shift
zbar = np.mean([sum(q[t, s] * np.roll(zs[t], -s) for s in range(L)) for t in range(T)], axis=0)   # the closure for the held record
direct = np.array([[-np.sum((zs[t] - np.roll(zbar, s))**2) / (2 * sig**2) for s in range(L)] for t in range(T)])
K = np.array([[[zs[t] @ np.roll(zs[u], d) for d in range(L)] for u in range(T)] for t in range(T)])   # K[t, u, d] = <z_t | shift by d | z_u>: computed once
idx = (np.arange(L)[:, None] - np.arange(L)[None, :]) % L
cross = np.array([[np.mean([q[u] @ K[t, u, idx[s]] for u in range(T)]) for s in range(L)] for t in range(T)])
nbar = np.mean([[q[u] @ K[u, v][idx] @ q[v] for v in range(T)] for u in range(T)])
viaK = -(np.array([K[t, t, 0] for t in range(T)])[:, None] + nbar) / (2 * sig**2) + cross / sig**2
P("   the potential of every record at every shift, from the pixels and from the %d correlations of pairs alone: largest difference %.1e (values of order %.0f)"
  % (T * T, np.abs(direct - viaK).max(), np.abs(direct).mean()))
P("   the pixels are used once, for the correlations; the held record is never formed.")

here = os.path.dirname(os.path.abspath(__file__))
open(os.path.join(here, "check_record_as_table_results.txt"), "w").write("\n".join(out) + "\n")
