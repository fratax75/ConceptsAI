"""Checks for docs/theory/generators_and_laws.md: the three objects behind one concept.

A concept of the plane, the turn, written three ways:
  Q_mat  the matrix on points,            R = [[0,-1],[1,0]],  e^{sR} turns a point by s;
  Q_op   the vector field on functions,   (Rx).grad = x d/dy - y d/dx  (the Concept of the code);
  Q_poly the polynomial in the generator, m(Q) = Q^2 + 1, the minimal polynomial of R.
Every statement of the note that carries a number is checked here with sympy.
"""
import sympy as sp

x, y, s, w = sp.symbols('x y s omega', real=True)
R = sp.Matrix([[0, -1], [1, 0]])
X = sp.Matrix([x, y])


def vector_field(A):
    """Q_op of a matrix A: f -> (A x) . grad f."""
    v = A * X
    return lambda f: sp.expand(v[0] * sp.diff(f, x) + v[1] * sp.diff(f, y))


def exp_op(A, f, n=12):
    """e^{s Q_op} f as the series sum s^k Q_op^k f / k!, to order n."""
    Q = vector_field(A)
    out, term = 0, f
    for k in range(n + 1):
        out += s**k / sp.factorial(k) * term
        term = Q(term)
    return sp.expand(out)


print("1. e^{s Q_op} f(x) = f(e^{sR} x): the pullback.")
f = x**3 - 2 * x * y + y**2
lhs = exp_op(R, f)
pulled = f.subs({x: sp.cos(s) * x - sp.sin(s) * y, y: sp.sin(s) * x + sp.cos(s) * y}, simultaneous=True)
diff = sp.series(sp.expand(lhs - pulled), s, 0, 12).removeO()
print("   difference up to s^11:", sp.simplify(diff))

print("2. The map A -> Q_op reverses the commutator: [Q_op^A, Q_op^B] = -Q_op^{[A,B]}.")
A = sp.Matrix([[0, 1], [0, 0]]); B = sp.Matrix([[0, 0], [1, 0]])
QA, QB = vector_field(A), vector_field(B)
comm = sp.expand(QA(QB(f)) - QB(QA(f)))
QC = vector_field(A * B - B * A)
print("   [Q^A,Q^B]f + Q^{[A,B]}f =", sp.simplify(comm + QC(f)), " (so the sign flips; with f(e^{-sA}x) it does not)")

print("3. The law of the turn: m(Q_op) = Q_op^2 + 1 annihilates x and y, and on polynomials its kernel is the sector of angular frequency one.")
Q = vector_field(R)
print("   (Q^2+1) x =", sp.simplify(Q(Q(x)) + x), ",  (Q^2+1) y =", sp.simplify(Q(Q(y)) + y))
for d in (1, 3, 5, 7):
    monos = [x**a * y**b for a in range(d + 1) for b in range(d + 1 - a)]
    coeffs = sp.symbols('c0:%d' % len(monos))
    g = sum(c * m for c, m in zip(coeffs, monos))
    eqs = sp.Poly(Q(Q(g)) + g, x, y).coeffs()
    sol = sp.linsolve(eqs, coeffs)
    free = len(coeffs) - sp.Matrix([sp.sympify(e) for e in eqs]).jacobian(coeffs).rank()
    print("   degree <= %d: kernel of dimension %d, expected 2*floor((d+1)/2) = %d" % (d, free, 2 * ((d + 1) // 2)))
print("   the kernel for degree <= 3: span of x, y, (x^2+y^2) x, (x^2+y^2) y; check (Q^2+1)[(x^2+y^2)x] =",
      sp.simplify(Q(Q((x**2 + y**2) * x)) + (x**2 + y**2) * x))

print("4. The sine of Eq. (6): generator p, law p^2 + w^2, implementation on (F, F'), its minimal polynomial and the orbit.")
M = sp.Matrix([[0, 1], [-w**2, 0]])
lam = sp.symbols('lambda')
print("   minimal polynomial of the implementation:", sp.factor(M.charpoly(lam).as_expr()))
E = sp.simplify((s * M).exp())
print("   e^{sM} =", E.tolist())
c0, c1 = sp.cos(w * s), sp.sin(w * s) / w
print("   e^{sM} = c0(s) 1 + c1(s) M with c0 = cos(ws), c1 = sin(ws)/w:", sp.simplify(E - (c0 * sp.eye(2) + c1 * M)) == sp.zeros(2))
print("   m(d/ds) c_k = 0:", sp.simplify(sp.diff(c0, s, 2) + w**2 * c0), sp.simplify(sp.diff(c1, s, 2) + w**2 * c1),
      "; c0(0), c0'(0), c1(0), c1'(0) =", c0.subs(s, 0), sp.diff(c0, s).subs(s, 0), c1.subs(s, 0), sp.diff(c1, s).subs(s, 0))

print("5. Memory: a generic N x N implementation keeps N^2 numbers, its minimal polynomial N, its vector field on the plane 2 coefficients.")
import numpy as np
rng = np.random.default_rng(0)
for N in (2, 4, 8):
    A = rng.standard_normal((N, N))
    ev = np.linalg.eigvals(A)
    print("   N = %d: matrix %d numbers, roots of the law %d (distinct: %s)" % (N, N * N, N, len(set(np.round(ev, 8))) == N))

print("6. The exponential of a law is not a motion: e^{s(Q^2+1)} on x^2 (angular frequencies 0 and 2) is a gain, not a point transformation.")
L = lambda g: sp.expand(Q(Q(g)) + g)
out, term = 0, x**2
for k in range(8):
    out += s**k / sp.factorial(k) * term
    term = L(term)
print("   e^{s(Q^2+1)} x^2 =", sp.simplify(sp.series(out, s, 0, 4).removeO()), "  (x^2 = (r^2 + r^2 cos 2t)/2: the two sectors scaled by e^{s} and e^{-3s})")
