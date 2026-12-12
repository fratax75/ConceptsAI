"""Is a polynomial in x and p enough for a concept? The examples of polynomial_concepts.md, each checked.
Convention: p = d/dx, so that [p, x] = 1. An operator is kept as a table {(a, b): c} meaning the sum of c x^a p^b, x to the left.
"""
import numpy as np, sympy as sp, itertools
from math import comb, factorial
out = []
def P(s): print(s); out.append(s)
rng = np.random.default_rng(1)

# ------------------------------------------------------------------ the algebra of x and p on tables (a prototype of the class Concept)
def mul(A, B):
    """Product of two tables. Rule: p^b x^c = sum_k C(b,k) c!/(c-k)! x^(c-k) p^(b-k)."""
    C = {}
    for (a, b), u in A.items():
        for (c, d), v in B.items():
            for k in range(min(b, c) + 1):
                key = (a + c - k, b + d - k); C[key] = C.get(key, 0) + u * v * comb(b, k) * factorial(c) // factorial(c - k)
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
def add(A, B, s=1):
    C = dict(A)
    for k, v in B.items(): C[k] = C.get(k, 0) + s * v
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
com = lambda A, B: add(mul(A, B), mul(B, A), -1)
show = lambda A: " + ".join("%s x^%d p^%d" % (sp.nsimplify(v), a, b) for (a, b), v in sorted(A.items())) or "0"
X, Pp, ONE = {(1, 0): 1}, {(0, 1): 1}, {(0, 0): 1}
P("0. the table algebra: [p, x] = %s ; [p^2, x^2] = %s ; [p^3, x^3] = %s" % (show(com(Pp, X)), show(com({(0, 2): 1}, {(2, 0): 1})), show(com({(0, 3): 1}, {(3, 0): 1}))))
f = sp.Function("f"); x = sp.symbols("x")
act = lambda A, g: sum(v * x**a * sp.diff(g, x, b) for (a, b), v in A.items())
lhs = sp.diff(x**3 * f(x), x, 3) - x**3 * sp.diff(f(x), x, 3)
P("   the same on a function: [p^3, x^3] f - (table) f = %s" % sp.simplify(lhs - act(com({(0, 3): 1}, {(3, 0): 1}), f(x))))

# ------------------------------------------------------------------ 1. completeness: the coordinate and the shift generate every matrix
N = 5; w = np.exp(2j * np.pi / N); Z = np.diag(w ** np.arange(N)); T = np.roll(np.eye(N), 1, axis=0); Xd = np.diag(np.arange(N).astype(float))
r1 = np.linalg.matrix_rank(np.array([(np.linalg.matrix_power(Z, a) @ np.linalg.matrix_power(T, b)).ravel() for a in range(N) for b in range(N)]))
r2 = np.linalg.matrix_rank(np.array([(np.linalg.matrix_power(Xd, a) @ np.linalg.matrix_power(T, b)).ravel() for a in range(N) for b in range(N)]))
P("1. N = %d points: the %d products clock^a shift^b have rank %d ; the products x^a shift^b have rank %d : every %d x %d matrix is a polynomial in them" % (N, N * N, r1, r2, N, N))

# ------------------------------------------------------------------ 2. one concept: the minimal polynomial
om, h = 1.3, 0.2
R1 = np.array([[0, 1], [-om**2, 0]]); A = np.array([[1, 0], [np.cos(om * h), np.sin(om * h) / om]]); R2 = A @ R1 @ np.linalg.inv(A)
P("2. the sine, omega = %.1f. On (F, F'): R = %s, polynomial lambda^2 + %.4f lambda + %.4f" % (om, np.round(R1, 3).tolist(), -np.trace(R1), np.linalg.det(R1)))
P("   on two values a step %.1f apart: R = %s, polynomial lambda^2 + %.4f lambda + %.4f : the same, omega^2 = %.4f" % (h, np.round(R2, 3).tolist(), -np.trace(R2), np.linalg.det(R2), om**2))
F = lambda s: 2 * np.cos(om * s) + 0.5 * np.sin(om * s); c = (F(0.7) + F(0.7 + 2 * h)) / (2 * F(0.7 + h))
P("   Prony: three values %.5f, %.5f, %.5f a step apart give cos(omega h) = %.6f, omega = %.6f" % (F(0.7), F(0.7 + h), F(0.7 + 2 * h), c, np.arccos(c) / h))
for name, R in [("turn", [[0, -1], [1, 0]]), ("squeeze", [[0, 1], [1, 0]]), ("shear", [[0, 1], [0, 0]]), ("selection", [[1, 0], [0, 0]])]:
    R = np.array(R, float); B = rng.normal(size=(2, 2)); Rb = B @ R @ np.linalg.inv(B)
    P("   %-9s roots %s ; in another basis %s" % (name, np.round(np.linalg.eigvals(R), 6).tolist(), np.round(np.sort_complex(np.linalg.eigvals(Rb)), 6).tolist()))

# ------------------------------------------------------------------ 3. several concepts: commutators and invariants
y = sp.symbols("y"); g = sp.Function("g")(x, y)
Px = lambda u: sp.diff(u, x); Py = lambda u: sp.diff(u, y); J = lambda u: x * sp.diff(u, y) - y * sp.diff(u, x); Lap = lambda u: sp.diff(u, x, 2) + sp.diff(u, y, 2)
P("3. the plane: [J, p_x] + p_y = %s ; [J, p_y] - p_x = %s ; [p_x^2 + p_y^2, J] = %s" % (sp.simplify(J(Px(g)) - Px(J(g)) + Py(g)), sp.simplify(J(Py(g)) - Py(J(g)) - Px(g)), sp.simplify(Lap(J(g)) - J(Lap(g)))))
lam = np.zeros((8, 3, 3), complex)
lam[0][0, 1] = lam[0][1, 0] = 1; lam[1][0, 1] = -1j; lam[1][1, 0] = 1j; lam[2][0, 0] = 1; lam[2][1, 1] = -1; lam[3][0, 2] = lam[3][2, 0] = 1
lam[4][0, 2] = -1j; lam[4][2, 0] = 1j; lam[5][1, 2] = lam[5][2, 1] = 1; lam[6][1, 2] = -1j; lam[6][2, 1] = 1j; lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
dabc = np.real(np.einsum("aij,bjk,cki->abc", lam, lam, lam) + np.einsum("bij,ajk,cki->abc", lam, lam, lam)) / 4
for name, Tg in [("3", lam / 2), ("3bar", -np.conj(lam) / 2)]:
    C2 = sum(Tg[a] @ Tg[a] for a in range(8)); C3 = np.einsum("abc,aij,bjk,ckl->il", dabc, Tg, Tg, Tg)
    P("   su(3), representation %-4s: invariant of degree two = %.4f ; of degree three = %+.4f" % (name, C2[0, 0].real, C3[0, 0].real))

# ------------------------------------------------------------------ 4. which variables: a concept is a shift in its own coordinate
r, th, a = sp.symbols("r theta a", positive=True); G = x**3 * y + sp.exp(x) * y
pol = {x: r * sp.cos(th), y: r * sp.sin(th)}
P("4. in polar coordinates: (x p_y - y p_x) g - d g / d theta = %s ; (x p_x + y p_y) g - r d g / d r = %s" % (
    sp.simplify(J(G).subs(pol) - sp.diff(G.subs(pol), th)), sp.simplify((x * sp.diff(G, x) + y * sp.diff(G, y)).subs(pol) - r * sp.diff(G.subs(pol), r))))
Fl = sp.sin(x / (1 - a * x)); P("   Q = x^2 p: with F = f(x / (1 - a x)), dF/da - x^2 dF/dx = %s : the concept is the shift of s = -1/x" % sp.simplify(sp.diff(Fl, a) - x**2 * sp.diff(Fl, x)))

# ------------------------------------------------------------------ 5. degree: what closes
quad = {"1": ONE, "x": X, "p": Pp, "x^2": {(2, 0): 1}, "xp": {(1, 1): 1}, "p^2": {(0, 2): 1}}
deg = lambda A: max((a + b for (a, b) in A), default=0)
P("5. degree two closes: largest degree among the commutators of 1, x, p, x^2, xp, p^2 = %d ; [p^2, x^2] = %s ; [p^2, xp] = %s ; [x^2, xp] = %s" % (
    max(deg(com(A, B)) for A in quad.values() for B in quad.values()), show(com(quad["p^2"], quad["x^2"])), show(com(quad["p^2"], quad["xp"])), show(com(quad["x^2"], quad["xp"]))))
P2, X3 = {(0, 2): 1}, {(3, 0): 1}; c1 = com(P2, X3); c2 = com(X3, c1); c3 = com(P2, c2); c4 = com(X3, c3)
P("   degree three does not: [p^2, x^3] = %s ; [x^3, [p^2, x^3]] = %s ; degrees of the chain that alternates p^2 and x^3: %s" % (show(c1), show(c2), [deg(c1), deg(c2), deg(c3), deg(c4)]))

# ------------------------------------------------------------------ 6. the step of the walk: p^2, or a function of p that is not a polynomial
k = np.linspace(-40, 40, 40001); xs = np.linspace(-8, 8, 801); dk = k[1] - k[0]
kern = lambda logf: np.array([(np.exp(logf) * np.cos(k * xv)).sum() * dk / (2 * np.pi) for xv in xs])
g2 = kern(-k**2); g4 = kern(-k**2 - 0.5 * k**4); gj = kern(2.0 * (np.cos(k) - 1) - 0.05 * k**2)
P("6. the step exp(K(p)) as a density in the displacement: K = p^2: smallest value %.1e (a Gaussian) ; K = p^2 - 0.5 p^4: smallest value %.4f against a largest of %.4f : not a density" % (g2.min(), g4.min(), g4.max()))
P("   K = 2 (cosh p - 1) + 0.05 p^2 (jumps of one unit at rate 2, a little diffusion): smallest value %.1e : a density, and K is not a polynomial" % gj.min())

# ------------------------------------------------------------------ 7. several matrices: what a common change of basis keeps; the size of the algebra
A2, B2 = rng.normal(size=(2, 2)), rng.normal(size=(2, 2)); S = rng.normal(size=(2, 2)); A3, B3 = S @ A2 @ np.linalg.inv(S), S @ B2 @ np.linalg.inv(S)
tr = np.trace; det = lambda M: (tr(M) ** 2 - tr(M @ M)) / 2
P("7. two 2 x 2 matrices: tr(ABAB) = %.6f ; from the five traces of A, B, A^2, B^2, AB: %.6f ; after a common change of basis %.6f" % (tr(A2 @ B2 @ A2 @ B2), tr(A2 @ B2) ** 2 - 2 * det(A2) * det(B2), tr(A3 @ B3 @ A3 @ B3)))
def lie_dimension(gens, depth, as_vector):
    """Dimension of the span of the generators and their nested commutators up to a depth."""
    basis = list(gens); dims = []
    for _ in range(depth):
        new = [c for A in basis for B in gens for c in [com(A, B) if isinstance(A, dict) else A @ B - B @ A]]
        basis = basis + new; M = np.array([as_vector(A) for A in basis], float); rk = np.linalg.matrix_rank(M, tol=1e-8)
        U, sv, Vt = np.linalg.svd(M, full_matrices=False); keep = Vt[:rk]
        basis = [from_vec(v) for v in keep] if isinstance(gens[0], dict) else [v.reshape(gens[0].shape) for v in keep]; dims.append(int(rk))
    return dims
D_MAX = 22; idx = {(a, b): i for i, (a, b) in enumerate((a, b) for a in range(D_MAX) for b in range(D_MAX))}
def vec(A):
    v = np.zeros(len(idx))
    for kk, val in A.items(): v[idx[kk]] = float(val)
    return v
def from_vec(v): return {kk: float(v[i]) for kk, i in idx.items() if abs(v[i]) > 1e-9}
words = lambda extra: [add(add({(0, 2): 0.02}, {(2, 0): -0.45}), add({(1, 0): u}, extra)) for u in (-1.0, 0.2, 1.3)]
P("   algebra generated by three words X_w = D p^2 - c s^2 / 2 + u_w s (D = 0.02, c = 0.9): dimension after 1 to 5 rounds of commutators: %s" % lie_dimension(words({}), 5, vec))
P("   the same with a cubic term - s^3 / 10 in the potential: %s (it does not stop)" % lie_dimension(words({(3, 0): -0.1}), 5, vec))
M6 = [rng.normal(size=(6, 6)) for _ in range(2)]
P("   two random 6 x 6 matrices: %s (the whole space of 6 x 6 matrices has 36)" % lie_dimension(M6, 7, lambda A: A.ravel()))
open("check_polynomial_concepts_results.txt", "w").write("\n".join(out) + "\n")
