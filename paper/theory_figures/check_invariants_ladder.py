"""Checks for the SI, the algebra of the concepts, the invariants along the ladder (a copy of docs/theory/check_casimir_as_pheromone.py of the code repository): the Casimir of an algebra
as what is felt and kept; the next letter as the one that keeps it (the centralizer); the harmonic oscillator as the Casimir
of the translations with its value. Vector fields of the plane as in the code, x p_y - y p_x etc.; sympy.
"""
import sympy as sp

x, y, t, w, k = sp.symbols('x y t omega k', real=True)


def field(a, b):
    return lambda f: sp.expand(a * sp.diff(f, x) + b * sp.diff(f, y))


def commutator(Q, R):
    return lambda f: sp.expand(Q(R(f)) - R(Q(f)))


g = sp.Function('g')(x, y)
Px, Py = field(1, 0), field(0, 1)
J = field(-y, x)                 # the turn
D = field(x, y)                  # the dilation
S1, S2 = field(y, x), field(x, -y)   # the two shears (traceless symmetric parts)
affine = {"p_x": Px, "p_y": Py, "J": J, "D": D, "S1 = x p_y + y p_x": S1, "S2 = x p_x - y p_y": S2}
Lap = lambda f: sp.expand(sp.diff(f, x, 2) + sp.diff(f, y, 2))

print("1. The Casimir of the shifts that the turn keeps.")
print("   With the shifts alone every polynomial in p_x, p_y commutes with both letters (an abelian algebra): p_x^2, p_x p_y, p_y^2 are all invariant.")
quad = {"p_x^2": lambda f: sp.diff(f, x, 2), "p_x p_y": lambda f: sp.diff(f, x, y), "p_y^2": lambda f: sp.diff(f, y, 2), "p_x^2 + p_y^2": Lap}
for name, C in quad.items():
    print("   [%s, J] g = 0: %s" % (name, sp.simplify(commutator(C, J)(g)) == 0))
print("   -> adding the turn, only the Laplacian survives: it is the Casimir of the motions of the plane, p_x^2 + p_y^2.")

print("2. The next letter is one that keeps the Casimir: the centralizer of the Laplacian in the affine motions of the plane.")
for name, Q in affine.items():
    c = sp.simplify(commutator(Lap, Q)(g))
    print("   [Laplacian, %s] g = %s" % (name, c))
print("   -> commute: p_x, p_y, J (the turn is the only letter left that keeps it); the dilation rescales it ([Lap, D] = 2 Lap: the Casimir")
print("      demoted to an amount); the shears break it. After the shifts, the turn is the unique next game that keeps the Casimir.")

print("3. The harmonic oscillator is the Casimir of the translations with its value.")
F = sp.Function('F')(t)
print("   on the line, the shifts of time, generator p = d/dt: the Casimir p^2 at the value -omega^2 is the oscillator,")
sol = sp.dsolve(sp.Eq(sp.diff(F, t, 2) + w**2 * F, 0), F)
print("   solutions of (p^2 + omega^2) F = 0:", sol.rhs)
h = sp.cos(k * x) * sp.cos(k * y)
print("   on the plane, the Casimir p_x^2 + p_y^2 at the value -k^2 is the Helmholtz equation of waves: (Lap + 2 k^2) cos(kx)cos(ky) =",
      sp.simplify(Lap(h) + 2 * k**2 * h), " (two plane waves of wavenumber k along x and y)")

print("4. The Heisenberg algebra [1, x, p] on the line has no Casimir but its centre: p^2 + x^2 is not one.")
X1 = lambda f: sp.expand(x * f)
P1 = lambda f: sp.diff(f, x)
H = lambda f: sp.expand(sp.diff(f, x, 2) + x**2 * f)
g1 = sp.Function('g')(x)
print("   [p, x] g = g:", sp.simplify(commutator(P1, X1)(g1) - g1) == 0)
print("   [p^2 + x^2, x] g =", sp.simplify(commutator(H, X1)(g1)), "  (not zero: 2 p g)")
print("   [p^2 + x^2, p] g =", sp.simplify(commutator(H, P1)(g1)), "  (not zero: -2 x g)")
print("   -> the oscillator p^2 + x^2 is the invariant of the shifts of time (its own flow conserves it), not of the Heisenberg letters.")

print("5. The invariants that remain along the ladder, among the polynomials of degree <= 2 in p with constant coefficients.")
basis = [lambda f: f, lambda f: sp.diff(f, x), lambda f: sp.diff(f, y), lambda f: sp.diff(f, x, 2), lambda f: sp.diff(f, x, y), lambda f: sp.diff(f, y, 2)]
names = ["1", "p_x", "p_y", "p_x^2", "p_x p_y", "p_y^2"]
cs = sp.symbols('c0:6')
for rung, letters in (("shifts", [Px, Py]), ("+ turn", [Px, Py, J]), ("+ dilation", [Px, Py, J, D]), ("affine", [Px, Py, J, D, S1, S2])):
    C = lambda f, cs=cs: sum(c * b(f) for c, b in zip(cs, basis))
    eqs = []
    poly = x**3 * y + 2 * x**2 - y**3 + x * y + 5   # a generic test function: the commutator must vanish on it identically
    for Q in letters:
        expr = sp.expand(commutator(C, Q)(poly))
        eqs += sp.Poly(expr, x, y).coeffs()
    A = sp.Matrix([sp.sympify(e) for e in eqs]).jacobian(cs) if eqs else sp.zeros(1, 6)
    null = A.nullspace()
    span = ["(" + " + ".join("%s %s" % (v[i], names[i]) for i in range(6) if v[i] != 0) + ")" for v in null]
    print("   %-11s invariants: %d, spanned by %s" % (rung, len(null), ", ".join(span)))
print("   -> 6 (all), then 2 (1 and the Laplacian), then 1 (the constant): the Laplacian is what the turn keeps and the dilation demotes.")
