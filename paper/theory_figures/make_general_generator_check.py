"""
The general generator on a line (Section 5.3): symbolic checks of the operator -L = -(Q^2 + 2 Q^T Q) of the equation of the footprints, white background, for
  Q = A + S,  A = -1/2 (v d + d v)  (transport by a velocity field v(p): v = 1 a shift, v = p - p0 a dilation),  S = eta (a + d nu d)  (a gain a(p) and a smoothing nu(p)),
the two parts antisymmetric and symmetric in the white metric. Checks: (1) the transport in its own coordinate: with xi = int dp / v and the half-density g = v^(1/2) f, A = -v^(-1/2) d_xi v^(1/2),
so A^2 f = v^(-1/2) d_xi^2 (v^(1/2) f); (2) the first order in eta for v = 1: -L = d^2 + eta [2 nu d^3 + nu' d^2 + (2a - nu'') d - a']; (3) the gauge u = e^G w with G' = a - nu''/2 removes the
first derivative at first order and leaves -L = d^2 + 2 nu d^3 + nu' d^2 + V, V = -2a' + nu'''/2; (4) the coefficient of d^4 at second order, -3 nu^2.
Usage: python3 make_general_generator_check.py
"""
import sympy as sp
p, eta = sp.symbols('p eta'); f = sp.Function('f')(p); v = sp.Function('v')(p); a = sp.Function('a')(p); nu = sp.Function('nu')(p)
d = lambda g: sp.diff(g, p); out = []
A = lambda g: -sp.Rational(1, 2) * (v * d(g) + d(v * g)); S = lambda g: eta * (a * g + d(nu * d(g)))
Q = lambda g: A(g) + S(g); QT = lambda g: -A(g) + S(g)
mL = sp.expand(-(Q(Q(f)) + 2 * QT(Q(f))))
# (1) transport in its own coordinate
dxi = lambda g: v * d(g); half = sp.sqrt(v)
lhs = sp.expand(A(A(f))); rhs = sp.expand(dxi(dxi(half * f)) / half)
out.append(f"(1) A^2 f - v^(-1/2) d_xi^2 (v^(1/2) f) = {sp.simplify(lhs - rhs)}")
# (2) first order, v = 1
m1 = sp.expand(sp.series(mL, eta, 0, 2).removeO()).subs(v, 1).doit()
pred = d(d(f)) + eta * (2 * nu * d(d(d(f))) + d(nu) * d(d(f)) + (2 * a - d(d(nu))) * d(f) - d(a) * f)
out.append(f"(2) -L - [d^2 + eta(2 nu d^3 + nu' d^2 + (2a - nu'') d - a')] at v = 1, first order: {sp.simplify(sp.expand(m1 - pred))}")
# (3) gauge
G = sp.Function('G')(p); u = sp.Function('u')(p)
gauged = sp.expand(sp.exp(G) * pred.subs(f, sp.exp(-G) * u).doit())
gauged = gauged.subs(d(G), eta * (a - d(d(nu)) / 2)).subs(sp.Derivative(G, (p, 2)), eta * (d(a) - d(d(d(nu))) / 2)).subs(sp.Derivative(G, (p, 3)), eta * (d(d(a)) - d(d(d(d(nu)))) / 2)).doit()
g1 = sp.expand(sp.series(gauged, eta, 0, 2).removeO())
predg = d(d(u)) + eta * (2 * nu * d(d(d(u))) + d(nu) * d(d(u)) + (-2 * d(a) + d(d(d(nu))) / 2) * u)
out.append(f"(3) gauged operator - [d^2 + 2 nu d^3 + nu' d^2 + V], V = -2a' + nu'''/2, first order: {sp.simplify(sp.expand(g1 - predg))}")
out.append(f"(4) second order in eta, coefficient of d^4: {sp.simplify(mL.coeff(eta, 2).coeff(sp.Derivative(f, (p, 4))))}")
open("general_generator_check_results.txt", "w").write("\n".join(out)); print("\n".join(out))
