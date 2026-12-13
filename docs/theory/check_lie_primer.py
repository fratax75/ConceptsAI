"""Checks for docs/theory/lie_primer.md: every number of the primer, with sympy.

Vector fields on the plane as the generators of the code: Q = a(x,y) d/dx + b(x,y) d/dy, written x p_y - y p_x etc.
"""
import sympy as sp

x, y, s, t = sp.symbols('x y s t', real=True)


def field(a, b):
    """The vector field a d/dx + b d/dy as a map on functions."""
    return lambda f: sp.expand(a * sp.diff(f, x) + b * sp.diff(f, y))


def bracket(Q, R):
    """The commutator [Q, R] f = Q(R f) - R(Q f)."""
    return lambda f: sp.expand(Q(R(f)) - R(Q(f)))


def flow(Q, f, n=14):
    """e^{s Q} f as the series to order n."""
    out, term = 0, f
    for k in range(n + 1):
        out += s**k / sp.factorial(k) * term
        term = Q(term)
    return sp.expand(out)


J = field(-y, x)        # the turn, x p_y - y p_x
Px = field(1, 0)        # the shift along x
Py = field(0, 1)
D = field(x, y)         # the dilation

print("1. The flow of a generator moves a function as a whole: e^{sJ} f(x,y) = f(x cos s - y sin s, x sin s + y cos s).")
f = x**2 * y - 3 * y
turned = f.subs({x: x * sp.cos(s) - y * sp.sin(s), y: x * sp.sin(s) + y * sp.cos(s)}, simultaneous=True)
print("   difference to order s^13:", sp.simplify(sp.series(flow(J, f) - sp.expand(turned), s, 0, 14).removeO()))
print("   e^{sPx} f = f(x + s, y):", sp.simplify(flow(Px, f) - f.subs(x, x + s)) == 0)

print("2. The commutator of two generators is a generator (first order again): [J, Px] = -Py, [J, Py] = Px, [Px, Py] = 0, [D, Px] = -Px.")
g = sp.Function('g')(x, y)
for name, Q, R, expect in (("[J,Px]", J, Px, -Py(g)), ("[J,Py]", J, Py, Px(g)), ("[Px,Py]", Px, Py, 0), ("[D,Px]", D, Px, -Px(g)), ("[D,J]", D, J, 0)):
    print("   %s on a generic g: %s" % (name, sp.simplify(bracket(Q, R)(g) - expect) == 0))

print("3. The identity of Jacobi: [J,[Px,Py]] + [Px,[Py,J]] + [Py,[J,Px]] = 0.")
jac = bracket(J, bracket(Px, Py))(g) + bracket(Px, bracket(Py, J))(g) + bracket(Py, bracket(J, Px))(g)
print("   ", sp.simplify(jac) == 0)

print("4. Generators that do not commute: the flows do not either; the difference starts at the commutator (Baker-Campbell-Hausdorff).")
lhs = flow(J, flow(Px, f))   # e^{sJ} e^{sPx} f
rhs = flow(Px, flow(J, f))   # e^{sPx} e^{sJ} f
diff = sp.expand(lhs - rhs)
print("   e^{sJ}e^{sPx}f - e^{sPx}e^{sJ}f = s^2 [J,Px] f + ... : coefficient of s^2 equals [J,Px]f:",
      sp.simplify(diff.coeff(s, 2) - bracket(J, Px)(f)) == 0, "; coefficient of s:", diff.coeff(s, 1))

print("5. Invariant functions and invariant operators (Casimirs).")
r2 = x**2 + y**2
print("   J r^2 =", J(r2), "  (r^2 is an invariant function of the turn: constant on its orbits)")
print("   Px r^2 =", Px(r2), "  (not of the shifts)")
Blur = lambda h: sp.expand(sp.diff(h, x, 2) + sp.diff(h, y, 2))
for name, Q in (("J", J), ("Px", Px), ("Py", Py)):
    print("   [Blur, %s] g = %s" % (name, sp.simplify(bracket(Blur, Q)(g))), end=";")
print("\n   the blur p_x^2 + p_y^2 commutes with every motion of the plane: the Casimir of the Euclidean algebra.")
print("   [Blur, D] g = 2 Blur g:", sp.simplify(bracket(Blur, D)(g) - 2 * Blur(g)) == 0, " (not with the dilation: the blur has degree -2, the dilation counts the degree)")

print("6. The law as the Casimir with its value: on the sector of angular frequency m the Casimir J^2 is -m^2.")
for m in (0, 1, 2, 3):
    h = sp.re(sp.expand((x + sp.I * y)**m))
    print("   m = %d: J^2 h + m^2 h = %s" % (m, sp.simplify(J(J(h)) + m**2 * h)))

print("7. The turns of space so(3): J_x = y p_z - z p_y etc.; as vector fields [J_x, J_y] = -J_z (the matrices of the turns give +J_z: the sign of the pullback,")
print("   generators_and_laws.md section 2); the Casimir J^2 commutes with each; on the harmonics of degree l it is -l(l+1).")
z = sp.symbols('z', real=True)
def field3(a, b, c):
    return lambda f: sp.expand(a * sp.diff(f, x) + b * sp.diff(f, y) + c * sp.diff(f, z))
Jx, Jy, Jz = field3(0, -z, y), field3(z, 0, -x), field3(-y, x, 0)
g3 = sp.Function('g')(x, y, z)
print("   [Jx,Jy] = -Jz:", sp.simplify(bracket(Jx, Jy)(g3) + Jz(g3)) == 0)
C = lambda h: sp.expand(Jx(Jx(h)) + Jy(Jy(h)) + Jz(Jz(h)))
print("   [C, Jx] g = 0:", sp.simplify(bracket(C, Jx)(g3)) == 0)
for l, h in ((1, z), (2, x * y), (2, 2 * z**2 - x**2 - y**2), (3, x * y * z)):
    print("   l = %d: C h + l(l+1) h = %s" % (l, sp.simplify(C(h) + l * (l + 1) * h)))

print("8. Straightening (the flow box): the turn is the shift of the angle, J = d/dtheta, away from the origin.")
r, th = sp.symbols('r theta', positive=True)
h = sp.Function('h')(r, th)
H = h.subs({r: sp.sqrt(x**2 + y**2), th: sp.atan2(y, x)})
print("   J h(r, theta) - dh/dtheta =", sp.simplify((J(H) - sp.diff(h, th).subs({r: sp.sqrt(x**2 + y**2), th: sp.atan2(y, x)}))))

print("9. Noether, in these terms: the generator of a symmetry of the orbit is itself conserved along the orbit (an invariant function of its own flow),")
print("   and the value of the law is the conserved quantity of the family: for h = r^2 cos(2 theta) (m = 2), J^2 h = -4 h along the whole orbit.")
h = sp.expand(sp.re((x + sp.I * y)**2))
moved = flow(J, h)
print("   J^2 (e^{sJ} h) + 4 e^{sJ} h =", sp.simplify(J(J(moved)) + 4 * moved))
