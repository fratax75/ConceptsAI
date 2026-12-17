"""Script A of algebra.md section 11.2: the higher orders of Eq. 10 (eq:C-limit) of the manuscript.

The operator of the evidence for a held record, in the small-step limit, is the symmetric product
    S = exp(g z/2) exp(g b p^2) exp(g z/2),        p = d/ds,  z = z(s) the record in units of g,  D = g b,
and Eq. 10 says log S = g (b p^2 + z) + O(g^3).  This script
  1. verifies the symmetric Baker-Campbell-Hausdorff formula to order 5 on free noncommutative symbols:
         log(e^{A/2} e^{B} e^{A/2}) = A + B + (1/12)[B,[B,A]] - (1/24)[A,[A,B]] + (order 5);
  2. maps the words to differential operators (A = z, B = b p^2) and gives L3, the coefficient of g^3, in closed form,
     and checks that it is a Sturm-Liouville operator p f p + h (degree two in p);
  3. gives the degree in p of L5, the coefficient of g^5 (degree four: no longer Sturm-Liouville), with the coefficient of p^4;
  4. checks numerically, on a one-soliton record z = 2 k^2 sech^2(k s) with b = 1, that the largest eigenvalue of log S / g
     differs from that of L = p^2 + z by O(g^2) and from that of L + g^2 L3 by O(g^4);
  5. gives the first correction to the evidence of a record without reflection, lambda_0 = k^2 + c g^2 k^6, with c in closed form
     (first-order perturbation theory with the bound state psi_0 = sech(k s)) and against the numbers of 4.

Run: python3 check_higher_orders.py > check_higher_orders_results.txt
"""
import sympy as sp
import numpy as np
from scipy.linalg import expm, eigh

# ---------------------------------------------------------------- 1. the symmetric BCH on free symbols
A, B = sp.symbols('A B', commutative=False)
t = sp.symbols('t')
ORDER = 5

def series_exp(M, n):
    return sum(M ** k / sp.factorial(k) for k in range(n + 1))

def truncate(expr, n):
    expr = sp.expand(expr)
    return sum(expr.coeff(t, k) * t ** k for k in range(n + 1))

P = truncate(series_exp(t * A / 2, ORDER) * series_exp(t * B, ORDER) * series_exp(t * A / 2, ORDER), ORDER)
Q = sp.expand(P - 1)
logP = 0
Qk = 1
for k in range(1, ORDER + 1):
    Qk = truncate(Qk * Q, ORDER)
    logP += sp.Rational((-1) ** (k + 1), k) * Qk
logP = truncate(logP, ORDER)

def comm(X, Y):
    return sp.expand(X * Y - Y * X)

Z1 = sp.expand(logP.coeff(t, 1)); Z2 = sp.expand(logP.coeff(t, 2)); Z3 = sp.expand(logP.coeff(t, 3))
Z4 = sp.expand(logP.coeff(t, 4)); Z5 = sp.expand(logP.coeff(t, 5))
cand3 = sp.Rational(1, 12) * comm(B, comm(B, A)) - sp.Rational(1, 24) * comm(A, comm(A, B))
print("1. symmetric BCH, log(e^{A/2} e^B e^{A/2}):")
print("   order 1:", Z1)
print("   order 2:", Z2, "   (zero: the product is symmetric)")
print("   order 3 - [ (1/12)[B,[B,A]] - (1/24)[A,[A,B]] ] =", sp.expand(Z3 - cand3))
print("   order 4:", Z4, "   (zero)")
print("   order 5: number of words =", len(Z5.args))

# ---------------------------------------------------------------- 2. the words as differential operators
s = sp.symbols('s', real=True)
b = sp.symbols('b', positive=True)
z = sp.Function('z')(s)

class Op:
    """A differential operator sum_k c_k(s) p^k, p = d/ds, as a dict {k: c_k}."""
    def __init__(self, d=None):
        self.d = {k: sp.simplify(v) for k, v in (d or {}).items() if sp.simplify(v) != 0}
    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return Op(d)
    def __sub__(self, o):
        return self + o.scale(-1)
    def scale(self, c):
        return Op({k: c * v for k, v in self.d.items()})
    def __mul__(self, o):
        # (f p^m) (g p^n) = f sum_j C(m,j) g^(j) p^(m-j+n)
        d = {}
        for m, f in self.d.items():
            for n, g in o.d.items():
                for j in range(m + 1):
                    k = m - j + n
                    d[k] = d.get(k, 0) + f * sp.binomial(m, j) * sp.diff(g, s, j)
        return Op(d)
    def degree(self):
        return max(self.d) if self.d else -1
    def __repr__(self):
        return " + ".join(f"({sp.factor(v)}) p^{k}" for k, v in sorted(self.d.items(), reverse=True)) or "0"

def to_op(expr):
    """Map a noncommutative polynomial in A, B to an operator with A -> z(s), B -> b p^2."""
    expr = sp.expand(expr)
    total = Op()
    for term in sp.Add.make_args(expr):
        coeff = sp.Integer(1); word = []
        for fac in sp.Mul.make_args(term):
            if fac.is_commutative:
                coeff *= fac
            else:
                base, exp_ = (fac.base, fac.exp) if isinstance(fac, sp.Pow) else (fac, 1)
                word += [base] * int(exp_)
        op = Op({0: coeff})
        for w in word:
            op = op * (Op({0: z}) if w == A else Op({2: b}))
        total = total + op
    return total

L1 = to_op(Z1)
L3 = to_op(Z3)
print("\n2. L1 =", L1)
print("   L3 =", L3)
f = sp.simplify(L3.d.get(2, 0))
check = L3 - (Op({1: f}) * Op({1: 1}))     # L3 - p f p  (p f p = f p^2 + f' p)
print("   L3 - p f p with f = coefficient of p^2 =", check, "  -> degree", check.degree(), "(a function: L3 = p f p + h)")
print("   f =", sp.factor(f), ";  h =", sp.factor(check.d.get(0, 0)))

# ---------------------------------------------------------------- 3. the degree of L5
L5 = to_op(Z5)
print("\n3. L5: degree in p =", L5.degree(), "; coefficient of p^4 =", sp.factor(L5.d.get(4, 0)))
print("   (the operator is no longer of second order at g^4: the test of integrability is the normal form at that order, script B)")

# ---------------------------------------------------------------- 4. numerical check of the orders on a one-soliton record
kap = 1.0
N, Lbox = 384, 14.0
x = -Lbox + 2 * Lbox * np.arange(N) / N
kgrid = 2 * np.pi * np.fft.fftfreq(N, d=2 * Lbox / N)
F = np.fft.fft(np.eye(N), axis=0)
Pmat = np.real(np.fft.ifft((1j * kgrid)[:, None] * F, axis=0))      # spectral d/ds
Pmat = (Pmat - Pmat.T) / 2
P2 = Pmat @ Pmat
zeta = 2 * kap ** 2 / np.cosh(kap * x) ** 2
Lb = P2 + np.diag(zeta)
# L3 numerically from the closed form: p f p + h, b = 1
zfun = sp.lambdify(s, 2 * kap ** 2 / sp.cosh(kap * s) ** 2, 'numpy')
fnum = sp.lambdify(s, f.subs(b, 1).subs(z, 2 * kap ** 2 / sp.cosh(kap * s) ** 2).doit(), 'numpy')(x)
hnum = sp.lambdify(s, check.d.get(0, 0).subs(b, 1).subs(z, 2 * kap ** 2 / sp.cosh(kap * s) ** 2).doit(), 'numpy')(x)
L3num = Pmat @ np.diag(fnum) @ Pmat + np.diag(hnum)
e_b = eigh(Lb, eigvals_only=True)[-1]
print("\n4. one soliton, k = 1, b = 1: largest eigenvalue of L = p^2 + z on the grid:", f"{e_b:.10f}", "(exact k^2 = 1)")
print("   g        log(Lambda)/g      err vs L        err vs L+g^2 L3")
prev = None
rows = []
for g in [0.04, 0.08, 0.16, 0.32]:
    E = np.diag(np.exp(g * zeta / 2))
    S = E @ expm(g * P2) @ E
    lam = eigh((S + S.T) / 2, eigvals_only=True)[-1]
    e0 = np.log(lam) / g
    e3 = eigh(Lb + g ** 2 * L3num, eigvals_only=True)[-1]
    rows.append((g, e0, e0 - e_b, e0 - e3))
    print(f"   {g:.2f}   {e0:.10f}   {e0 - e_b:+.3e}   {e0 - e3:+.3e}")
print("   ratios of successive errors (g doubled): vs L:",
      " ".join(f"{rows[i][2] / rows[i - 1][2]:.2f}" for i in range(1, len(rows))),
      "  (4 for O(g^2));  vs L+g^2 L3:",
      " ".join(f"{rows[i][3] / rows[i - 1][3]:.2f}" for i in range(1, len(rows))), "  (16 for O(g^4))")

# ---------------------------------------------------------------- 5. the first correction to the evidence of the soliton
k = sp.symbols('k', positive=True)
psi0 = 1 / sp.cosh(k * s)
zsol = 2 * k ** 2 / sp.cosh(k * s) ** 2
L3sol = Op({kk: v.subs(b, 1).subs(z, zsol).doit() for kk, v in L3.d.items()})
num = sum(c * sp.diff(psi0, s, kk) for kk, c in L3sol.d.items())
c_corr = sp.simplify(sp.integrate(sp.simplify(psi0 * num), (s, -sp.oo, sp.oo)) / sp.integrate(psi0 ** 2, (s, -sp.oo, sp.oo)))
print("\n5. first-order perturbation: lambda_0 = k^2 + g^2 <psi_0|L3|psi_0> + O(g^4), with <psi_0|L3|psi_0> =", c_corr)
print("   numerically, (log(Lambda)/g - k^2)/g^2 at the smallest g:", f"{rows[0][2] / rows[0][0] ** 2:.4f}",
      "  against", f"{float(c_corr.subs(k, 1)):.4f}")
