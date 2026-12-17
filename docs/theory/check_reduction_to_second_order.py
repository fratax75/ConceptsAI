"""Script B of algebra.md section 11.2: is the operator of the evidence at finite step, log S with
    S = exp(g z/2) exp(g p^2) exp(g z/2),   log S = g (L + g^2 L3 + g^4 L5 + g^6 L7 + ...),   L = p^2 + z,
conjugate by a LOCAL near-identity operator exp(W), W = g^4 W4 + g^6 W6 + ..., to a second-order operator, order by order?
(b = 1 without loss of generality: s -> sqrt(b) s.)  If yes, the Liouville transformation then gives a Schrodinger operator and
the isospectral flows are the KdV hierarchy in the transformed variables: the finite-step game is integrable to that order.

Method.  Differential polynomials in z are polynomials in the symbols z0, z1, z2, ... (z and its derivatives), with the total
derivative D.  An operator is a dict {k: c_k} for sum_k c_k p^k.  The BCH coefficients Z_{2m+1} are computed on free symbols and
mapped to operators.  At each order the residual R (what is left above degree two) is reduced from the top: for a symmetric
residual of top degree 2d with top coefficient f_d, W gets the anti-symmetric part of w p^{2d-1} with 2 w' = f_d, which needs
f_d to be a total derivative (Euler operator test; the integral found by an ansatz over the monomials of the right weight);
anti-symmetric W keeps the residual symmetric, so the odd degrees go for free.  Any failure is printed as the obstruction.

Weights: p has weight 1, z weight 2, g weight -2; the coefficient of p^k in L_{2m+1} has weight 4m+2-k.

Run: python3 check_reduction_to_second_order.py > check_reduction_to_second_order_results.txt
"""
import sys, time, itertools
import sympy as sp

MAXORDER = int(sys.argv[1]) if len(sys.argv) > 1 else 7      # BCH order: 7 gives L3, L5, L7 (reduction at g^4 and g^6)
NZ = 2 * MAXORDER + 4
zs = sp.symbols(' '.join(f'z{k}' for k in range(NZ)))          # z0 = z, z1 = z', ...

def D(expr):
    """Total derivative of a differential polynomial."""
    return sp.expand(sum(sp.diff(expr, zs[k]) * zs[k + 1] for k in range(NZ - 1)))

def euler(expr):
    """The Euler operator: zero iff expr is a total derivative (for differential polynomials vanishing at z = 0)."""
    out = 0
    for k in range(NZ - 1):
        term = sp.diff(expr, zs[k])
        for _ in range(k):
            term = D(term)
        out += (-1) ** k * term
    return sp.expand(out)

def weight(mono):
    """Weight of a monomial in the z_k: sum over factors of (k + 2)."""
    w = 0
    for sym, e in mono.as_powers_dict().items():
        if sym in zs:
            w += (zs.index(sym) + 2) * int(e)
    return w

def monomials_of_weight(w):
    """All monomials prod z_{k_i} with sum (k_i + 2) = w (multisets)."""
    out = []
    def rec(remaining, kmin, current):
        if remaining == 0:
            out.append(sp.Mul(*current) if current else sp.Integer(1)); return
        for k in range(kmin, NZ - 2):
            if k + 2 > remaining: break
            rec(remaining - (k + 2), k, current + [zs[k]])
    rec(w, 0, [])
    return out

def integrate_dp(f):
    """A differential polynomial F with D(F) = f, or None (then f is not a total derivative). f homogeneous in weight."""
    f = sp.expand(f)
    if f == 0:
        return sp.Integer(0)
    terms = sp.Add.make_args(f)
    ws = {weight(t) for t in terms}
    if len(ws) != 1:
        raise ValueError(f"not homogeneous in weight: {ws}")
    w = ws.pop()
    basis = monomials_of_weight(w - 1)
    cs = sp.symbols(f'c0:{len(basis)}')
    ansatz = sum(c * m for c, m in zip(cs, basis))
    eqs = sp.Poly(D(ansatz) - f, *zs).coeffs()
    sol = sp.solve(eqs, cs, dict=True)
    if not sol:
        return None
    return sp.expand(ansatz.subs(sol[0]).subs({c: 0 for c in cs}))

class Op:
    def __init__(self, d=None):
        self.d = {}
        for k, v in (d or {}).items():
            v = sp.expand(v)
            if v != 0:
                self.d[k] = v
    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return Op(d)
    def scale(self, c):
        return Op({k: c * v for k, v in self.d.items()})
    def __sub__(self, o):
        return self + o.scale(-1)
    def __mul__(self, o):
        d = {}
        for m, f in self.d.items():
            for n, g in o.d.items():
                gk = g
                for j in range(m + 1):
                    d[m - j + n] = d.get(m - j + n, 0) + f * sp.binomial(m, j) * gk
                    gk = D(gk)
        return Op(d)
    def comm(self, o):
        return self * o - o * self
    def degree(self):
        return max(self.d) if self.d else -1
    def adjoint(self):
        # (c p^k)^dagger = (-p)^k c = (-1)^k sum_j C(k,j) c^(j) p^(k-j)
        out = Op()
        for k, c in self.d.items():
            out = out + Op({k: (-1) ** k}) * Op({0: c})
        return out
    def coeff(self, k):
        return self.d.get(k, 0)
    def __repr__(self):
        return " + ".join(f"({sp.factor(v)}) p^{k}" for k, v in sorted(self.d.items(), reverse=True)) or "0"

# ---------------------------------------------------------------- the BCH on free symbols
t0 = time.time()
A, B = sp.symbols('A B', commutative=False)
t = sp.symbols('t')

def series_exp(M, n):
    return sum(M ** k / sp.factorial(k) for k in range(n + 1))

def truncate(expr, n):
    expr = sp.expand(expr)
    return sum(expr.coeff(t, k) * t ** k for k in range(n + 1))

P = truncate(series_exp(t * A / 2, MAXORDER) * series_exp(t * B, MAXORDER) * series_exp(t * A / 2, MAXORDER), MAXORDER)
Q = sp.expand(P - 1)
logP = 0; Qk = 1
for k in range(1, MAXORDER + 1):
    Qk = truncate(Qk * Q, MAXORDER)
    logP += sp.Rational((-1) ** (k + 1), k) * Qk
logP = truncate(logP, MAXORDER)
print(f"BCH on free symbols to order {MAXORDER}: {time.time() - t0:.1f} s")

def to_op(expr):
    expr = sp.expand(expr)
    total = Op()
    for term in sp.Add.make_args(expr):
        coeff = sp.Integer(1); word = []
        for fac in sp.Mul.make_args(term):
            if fac.is_commutative:
                coeff *= fac
            else:
                base, e = (fac.base, fac.exp) if isinstance(fac, sp.Pow) else (fac, 1)
                word += [base] * int(e)
        op = Op({0: coeff})
        for w in word:
            op = op * (Op({0: zs[0]}) if w == A else Op({2: 1}))
        total = total + op
    return total

Lk = {}
for m in range(0, (MAXORDER - 1) // 2 + 1):
    n = 2 * m + 1
    Lk[n] = to_op(sp.expand(logP.coeff(t, n)))
    sym = Lk[n] - Lk[n].adjoint()
    print(f"L{n}: degree {Lk[n].degree()}, symmetric: {sym.degree() < 0}, top coefficient: {sp.factor(Lk[n].coeff(Lk[n].degree()))}   [{time.time() - t0:.1f} s]")
for k in range(2, MAXORDER + 1, 2):
    even = to_op(sp.expand(logP.coeff(t, k)))
    assert even.degree() < 0, f"order {k} should vanish"

# ---------------------------------------------------------------- the reduction, order by order
L = Lk[1]
def conj_series(X, W, order_w, maxord):
    """exp(W) X exp(-W) = X + [W,X] + [W,[W,X]]/2 + ..., with W carrying g^order_w, kept to g^maxord (X at g^0)."""
    out = X; term = X; k = 0
    while (k + 1) * order_w <= maxord:
        k += 1
        term = W.comm(term).scale(sp.Rational(1, k))
        out = out + term
    return out

Ws = {}                                  # Ws[order] = W at that order in g
reduced = {1: L, 3: Lk[3]}               # the operator after conjugation, by order in g (3 means the g^2 term, etc.)
print("\nL3 =", Lk[3], " -> degree", Lk[3].degree(), "(second order, no conjugation needed)")
obstruction = False
for n in range(5, MAXORDER + 1, 2):      # n = 5: order g^4; n = 7: order g^6
    order = n - 1
    # the residual at this order: L_n plus the action of the earlier W's on the earlier terms
    R = Lk[n]
    for wo, W in Ws.items():
        for lo, Lo in Lk.items():
            if lo - 1 + wo == order:          # [W_{wo}, L_{lo}] lands at order wo + (lo-1)
                R = R + W.comm(Lo)
            # second-order terms [W,[W,L]]/2 land at 2*wo + (lo-1)
            if 2 * wo + lo - 1 == order:
                R = R + W.comm(W.comm(Lo)).scale(sp.Rational(1, 2))
        for wo2, W2 in Ws.items():
            if wo2 > wo and wo + wo2 == order:   # cross terms of two different W's acting on L: [W_a,[W_b,L]]/2 + [W_b,[W_a,L]]/2
                R = R + (W.comm(W2.comm(L)) + W2.comm(W.comm(L))).scale(sp.Rational(1, 2))
    print(f"\n== order g^{order}: residual of degree {R.degree()}, symmetric: {(R - R.adjoint()).degree() < 0}")
    W = Op()
    while R.degree() > 2:
        d2 = R.degree()
        if d2 % 2 == 1:
            print(f"   odd top degree {d2} with coefficient {sp.factor(R.coeff(d2))}: the residual is not symmetric -- stop")
            obstruction = True; break
        f = R.coeff(d2)
        Fint = integrate_dp(f)
        if Fint is None:
            print(f"   OBSTRUCTION at degree {d2}: the top coefficient {sp.factor(f)} is not a total derivative;"
                  f" Euler operator = {sp.factor(euler(f))}")
            obstruction = True; break
        w = sp.expand(Fint / 2)                                   # 2 w' = f
        Wpiece = Op({d2 - 1: w})
        Wpiece = (Wpiece - Wpiece.adjoint()).scale(sp.Rational(1, 2))   # anti-symmetric part: keeps the residual symmetric
        W = W + Wpiece
        R = R + Wpiece.comm(L)                                    # the conjugation at this order acts on L only
        print(f"   degree {d2} removed with w_{d2 - 1} = {sp.factor(w)}  -> residual degree {R.degree()}")
    if obstruction:
        break
    Ws[order] = W
    reduced[n] = R
    print(f"   W at g^{order}: {W}")
    print(f"   reduced operator at g^{order}: {R}")
    print(f"   [{time.time() - t0:.1f} s]")

if not obstruction:
    print(f"\nRESULT: log S is conjugate by a local operator to a second-order operator through order g^{MAXORDER - 1}.")
    f2 = sum(sp.Symbol('g') ** (n - 1) * reduced[n].coeff(2) for n in reduced)
    f0 = sum(sp.Symbol('g') ** (n - 1) * reduced[n].coeff(0) for n in reduced)
    print("coefficient of p^2 of the reduced operator:", sp.factor(f2))
    print("coefficient of p^0 of the reduced operator:", f0)

# ---------------------------------------------------------------- numerical check of the g^4 reduction on a one-soliton record
if 5 in reduced:
    import numpy as np
    from scipy.linalg import expm, eigh
    kap = 1.0; N, Lbox = 384, 14.0
    x = -Lbox + 2 * Lbox * np.arange(N) / N
    kgrid = 2 * np.pi * np.fft.fftfreq(N, d=2 * Lbox / N)
    F = np.fft.fft(np.eye(N), axis=0)
    Pm = np.real(np.fft.ifft((1j * kgrid)[:, None] * F, axis=0)); Pm = (Pm - Pm.T) / 2
    P2 = Pm @ Pm
    s = sp.symbols('s')
    zfun = 2 * kap ** 2 / sp.cosh(kap * s) ** 2
    subs = {zs[k]: sp.diff(zfun, s, k) for k in range(NZ)}
    def num(expr):
        return sp.lambdify(s, sp.expand(expr).subs(subs), 'numpy')(x) * np.ones(N)
    zeta = num(zs[0])
    def opmat(op):
        M = np.zeros((N, N))
        for k, c in op.d.items():
            M += np.diag(num(c)) @ np.linalg.matrix_power(Pm, k)
        return M
    Lb = P2 + np.diag(zeta)
    M3 = opmat(Lk[3]); M5r = opmat(reduced[5])
    print("\nNumerical check on the one-soliton record (k = 1): largest eigenvalue of log S / g against")
    print("   g        err vs L+g^2 L3     err vs L+g^2 L3+g^4 R4 (R4 the reduced second-order operator)")
    rows = []
    for g in [0.04, 0.08, 0.16, 0.32]:
        E = np.diag(np.exp(g * zeta / 2)); S = E @ expm(g * P2) @ E
        e0 = np.log(eigh((S + S.T) / 2, eigvals_only=True)[-1]) / g
        e3 = eigh(Lb + g ** 2 * M3, eigvals_only=True)[-1]
        A5 = Lb + g ** 2 * M3 + g ** 4 * M5r
        e5 = eigh((A5 + A5.T) / 2, eigvals_only=True)[-1]
        rows.append((g, e0 - e3, e0 - e5))
        print(f"   {g:.2f}   {e0 - e3:+.3e}          {e0 - e5:+.3e}")
    print("   ratios when g doubles: vs L+g^2 L3:", " ".join(f"{rows[i][1] / rows[i - 1][1]:.1f}" for i in range(1, 4)),
          "(16 for O(g^4));  vs ...+g^4 R4:", " ".join(f"{rows[i][2] / rows[i - 1][2]:.1f}" for i in range(1, 4)), "(64 for O(g^6))")
