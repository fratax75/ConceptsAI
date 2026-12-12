"""The algebra as a grammar: two further points (user, 2026-12-10). The examples of polynomial_concepts.md, sections 8b and 8c.
A. Why the motions of the plane did not ask for a stated grammar.
B. One grammar, several languages: what the algebra fixes of a translation, and what it leaves open.
Convention: p = d/dx, so that [p, x] = 1. A table {(a, b): c} is the sum of c x^a p^b, with x to the left.
A grammar is kept as its constants f[a, b, c]:  [e_a, e_b] = sum_c f[a, b, c] e_c.
"""
import os
import numpy as np, sympy as sp
from math import comb, factorial
from scipy.linalg import expm, null_space
from scipy.optimize import least_squares

out = []
def P(s=""): print(s); out.append(s)
rng = np.random.default_rng(3)

# ---------------------------------------------------------------- tools
def mul(A, B):
    """Product of two tables (x to the left). Rule: p^b x^c = sum_k C(b,k) c!/(c-k)! x^(c-k) p^(b-k)."""
    C = {}
    for (a, b), u in A.items():
        for (c, d), v in B.items():
            for k in range(min(b, c) + 1):
                key = (a + c - k, b + d - k); C[key] = C.get(key, 0) + u * v * comb(b, k) * factorial(c) / factorial(c - k)
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
def add(A, B, s=1):
    C = dict(A)
    for k, v in B.items(): C[k] = C.get(k, 0) + s * v
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
com_t = lambda A, B: add(mul(A, B), mul(B, A), -1)
com_m = lambda A, B: A @ B - B @ A

def constants(basis, com, vec):
    """The constants of a grammar from its letters: every commutator written on the letters. Returns f and the largest remainder."""
    V = np.array([vec(e) for e in basis]).T; n = len(basis); f = np.zeros((n, n, n)); worst = 0.0
    for a in range(n):
        for b in range(n):
            c = vec(com(basis[a], basis[b])); sol = np.linalg.lstsq(V, c, rcond=None)[0]
            f[a, b] = sol.real; worst = max(worst, np.abs(V @ sol - c).max())
    return f, worst
vec_m = lambda M: np.asarray(M).ravel()
def vec_tables(keys):
    return lambda A: np.array([A.get(k, 0.0) for k in keys])

def killing(f):
    """K[a, b] = trace of (ad e_a)(ad e_b), from the constants."""
    return np.einsum("acd,bdc->ab", f, f)
def inertia(K, tol=1e-9):
    w = np.linalg.eigvalsh((K + K.T) / 2); return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())
def derived_dim(f):
    return int(np.linalg.matrix_rank(f.reshape(-1, f.shape[2]), tol=1e-9))
def derivations_dim(f):
    """Number of independent D with D[a, b] = [Da, b] + [a, Db]: the continuous freedom that the grammar leaves to a dictionary."""
    n = f.shape[0]; rows = []
    for a in range(n):
        for b in range(n):
            for k in range(n):
                r = np.zeros((n, n))                      # unknown D[i, j]: D e_i = sum_j D[i, j] e_j
                r[:, k] += f[a, b, :]                     # (D [a,b])_k = sum_c f[a,b,c] D[c,k]
                r[a, :] -= f[:, b, k]                     # ([Da, b])_k = sum_j D[a,j] f[j,b,k]
                r[b, :] -= f[a, :, k]                     # ([a, Db])_k = sum_j D[b,j] f[a,j,k]
                rows.append(r.ravel())
    return null_space(np.array(rows), rcond=1e-9).shape[1]
def ideal_from(f, v):
    """The smallest set of letters that contains v and is closed under the commutator with every letter: what must go together."""
    n = f.shape[0]; S = np.array([v], float)
    while True:
        new = [np.einsum("a,abc->bc", s, f)[b] for s in S for b in range(n)]
        S2 = np.vstack([S] + [np.array(new)]); r = np.linalg.matrix_rank(S2, tol=1e-9)
        if r == np.linalg.matrix_rank(S, tol=1e-9): return r
        u, sv, vt = np.linalg.svd(S2); S = vt[:r]
def intertwiners(A, B):
    """All S with S A_i = B_i S for every letter: the maps between two implementations that keep the rules."""
    n = A[0].shape[0]; m = B[0].shape[0]
    rows = np.vstack([np.kron(np.eye(m), a.T) - np.kron(b, np.eye(n)) for a, b in zip(A, B)])   # row-major vec of S (m x n)
    return [v.reshape(m, n) for v in null_space(rows, rcond=1e-9).T]

# ---------------------------------------------------------------- the small languages
# G3, the motions of the plane, on the points (x, y, 1). Signs chosen so that [J, p_x] = -p_y, [J, p_y] = p_x, as for the operators on functions.
Jm = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], float); Px = np.zeros((3, 3)); Px[0, 2] = 1; Py = np.zeros((3, 3)); Py[1, 2] = 1
G3 = [Jm, Px, Py]
# G3 on the functions 1, x, y (columns are the images): p_x x = 1, p_y y = 1, J x = -y, J y = x, with J = x p_y - y p_x
Jf = np.zeros((3, 3)); Jf[2, 1] = -1; Jf[1, 2] = 1; Pxf = np.zeros((3, 3)); Pxf[0, 1] = 1; Pyf = np.zeros((3, 3)); Pyf[0, 2] = 1
G3f = [Jf, Pxf, Pyf]
# the turns of space, on vectors
eps = np.zeros((3, 3, 3)); eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1; eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
SO3 = [-eps[i] for i in range(3)]
# G2 (x, p, 1) and degree two (x^2/2, xp + 1/2, p^2/2) as tables
keys = [(a, b) for a in range(3) for b in range(3)]
G2 = [{(1, 0): 1.0}, {(0, 1): 1.0}, {(0, 0): 1.0}]
SL2 = [{(2, 0): 0.5}, {(1, 1): 1.0, (0, 0): 0.5}, {(0, 2): 0.5}]

fG3, r1 = constants(G3, com_m, vec_m); fG3f, r1f = constants(G3f, com_m, vec_m); fSO3, r2 = constants(SO3, com_m, vec_m)
fG2, r3 = constants(G2, com_t, vec_tables(keys)); fSL2, r4 = constants(SL2, com_t, vec_tables(keys))

P("A. WHY THE MOTIONS OF THE PLANE DID NOT ASK FOR A STATED GRAMMAR")
P("A1. An implementation carries its grammar. The three matrices of the plane on the points (x, y, 1), multiplied:")
P("    [J, p_x] = %+.0f p_y ; [J, p_y] = %+.0f p_x ; [p_x, p_y] = 0 (largest constant %.0e) ; remainder outside the three letters %.0e"
  % (fG3[0, 1, 2], fG3[0, 2, 1], np.abs(fG3[1, 2]).max(), r1))
P("    the same constants from the matrices on the functions 1, x, y: largest difference %.0e" % np.abs(fG3 - fG3f).max())

P("A2. Small steps hide the order. A turn by theta, then a shift by a, against the shift, then the turn: the two ends differ by a shift of")
for th, a, what in [(1.5, 1.0, "one step of the grid of the game"), (12.0, 8.0, "the whole range of the grid"), (90.0, 8.0, "a step that is not small")]:
    t = np.deg2rad(th); A = expm(t * Jm); B = expm(a * Px); d = (A @ B - B @ A)[:2, 2]
    P("    theta = %5.1f deg, a = %3.0f px: %6.3f px (2 a sin(theta/2) = %6.3f)   %s" % (th, a, np.hypot(*d), 2 * a * np.sin(t / 2), what))
P("    in general, for steps of size eps in both letters, (what the order changes) / (what the step does):")
for e in [0.3, 0.1, 0.03, 0.01]:
    A = expm(e * Jm); B = expm(e * Px); r = np.linalg.norm(A @ B - B @ A) / np.linalg.norm(A @ B - np.eye(3))
    P("    eps = %.2f: ratio %.5f = %.3f eps" % (e, r, r / e))

P("A3. The step of the walk adds in the chart (s_y, s_x, theta). The composition of the plane is (t, theta)(dt, dtheta) = (t + R(theta) dt, theta + dtheta):")
R = lambda th: np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
for D in [np.diag([2.0, 2.0]), np.diag([2.0, 1.0])]:
    th = np.deg2rad(12.0); P("    D of the two shifts = %s: | R D R^T - D | at 12 deg = %.3f" % (np.diag(D).tolist(), np.abs(R(th) @ D @ R(th).T - D).max()))
P("    with the same D for the two shifts, to add in the chart is the composition, exactly; otherwise to first order in the step.")

P("A4. What can be visited. Frames of the grid of the first step: 17 x 17 x 17 = %d. Strings of T words out of V:" % 17**3)
for V, T in [(10, 3), (10, 5), (50, 3), (50, 5), (1000, 5)]:
    P("    V = %4d, T = %d: %.1e" % (V, T, float(V) ** T))

P()
P("B. ONE GRAMMAR, SEVERAL LANGUAGES")
# ---------------------------------------------------------------- G9
def to_p_left(A):
    """The same operator with every p to the left: x^a p^b = sum_k (-1)^k C(a,k) C(b,k) k! p^(b-k) x^(a-k). Table {(a, b): c} of c p^b x^a."""
    C = {}
    for (a, b), u in A.items():
        for k in range(min(a, b) + 1):
            key = (a - k, b - k); C[key] = C.get(key, 0) + u * (-1) ** k * comb(a, k) * comb(b, k) * factorial(k)
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
def to_x_left(B):
    """Back: p^b x^a = sum_k C(a,k) C(b,k) k! x^(a-k) p^(b-k)."""
    C = {}
    for (a, b), u in B.items():
        for k in range(min(a, b) + 1):
            key = (a - k, b - k); C[key] = C.get(key, 0) + u * comb(a, k) * comb(b, k) * factorial(k)
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
term = lambda v, s: ("%+g %s" % (v, s)).replace("+1 ", "+ ").replace("-1 ", "- ") if s else "%+g" % v
def show(A, left):
    parts = []
    for (a, b), v in sorted(A.items(), key=lambda kv: (-kv[0][0] - kv[0][1], -kv[0][0])):
        xs = "" if a == 0 else ("x" if a == 1 else "x^%d" % a); ps = "" if b == 0 else ("p" if b == 1 else "p^%d" % b)
        parts.append(term(v, (xs + " " + ps).strip() if left == "x" else (ps + " " + xs).strip()))
    return " ".join(parts) if parts else "0"
x = sp.symbols("x"); fn = sp.Function("f")(x)
act_x = lambda A: sum(v * x**a * sp.diff(fn, x, b) for (a, b), v in A.items())
act_p = lambda B: sum(v * sp.diff(x**a * fn, x, b) for (a, b), v in B.items())
P("B1 (G9). One concept, two orders of the words. Language X writes every x to the left, language P every p to the left. The only rule is [p, x] = 1.")
Xl, Pl = {(1, 0): 1.0}, {(0, 1): 1.0}
for name, A in [("x p", mul(Xl, Pl)), ("x^2 p^2", {(2, 2): 1.0}), ("(x p)(x p)", mul(mul(Xl, Pl), mul(Xl, Pl))), ("p^2 + x^2", {(0, 2): 1.0, (2, 0): 1.0}), ("[p^3, x^3]", com_t({(0, 3): 1.0}, {(3, 0): 1.0}))]:
    B = to_p_left(A); back = to_x_left(B); same = sp.simplify(act_x(A) - act_p(B))
    P("    %-11s in X: %-28s in P: %-30s there and back: %s ; on a function, X - P = %s" % (name, show(A, "x"), show(B, "p"), "same" if add(A, back, -1) == {} else "DIFFERENT", same))

# ---------------------------------------------------------------- G10
P("B2 (G10). One grammar, two alphabets. The second language has three letters that are an unknown mixture M of J, p_x, p_y; the learner has the two tables of constants only.")
M = rng.normal(size=(3, 3)); Minv = np.linalg.inv(M)
fB = np.einsum("ia,jb,abc,ck->ijk", M, M, fG3, Minv)
P("    M = %s (determinant %.3f)" % (np.round(M, 3).tolist(), np.linalg.det(M)))
P("    what does not depend on the alphabet: signs of the form of Killing (+, -, 0), number of independent commutators, freedom of a dictionary")
for name, f in [("G2  x, p, 1", fG2), ("G3  J, p_x, p_y", fG3), ("G3  in the second alphabet", fB), ("turns of space", fSO3), ("degree two: x^2/2, xp+1/2, p^2/2", fSL2)]:
    P("    %-33s Killing %s ; commutators %d ; freedom %d" % (name, inertia(killing(f)), derived_dim(f), derivations_dim(f)))
def resid(nv):
    N = nv.reshape(3, 3)
    return np.concatenate([(np.einsum("ia,jb,abc->ijc", N, N, fG3) - np.einsum("ijk,kc->ijc", fB, N)).ravel(), [abs(np.linalg.det(N)) - abs(np.linalg.det(M))]])
sols = []
for trial in range(40):
    s = least_squares(resid, rng.normal(size=9), xtol=1e-15, ftol=1e-15, gtol=1e-15)
    if np.abs(s.fun).max() < 1e-9: sols.append(s.x.reshape(3, 3))
    if len(sols) == 3: break
P("    dictionaries found from the two tables alone (each is exact: it carries one table into the other):")
for N in sols:
    A = Minv @ N       # N = M A, A a symmetry of the grammar
    P("      N = %s ; remainder %.0e ; distance from the true M: %.2f" % (np.round(N, 3).tolist(), np.abs(resid(N.ravel())[:-1]).max(), np.abs(N - M).max()))
P("    they differ: the grammar fixes the dictionary up to its own symmetries. In all of them the first column, how much of the turn each letter holds, is the same.")
keeps = lambda A: np.abs(np.einsum("ia,jb,abc->ijc", A, A, fG3) - np.einsum("ijk,kc->ijc", fG3, A)).max()
ph = 0.4
for name, A in [("the direction of the axes (0.4 rad)", [[1, 0, 0], [0, np.cos(ph), np.sin(ph)], [0, -np.sin(ph), np.cos(ph)]]),
                ("the unit of length (x 2.5)", np.diag([1, 2.5, 2.5])),
                ("the centre of the turn (J + 0.7 p_x - 1.1 p_y)", [[1, 0.7, -1.1], [0, 1, 0], [0, 0, 1]]),
                ("left and right (J to -J, p_y to -p_y)", np.diag([-1.0, 1.0, -1.0])),
                ("for contrast, a shear of the shifts (p_x + 0.5 p_y)", [[1, 0, 0], [0, 1, 0.5], [0, 0, 1]])]:
    P("      a change of %-52s changes the table of G3 by %.1e" % (name, keeps(np.array(A, float))))
P("    the first three are the four continuous freedoms counted above (the centre counts for two); the fourth is the mirror.")
e3 = (np.einsum("a,b,abc->c", M[0], M[1], fG3) - fB[0, 1, 0] * M[0] - fB[0, 1, 1] * M[1]) / fB[0, 1, 2]
P("    two words told (the first two rows of M), and the rule [e'_1, e'_2] of the second language: the third word follows, error %.1e" % np.abs(e3 - M[2]).max())

# ---------------------------------------------------------------- G11
P("B3 (G11). One grammar, two implementations: the maps S with S A = B S for every letter.")
S0 = rng.normal(size=(3, 3)); B = [S0 @ a @ np.linalg.inv(S0) for a in SO3]; S = intertwiners(SO3, B)
P("    turns of space on vectors, and the same in another basis: %d map ; it is the change of basis up to a number (overlap %.12f)"
  % (len(S), abs(np.sum(S[0] * S0)) / np.linalg.norm(S[0]) / np.linalg.norm(S0)))
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
half = [np.block([[-0.5j * s, np.zeros((2, 1))], [np.zeros((1, 2)), np.zeros((1, 1))]]) for s in sig]
fh, rh = constants(half, com_m, vec_m)
cas = lambda L: np.round(np.sort(np.linalg.eigvals(-sum(l @ l for l in L)).real), 4).tolist()
P("    turns of space on vectors, and on a spin one half with a scalar (same constants: difference %.0e): %d map"
  % (np.abs(fh - fSO3).max(), len(intertwiners([a.astype(complex) for a in SO3], half))))
P("    a number says so before trying: the invariant of degree two is %s on the first and %s on the second" % (cas(SO3), cas(half)))
S = intertwiners(G3, G3f)
P("    motions of the plane on the points (x, y, 1), and on the functions 1, x, y: %d map, of rank %d : %s"
  % (len(S), np.linalg.matrix_rank(S[0], tol=1e-9), np.round(S[0] / np.abs(S[0]).max(), 6).tolist()))
P("    it keeps one number of the three (the 1 of the point goes to the function 1): a map that keeps the rules and loses the rest.")

# ---------------------------------------------------------------- G12
P("B4 (G12). What a translation that keeps the rules can lose: letters that go together (closed under the commutator with every letter).")
for name, f, letters in [("G2", fG2, ["x", "p", "1"]), ("G3", fG3, ["J", "p_x", "p_y"]), ("turns of space", fSO3, ["L_1", "L_2", "L_3"]), ("degree two", fSL2, ["x^2/2", "xp+1/2", "p^2/2"])]:
    P("    %-15s %s" % (name, " ; ".join("with %s: %d of 3" % (l, ideal_from(f, np.eye(3)[i])) for i, l in enumerate(letters))))
q = fG2[:2, :2, :2]
P("    G2 with the letter 1 dropped: the largest constant left is %.0f : x and p commute, which is G1. To forget the order is such a translation." % np.abs(q).max())

# ---------------------------------------------------------------- two languages on one frame (the model of Section 3.6, harmonic)
P("B5. Two languages on one frame (the harmonic model of text). ln Z(u) - ln Z(0) = (1/2) U G U, G = (precision of the walk + c)^(-1).")
d, T = 2, 6
def half_UGU(Dm, c, P0, U):
    """Frame of d coordinates, T words. Walk: s_1 with covariance P0, steps with covariance 2 D. Potential -(1/2) s c s at every word."""
    L = np.zeros((T * d, T * d)); Q = np.linalg.inv(2 * Dm); blk = lambda t: slice(t * d, (t + 1) * d)
    L[blk(0), blk(0)] += np.linalg.inv(P0)
    for t in range(T - 1):
        L[blk(t), blk(t)] += Q; L[blk(t + 1), blk(t + 1)] += Q; L[blk(t), blk(t + 1)] -= Q; L[blk(t + 1), blk(t)] -= Q
    L += np.kron(np.eye(T), c); u = U.ravel()
    return 0.5 * u @ np.linalg.solve(L, u)
spd = lambda: (lambda a: a @ a.T + 0.5 * np.eye(d))(rng.normal(size=(d, d)))
Dm, c, P0, U = spd() * 0.3, spd(), spd(), rng.normal(size=(T, d))
Am = rng.normal(size=(d, d)); Ai = np.linalg.inv(Am)
v1 = half_UGU(Dm, c, P0, U); v2 = half_UGU(Am @ Dm @ Am.T, Ai.T @ c @ Ai, Am @ P0 @ Am.T, U @ Ai)
P("    language 1: %.10f ; language 2, frame s' = A s, vectors u' = A^(-T) u, walk and potential carried along: %.10f ; difference %.1e" % (v1, v2, abs(v1 - v2)))
v3 = half_UGU(Dm, c, P0, U @ Ai)
P("    the vectors changed and the walk and the potential kept: %.10f : a different text. The freedom left is the maps A that keep D and c." % v3)
Dm2, c2 = 0.3 * np.eye(d), 1.2 * np.eye(d); th = 0.7; O = R(th)
P("    with D and c the same in every direction, a rotation of the vectors by 0.7 rad: %.10f against %.10f (difference %.1e): any rotation is a dictionary."
  % (half_UGU(Dm2, c2, np.eye(d), U), half_UGU(Dm2, c2, np.eye(d), U @ O.T), abs(half_UGU(Dm2, c2, np.eye(d), U) - half_UGU(Dm2, c2, np.eye(d), U @ O.T))))

here = os.path.dirname(os.path.abspath(__file__))
open(os.path.join(here, "check_grammar_maps_results.txt"), "w").write("\n".join(out) + "\n")
