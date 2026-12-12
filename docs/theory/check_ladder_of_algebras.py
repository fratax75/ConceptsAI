"""The ladder of algebras of the plane, for docs/theory/concepts_algebra_skills_memory_game.md: at each rung the letters,
the dimension, whether the set closes, the signs of Killing, the number of independent commutators, the derivations, the
number of independent invariants (the index), and the invariants up to degree two, computed on the exact tables of the
concepts (a prototype of the classes Concept and Algebra in Python, two coordinates).

Rungs: the shifts; + the turn (the motions of the plane); + the dilation (the similarities); + the shears (the affine
maps); and, for one coordinate, the Heisenberg algebra (x, p, 1) and degree two.
"""
import os
from itertools import product
from math import comb, factorial

import numpy as np

out = []


def P(s=""):
    print(s)
    out.append(s)


# ---------------------------------------------------------------- tables in n coordinates: key (a_1..a_n, b_1..b_n), x^a p^b
def mul(A, B, n):
    C = {}
    for ka, u in A.items():
        for kb, v in B.items():
            a, b = ka[:n], ka[n:]
            c, d = kb[:n], kb[n:]
            ranges = [range(min(b[i], c[i]) + 1) for i in range(n)]
            for k in product(*ranges):
                factor = 1.0
                for i in range(n):
                    factor *= comb(b[i], k[i]) * factorial(c[i]) / factorial(c[i] - k[i])
                key = tuple(a[i] + c[i] - k[i] for i in range(n)) + tuple(b[i] + d[i] - k[i] for i in range(n))
                C[key] = C.get(key, 0.0) + u * v * factor
    return {k: v for k, v in C.items() if v != 0}


def add(A, B, s=1.0):
    C = dict(A)
    for k, v in B.items():
        C[k] = C.get(k, 0.0) + s * v
    return {k: v for k, v in C.items() if v != 0}


def com(A, B, n):
    return add(mul(A, B, n), mul(B, A, n), -1.0)


def monomial(a, b, c=1.0):
    return {tuple(a) + tuple(b): c}


def vectors(concepts):
    keys = sorted({k for A in concepts for k in A})
    M = np.zeros((len(concepts), len(keys)))
    idx = {k: i for i, k in enumerate(keys)}
    for r, A in enumerate(concepts):
        for k, v in A.items():
            M[r, idx[k]] = v
    return M, keys


def rank(concepts, tol=1e-9):
    if not concepts:
        return 0
    M, _ = vectors(concepts)
    return int(np.linalg.matrix_rank(M, tol=tol * max(1.0, abs(M).max())))


def constants(letters, n):
    """f[k][l][m] by least squares on the letters; the largest remainder."""
    K = len(letters)
    coms = [com(letters[k], letters[l], n) for k in range(K) for l in range(K)]
    M, keys = vectors(letters + coms)
    V, C = M[:K].T, M[K:].T
    F, *_ = np.linalg.lstsq(V, C, rcond=None)
    F[abs(F) < 1e-9] = 0
    remainder = abs(V @ F - C).max()
    return F.T.reshape(K, K, K), remainder


def analyse(name, letters, names, n):
    K = len(letters)
    f, remainder = constants(letters, n)
    P(f"== {name}: letters {names}, dimension {rank(letters)}, closes: {remainder < 1e-9} (remainder {remainder:.1e})")
    ad = np.array([f[k].T for k in range(K)])
    Kf = np.einsum("aij,bji->ab", ad, ad)
    w = np.linalg.eigvalsh((Kf + Kf.T) / 2)
    signs = (int((w > 1e-9).sum()), int((w < -1e-9).sum()), int((abs(w) <= 1e-9).sum()))
    coms = np.array([f[k][l] for k in range(K) for l in range(k + 1, K)])
    derived = int(np.linalg.matrix_rank(coms, tol=1e-9)) if len(coms) else 0
    rows = []
    for a in range(K):
        for b in range(K):
            for k in range(K):
                r = np.zeros((K, K))
                for c in range(K):
                    r[c, k] += f[a, b, c]
                for j in range(K):
                    r[a, j] -= f[j, b, k]
                    r[b, j] -= f[a, j, k]
                rows.append(r.ravel())
    derivations = K * K - int(np.linalg.matrix_rank(np.array(rows), tol=1e-9))
    # the index: K minus the generic rank of the matrix (f_ab^c xi_c): the number of independent invariants
    rng = np.random.default_rng(1)
    index = K - max(int(np.linalg.matrix_rank(np.einsum("abc,c->ab", f, rng.standard_normal(K)), tol=1e-9)) for _ in range(5))
    # the invariants up to degree 2: null space of C -> ([Q_k, C])_k on the span of the products of at most two letters
    one = monomial([0] * n, [0] * n)
    words = [one]
    for Q in letters:
        if rank(words + [Q]) > len(words):
            words.append(Q)
    for Q in letters:
        for R in letters:
            W = mul(Q, R, n)
            if rank(words + [W]) > len(words):
                words.append(W)
    coms_w = [com(Q, W, n) for W in words for Q in letters]
    M, keys = vectors(coms_w)
    B = len(words)
    A = np.zeros((K * len(keys), B))
    for b in range(B):
        for l in range(K):
            A[l * len(keys):(l + 1) * len(keys), b] = M[b * K + l]
    U, S, Vt = np.linalg.svd(A, full_matrices=True)
    r = int((S > 1e-9 * max(S[0], 1e-300)).sum()) if len(S) else 0
    inv_dim = B - r
    P(f"   signs of Killing {signs}; independent commutators {derived}; derivations {derivations}; index (independent invariants) {index};"
      f" invariants up to degree 2: {inv_dim} among {B} products")
    return dict(K=K, signs=signs, derived=derived, derivations=derivations, index=index, inv2=inv_dim, products=B)


# ---------------------------------------------------------------- the plane, two coordinates
n = 2
px, py = monomial([0, 0], [1, 0]), monomial([0, 0], [0, 1])
x, y = monomial([1, 0], [0, 0]), monomial([0, 1], [0, 0])
J = add(mul(x, py, n), mul(y, px, n), -1.0)
D = add(mul(x, px, n), mul(y, py, n))
Sxy, Syx = mul(x, py, n), mul(y, px, n)
Dxy = add(mul(x, px, n), mul(y, py, n), -1.0)  # x p_x - y p_y, the traceless stretch
rows = []
rows.append(analyse("the shifts (G1)", [px, py], ["p_x", "p_y"], n))
rows.append(analyse("+ the turn: the motions of the plane (G3)", [px, py, J], ["p_x", "p_y", "J"], n))
rows.append(analyse("+ the dilation: the similarities", [px, py, J, D], ["p_x", "p_y", "J", "D"], n))
Sxx, Syy = mul(x, px, n), mul(y, py, n)
rows.append(analyse("+ the shears and the stretches: the affine maps", [px, py, Sxx, Sxy, Syx, Syy], ["p_x", "p_y", "x p_x", "x p_y", "y p_x", "y p_y"], n))
P("   (J = x p_y - y p_x and D = x p_x + y p_y are in the span of the four letters x_i p_j)")
# ---------------------------------------------------------------- one coordinate
n = 1
x1, p1, one1 = monomial([1], [0]), monomial([0], [1]), monomial([0], [0])
rows.append(analyse("Heisenberg (G2), one coordinate", [x1, p1, one1], ["x", "p", "1"], n))
rows.append(analyse("degree two, one coordinate", [one1, x1, p1, mul(x1, x1, n), mul(x1, p1, n), mul(p1, p1, n)], ["1", "x", "p", "x^2", "xp", "p^2"], n))

P("")
P("| rung | K | signs of Killing | commutators | derivations | index | invariants up to degree 2 |")
P("|---|---|---|---|---|---|---|")
for name, r in zip(["shifts", "+ turn", "+ dilation", "+ shears (affine)", "Heisenberg x, p, 1", "degree two"], rows):
    P(f"| {name} | {r['K']} | {r['signs']} | {r['derived']} | {r['derivations']} | {r['index']} | {r['inv2']} of {r['products']} products |")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_ladder_of_algebras_results.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")
