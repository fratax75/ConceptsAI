"""
The field on the record, without a grid (Section 4.1 of the main text): the meshless ladder.

Nodes: the B samples and M new contexts, in N components, uniform on [-1, 1]^N. The posterior precision of the field at the nodes is sparse:
   Q = Q_prior + omega G + D,
  Q_prior  the precision of the Gaussian prior (Matern kernel, nu = 5/2, length 0.5, variance 1) in the approximation of Vecchia: the nodes in the
           maximin ordering (coarse to fine, each the farthest from those before it), each conditioned on the earlier nodes within rho times its
           distance to them (rho = 3), Q_prior = B^T D^-1 B with B unit lower triangular; the nested subsets of the ordering are the levels;
  G        the field term, the Laplacian of the graph of the k = 10 nearest neighbours;
  D        the pinning, 1/s^2 at the samples, s = 0.02.
The field is Q^-1 (D F), solved by conjugate gradients preconditioned by smoothed-aggregation algebraic multigrid, to a relative residual 1e-8.
Parts:
  check N B      the field with omega = 0 against the exact posterior mean of the Gaussian process (dense), at the new contexts.
  scale N B      iterations and times: ordering, factor, graph, solve; error on new contexts of the response tanh(3 w.x).
"""
import sys, time, numpy as np, scipy.sparse as sp, pyamg
from scipy.spatial import cKDTree
from scipy.sparse.linalg import cg
LEN, RHO, S = 0.5, 4.0, 0.02
def matern52(r): a = np.sqrt(5) * r / LEN; return (1 + a + a * a / 3) * np.exp(-a)
def maximin(X):
    n = len(X); order = np.empty(n, int); dmin = np.full(n, np.inf); ell = np.empty(n)
    i = int(np.argmin(np.linalg.norm(X - X.mean(0), axis=1))); 
    for k in range(n):
        order[k] = i; ell[k] = dmin[i] if k > 0 else np.inf
        d = np.linalg.norm(X - X[i], axis=1); dmin = np.minimum(dmin, d); dmin[order[:k + 1]] = -1; i = int(np.argmax(dmin))
    return order, ell
def vecchia_precision(X):
    n = len(X); order, ell = maximin(X); Xo = X[order]; ell[0] = np.inf
    tree = cKDTree(Xo); rows, cols, vals = [], [], []; Dinv = np.empty(n)
    for k in range(n):
        if k == 0: c = np.array([], int)
        else:
            c = np.array(tree.query_ball_point(Xo[k], RHO * ell[k]), int); c = c[c < k]
            if len(c) > 150: c = c[np.argsort(np.linalg.norm(Xo[c] - Xo[k], axis=1))[:150]]
        if len(c):
            Kcc = matern52(np.linalg.norm(Xo[c][:, None] - Xo[c][None], axis=2)) + 1e-10 * np.eye(len(c)); kc = matern52(np.linalg.norm(Xo[c] - Xo[k], axis=1))
            b = np.linalg.solve(Kcc, kc); var = 1.0 - kc @ b
            rows += [k] * len(c); cols += list(c); vals += list(-b)
        else: var = 1.0
        Dinv[k] = 1.0 / max(var, 1e-12)
    Bm = sp.csr_matrix((vals, (rows, cols)), shape=(n, n)) + sp.eye(n)
    Qo = (Bm.T @ sp.diags(Dinv) @ Bm).tocsr(); inv = np.empty(n, int); inv[order] = np.arange(n)
    return Qo[inv][:, inv].tocsr()                         # back to the original order of the nodes
def graph_laplacian(X, k=10):
    n = len(X); _, idx = cKDTree(X).query(X, k=k + 1); I = np.repeat(np.arange(n), k); J = idx[:, 1:].ravel()
    W = sp.csr_matrix((np.ones(len(I)), (I, J)), shape=(n, n)); W = ((W + W.T) > 0).astype(float)
    return (sp.diags(np.asarray(W.sum(1)).ravel()) - W).tocsr()
PREC = "diag"
def solve(Q, rhs):
    t = time.time()
    if PREC == "amg":
        ml = pyamg.smoothed_aggregation_solver(Q, max_coarse=100); M = ml.aspreconditioner(cycle="V"); nlev = len(ml.levels)
    elif PREC == "diag":                                    # the diagonal of the precision
        from scipy.sparse.linalg import LinearOperator
        dg = Q.diagonal(); M = LinearOperator(Q.shape, matvec=lambda v: v / dg); nlev = 0
    else:                                                   # incomplete factorisation of the whole sparse precision (prior + field term + pinning)
        from scipy.sparse.linalg import spilu, LinearOperator
        il = spilu(Q.tocsc(), drop_tol=1e-5, fill_factor=20); M = LinearOperator(Q.shape, matvec=il.solve); nlev = 0
    ts = time.time() - t
    cnt = [0]
    def cb(x): cnt[0] += 1
    t = time.time(); u, info = cg(Q, rhs, rtol=1e-8, maxiter=20000, M=M, callback=cb); return u, cnt[0], ts, time.time() - t, nlev
def response(X): return np.tanh(3 * X.sum(1) / np.sqrt(X.shape[1]))
def check(N, B):
    rng = np.random.default_rng(0); Xs = rng.uniform(-1, 1, (B, N)); Xq = rng.uniform(-1, 1, (500, N)); F = response(Xs) + S * rng.standard_normal(B)
    X = np.r_[Xs, Xq]; n = len(X); Q = vecchia_precision(X); D = sp.diags(np.r_[np.full(B, 1 / S ** 2), np.zeros(len(Xq))])
    u, it, ts, tsol, lev = solve((Q + D).tocsr(), np.r_[F / S ** 2, np.zeros(len(Xq))])
    Kss = matern52(np.linalg.norm(Xs[:, None] - Xs[None], axis=2)); Kqs = matern52(np.linalg.norm(Xq[:, None] - Xs[None], axis=2))
    exact = Kqs @ np.linalg.solve(Kss + S ** 2 * np.eye(B), F)
    print(f"check N={N} B={B}: difference to the exact posterior mean {np.linalg.norm(u[B:] - exact) / np.linalg.norm(exact):.1e} | error on new contexts meshless {np.mean((u[B:]-response(Xq))**2):.2e}, exact {np.mean((exact-response(Xq))**2):.2e} | CG {it} it", flush=True)
def scale(N, B, omega=1.0):
    rng = np.random.default_rng(1); M = 1000; Xs = rng.uniform(-1, 1, (B, N)); Xq = rng.uniform(-1, 1, (M, N)); F = response(Xs) + S * rng.standard_normal(B)
    X = np.r_[Xs, Xq]; n = len(X)
    t = time.time(); Q = vecchia_precision(X); tq = time.time() - t
    t = time.time(); G = graph_laplacian(X); tg = time.time() - t
    D = sp.diags(np.r_[np.full(B, 1 / S ** 2), np.zeros(M)])
    u, it, ts, tsol, lev = solve((Q + omega * G + D).tocsr(), np.r_[F / S ** 2, np.zeros(M)])
    print(f"scale N={N} B={B:6d} nodes={n:6d}: prior factor {tq:6.1f} s, nnz/node {Q.nnz/n:5.1f} | graph {tg:4.1f} s | preconditioner setup {ts:4.1f} s | CG {it:4d} it {tsol:5.1f} s | error {np.mean((u[B:]-response(Xq))**2):.2e}", flush=True)
if __name__ == "__main__":
    {"check": check, "scale": scale}[sys.argv[1]](int(sys.argv[2]), int(sys.argv[3]))
