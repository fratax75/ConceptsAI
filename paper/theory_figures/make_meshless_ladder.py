"""
The meshless ladder on the record: neighbourhoods against the dimension, and the solve in the ordering of the scales (Section 4.1, working).

Uses make_meshless_test.py (the precision of the prior in the approximation of Vecchia on the maximin ordering, the graph field term, the pinning).
  accuracy N B CAP RHO  the field (omega = 0) against the exact posterior mean of the Gaussian process at 500 new contexts; nonzeros per node.
  solve N B LEN         iterations of conjugate gradients with (a) the diagonal and (b) the incomplete factorisation of the whole precision in
                        the reverse maximin ordering (fine to coarse, no pivoting, drop 1e-3, fill 3), against B; LEN the correlation length of the prior.
"""
import sys, time, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import spilu, LinearOperator, cg
src = open('make_meshless_test.py').read().split('if __name__')[0]
def load(cap, rho, length):
    s = src.replace('LEN, RHO, S = 0.5, 4.0, 0.02', f'LEN, RHO, S = {length}, {rho}, 0.02')
    s = s.replace('if len(c) > 150: c = c[np.argsort(np.linalg.norm(Xo[c] - Xo[k], axis=1))[:150]]', f'if len(c) > {cap}: c = c[np.argsort(np.linalg.norm(Xo[c] - Xo[k], axis=1))[:{cap}]]')
    g = {}; exec(s, g); return g
def accuracy(N, B, cap, rho):
    g = load(cap, rho, 0.5); rng = np.random.default_rng(0); Xs = rng.uniform(-1, 1, (B, N)); Xq = rng.uniform(-1, 1, (500, N)); S = g['S']
    F = g['response'](Xs) + S * rng.standard_normal(B); X = np.r_[Xs, Xq]
    t = time.time(); Q = g['vecchia_precision'](X); tq = time.time() - t
    A = (Q + sp.diags(np.r_[np.full(B, 1 / S ** 2), np.zeros(500)])).tocsc(); u = sp.linalg.spsolve(A, np.r_[F / S ** 2, np.zeros(500)])
    m = g['matern52']; Kss = m(np.linalg.norm(Xs[:, None] - Xs[None], axis=2)); Kqs = m(np.linalg.norm(Xq[:, None] - Xs[None], axis=2))
    ex = Kqs @ np.linalg.solve(Kss + S ** 2 * np.eye(B), F); r = g['response'](Xq)
    print(f"accuracy N={N} B={B} cap={cap:4d} rho={rho}: nonzeros per node {Q.nnz/len(X):6.0f} | difference to exact {np.linalg.norm(u[B:]-ex)/np.linalg.norm(ex):.1e} | error {np.mean((u[B:]-r)**2):.2e} vs exact {np.mean((ex-r)**2):.2e} | factor {tq:5.1f} s", flush=True)
def solve(N, B, length):
    g = load(150, 4.0, length); rng = np.random.default_rng(1); M = 1000; S = g['S']
    Xs = rng.uniform(-1, 1, (B, N)); Xq = rng.uniform(-1, 1, (M, N)); F = g['response'](Xs) + S * rng.standard_normal(B); X = np.r_[Xs, Xq]; n = len(X)
    t = time.time(); Q = g['vecchia_precision'](X); tq = time.time() - t
    A = (Q + g['graph_laplacian'](X) + sp.diags(np.r_[np.full(B, 1 / S ** 2), np.zeros(M)])).tocsr(); rhs = np.r_[F / S ** 2, np.zeros(M)]
    order, _ = g['maximin'](X); rev = order[::-1]; Ap = A[rev][:, rev].tocsc(); bp = rhs[rev]
    out = []
    dg = Ap.diagonal(); Md = LinearOperator(Ap.shape, matvec=lambda v: v / dg)
    for name, Mp, ts in (("diagonal", Md, 0.0),):
        cnt = [0]; t = time.time(); cg(Ap, bp, rtol=1e-8, maxiter=20000, M=Mp, callback=lambda x: cnt.__setitem__(0, cnt[0] + 1)); out.append((name, cnt[0], ts, time.time() - t))
    from ichol_ordered import ichol0
    t = time.time(); apply, shift = ichol0(Ap.tocsr()); ts = time.time() - t
    Mi = LinearOperator(Ap.shape, matvec=apply); cnt = [0]; t = time.time(); cg(Ap, bp, rtol=1e-8, maxiter=20000, M=Mi, callback=lambda x: cnt.__setitem__(0, cnt[0] + 1))
    out.append(("ordered incomplete Cholesky", cnt[0], ts, time.time() - t)); fill = shift
    print(f"solve N={N} length={length} B={B:5d} nodes={n:5d}: prior factor {tq:5.1f} s, nonzeros/node {Q.nnz/n:5.0f} | " + " | ".join(f"{nm}: {it} it, setup {ts:.1f} s, solve {tt:.1f} s" for nm, it, ts, tt in out) + f" | shift {fill:g}", flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "accuracy": accuracy(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]))
    else: solve(int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]))
