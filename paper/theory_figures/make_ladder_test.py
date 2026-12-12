"""
The time of learning against the number of samples (Section 4.1 of the main text, Eqs. (18)-(19)): one-level iterations and the multilevel ladder.

Two components, contexts uniform on [-1, 1]^2, B samples of tanh(4(x1+x2)), on a grid of n x n nodes over [-1.25, 1.25]^2 with n chosen so that there are
about four nodes per sample spacing (n^2 ~ 16 B * (2.5/2)^2): the problem grows with the record. The field equation, Eq. (19), with uniform clouds,
   [ w L + lam L^m + (1/B) A^T A ] u = (1/B) A^T F,
L the discrete Laplacian with Dirichlet margins, A the bilinear interpolation to the samples, w = Sigma p_bar (the clouds), lam = w (the prior at
the strength of the field term, in units of the cloud), degree m = 1, 2, 3. Solved to a relative residual of 1e-8 by:
  descent   the motion of Eq. (18), steepest descent with the optimal step (iterations capped at 20000);
  CG        conjugate gradients, the best one-level iteration;
  AMG-CG    conjugate gradients preconditioned by smoothed-aggregation algebraic multigrid (pyamg), one V-cycle per iteration.
Printed: the number of iterations and the time.
"""
import sys, time, numpy as np, scipy.sparse as sp, pyamg
OMEGA = 1.0                                                                           # the temperature
from scipy.sparse.linalg import cg, LinearOperator
def build(B, m, rng):
    Lb = 1.25; n = int(np.ceil(np.sqrt(16 * B) * Lb)); h = 2 * Lb / (n + 1)
    D = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n, n)) / h ** 2; I = sp.eye(n); L = (sp.kron(D, I) + sp.kron(I, D)).tocsr()
    X = rng.uniform(-1, 1, (B, 2)); F = np.tanh(4 * X.sum(1))
    g = -Lb + h * np.arange(1, n + 1); fx = (X[:, 0] - g[0]) / h; fy = (X[:, 1] - g[0]) / h; i = fx.astype(int); j = fy.astype(int); a = fx - i; b = fy - j
    rows = np.repeat(np.arange(B), 4); cols = np.stack([i * n + j, (i + 1) * n + j, i * n + j + 1, (i + 1) * n + j + 1], 1).ravel()
    vals = np.stack([(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b], 1).ravel(); A = sp.csr_matrix((vals, (rows, cols)), shape=(B, n * n))
    w = (4.0 / B) / (4 * np.pi) * 0.25; Lm = L
    for _ in range(m - 1): Lm = (Lm @ L).tocsr()
    K = (OMEGA * h * h * (w * L + w * Lm) + (A.T @ A) / B).tocsr(); rhs = (A.T @ F) / B      # field and prior terms are integrals (cell area h^2), the error on the record a sum
    build.A = A; build.w = w; build.h = h
    return K, rhs, n
def run(m, B):
    rng = np.random.default_rng(1); K, rhs, n = build(B, m, rng); nr = np.linalg.norm(rhs); out = {}
    # steepest descent
    t = time.time(); u = np.zeros_like(rhs); r = rhs.copy(); it = 0
    while np.linalg.norm(r) > 1e-8 * nr and it < 20000:
        Kr = K @ r; s = (r @ r) / (r @ Kr); u += s * r; r -= s * Kr; it += 1
    out["descent"] = (it, time.time() - t)
    cnt = [0]
    def cb(x): cnt[0] += 1
    t = time.time(); cg(K, rhs, rtol=1e-8, maxiter=100000, callback=cb); out["CG"] = (cnt[0], time.time() - t)
    t = time.time(); ml = pyamg.smoothed_aggregation_solver(K, max_coarse=50); M = ml.aspreconditioner(cycle="V"); setup = time.time() - t
    cnt[0] = 0; t = time.time(); cg(K, rhs, rtol=1e-8, maxiter=10000, M=M, callback=cb); out["AMG-CG"] = (cnt[0], time.time() - t + setup, len(ml.levels))
    d = out["descent"]; c = out["CG"]; a = out["AMG-CG"]
    print(f"m={m} B={B:6d} nodes={n*n:7d}: descent {d[0]:6d}{'+' if d[0]>=20000 else ' '} it ({d[1]:6.1f} s) | CG {c[0]:5d} it ({c[1]:5.1f} s) | AMG-CG {a[0]:3d} it ({a[1]:5.1f} s, {a[2]} levels)", flush=True)


def run_spectral(m, B, check=False):
    """CG preconditioned by the exact inverse of the part with constant coefficients: the field and prior terms with the uniform clouds, and
    the pinning at the samples replaced by its average over the grid; diagonal in the sine basis of the grid with Dirichlet margins."""
    from scipy.fft import dstn, idstn
    rng = np.random.default_rng(1); K, rhs, n = build(B, m, rng); A, w, h = build.A, build.w, build.h
    k = np.arange(1, n + 1); mu1 = 4 / h ** 2 * np.sin(k * np.pi / (2 * (n + 1))) ** 2; MU = mu1[:, None] + mu1[None, :]
    cbar = np.asarray(A.multiply(A).sum()) / B / (n * n)                     # the average over the nodes of the pinning (1/B) A^T A
    eig = OMEGA * h * h * (w * MU + w * MU ** m) + cbar
    def prec(v):
        V = v.reshape(n, n); return idstn(dstn(V, type=1, norm="ortho") / eig, type=1, norm="ortho").ravel()
    M = LinearOperator(K.shape, matvec=prec)
    cnt = [0]
    def cb(x): cnt[0] += 1
    t = time.time(); u, info = cg(K, rhs, rtol=1e-8, maxiter=20000, M=M, callback=cb); el = time.time() - t
    msg = ""
    if check:
        from scipy.sparse.linalg import spsolve
        ud = spsolve(K.tocsc(), rhs); msg = f" | difference to the direct solve {np.linalg.norm(u-ud)/np.linalg.norm(ud):.1e}"
    print(f"m={m} omega={OMEGA:g} B={B:6d} nodes={n*n:7d}: spectral-CG {cnt[0]:5d} it ({el:5.1f} s){msg}", flush=True)
if __name__ == "__main__":
    if len(sys.argv) > 4: OMEGA = float(sys.argv[4])
    if len(sys.argv) > 3 and sys.argv[3] in ("spectral", "check"): run_spectral(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3] == "check")
    else: run(int(sys.argv[1]), int(sys.argv[2]))
