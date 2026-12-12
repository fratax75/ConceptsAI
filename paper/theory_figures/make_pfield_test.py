"""
The minimal theory of Section 4.1: the field of exponent alpha on the samples (main text, Eqs. (13)-(18)).

The field lives on the nodes of a graph: the B samples, with responses, and M new contexts, drawn from the same distribution, where it is predicted.
Each node is joined to its k nearest neighbours (k = 10 + 2N), and the neighbours of a node are draws from the neighbourhood that it stands for,
so that the cloud average <|xi_a d^a F|^alpha> of Eq. (15) is, to the first order, the average of |F_j - F_i|^alpha over the neighbours, up to a
constant absorbed in the temperature. The functional of Eq. (16) becomes
   U(u) = 1/(a_r B) sum_t |F_t - u_t|^a_r + omega/(alpha E) sum_edges |u_j - u_i|^alpha ,
with a_r = alpha (the functional of the text) or a_r = 2 (the variant with a quadratic error on the record, which the coupling of the exact
cloud average suggests near the fit). U is convex and minimised by L-BFGS from the average of the responses.
Parts:
  wellposed  N, alpha: B = 30 samples of the ridge, M new contexts with M = 500, 2000, 8000; the error on new contexts and the spread
             of the field over them. For alpha <= N the field degenerates as M grows (spikes at the samples on a flat background).
  case       N noise FUNC B: alpha in {2, N+1, N+2} (alpha = 2 also for N = 1) and omega on a grid, chosen by five-fold cross-validation
             on the samples (squared error of the samples left out); compared with nearest-neighbour regression (k by cross-validation) and
             with a Gaussian process of Matern kernel (nu = 2.5, length and noise by the evidence). Error on new contexts against the response
             without noise, medians over the records.
Contexts uniform on [-1, 1]^N. Responses: ridge tanh(3 w.x), w = (1, ..., 1)/sqrt(N); cone |x|; bump exp(-2 |x|^2).
"""
import sys, time, numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize
FUN = {"ridge": lambda X: np.tanh(3 * X.sum(1) / np.sqrt(X.shape[1])), "cone": lambda X: np.linalg.norm(X, axis=1),
       "bump": lambda X: np.exp(-2 * (X ** 2).sum(1))}
def graph(X, k):
    _, idx = cKDTree(X).query(X, k=k + 1); I = np.repeat(np.arange(len(X)), k); J = idx[:, 1:].ravel()
    E = np.unique(np.sort(np.c_[I, J], 1), axis=0); return E[:, 0], E[:, 1]
def solve(I, J, lab, F, n, alpha, omega, ar, u0):
    B = len(lab); Ecount = len(I)
    def f(u):
        r = u[lab] - F; d = u[J] - u[I]
        val = np.sum(np.abs(r) ** ar) / (ar * B) + omega / (alpha * Ecount) * np.sum(np.abs(d) ** alpha)
        g = np.zeros(n); np.add.at(g, lab, np.abs(r) ** (ar - 2) * r / B)
        gd = omega / Ecount * np.abs(d) ** (alpha - 2) * d; np.add.at(g, J, gd); np.add.at(g, I, -gd)
        return val, g
    res = minimize(f, u0, jac=True, method="L-BFGS-B", options={"maxiter": 3000, "maxcor": 20, "ftol": 1e-15, "gtol": 1e-12})
    return res.x
def wellposed(N, alpha):
    rng = np.random.default_rng(7); B = 30; Xl = rng.uniform(-1, 1, (B, N)); F = FUN["ridge"](Xl); k = 10 + 2 * N
    out = []
    for M in (500, 2000, 8000):
        Xq = rng.uniform(-1, 1, (M, N)); X = np.r_[Xl, Xq]; I, J = graph(X, k); lab = np.arange(B)
        best = None
        for om in 10.0 ** np.arange(-4, 4.1, 1.0):
            u = solve(I, J, lab, F, len(X), alpha, om, alpha, np.full(len(X), F.mean()))
            e = np.mean((u[B:] - FUN["ridge"](Xq)) ** 2); sp = np.std(u[B:])
            if best is None or e < best[0]: best = (e, sp, om)
        out.append(best)
    print(f"N={N} alpha={alpha}: best error on new contexts for M = 500, 2000, 8000: " + ", ".join(f"{e:.3f}" for e, s, o in out)
          + " | spread of the field: " + ", ".join(f"{s:.3f}" for e, s, o in out) + f" | spread of the response {np.std(FUN['ridge'](rng.uniform(-1,1,(20000,N)))):.3f}", flush=True)
def cv_field(Xl, F, Xq, N, alphas, ar_mode, rng):
    B = len(Xl); X = np.r_[Xl, Xq]; n = len(X); k = 10 + 2 * N; I, J = graph(X, k)
    folds = np.array_split(rng.permutation(B), 5); omegas = 10.0 ** np.arange(-4, 4.1, 1.0); best = (np.inf, None, None)
    for a in alphas:
        ar = a if ar_mode == "same" else 2.0
        for om in omegas:
            err = 0.0
            for fo in folds:
                keep = np.setdiff1d(np.arange(B), fo)
                u = solve(I, J, keep, F[keep], n, a, om, ar, np.full(n, F[keep].mean())); err += np.sum((u[fo] - F[fo]) ** 2)
            if err < best[0]: best = (err, a, om)
    a, om = best[1], best[2]; ar = a if ar_mode == "same" else 2.0
    u = solve(I, J, np.arange(B), F, n, a, om, ar, np.full(n, F.mean())); return u[B:], a, om
def knn_cv(Xl, F, Xq, rng):
    folds = np.array_split(rng.permutation(len(Xl)), 5); best = (np.inf, 1)
    for k in (1, 2, 3, 5, 8, 12, 20):
        e = 0.0
        for fo in folds:
            keep = np.setdiff1d(np.arange(len(Xl)), fo); _, idx = cKDTree(Xl[keep]).query(Xl[fo], k=k)
            e += np.sum((F[keep][idx.reshape(len(fo), -1)].mean(1) - F[fo]) ** 2)
        if e < best[0]: best = (e, k)
    _, idx = cKDTree(Xl).query(Xq, k=best[1]); return F[idx.reshape(len(Xq), -1)].mean(1)
def gp(Xl, F, Xq):
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import Matern, WhiteKernel, ConstantKernel
    ker = ConstantKernel(1.0) * Matern(length_scale=0.5, nu=2.5) + WhiteKernel(1e-3, (1e-8, 1e0))
    g = GaussianProcessRegressor(ker, normalize_y=True, n_restarts_optimizer=2, random_state=0).fit(Xl, F); return g.predict(Xq)
def case(N, noise, name, B, nrep):
    rng = np.random.default_rng(abs(hash((N, noise, name, B))) % 2 ** 32); M = 1000
    alphas = [2.0, N + 1.0, N + 2.0] if N > 1 else [2.0, 3.0]
    res = []
    for rep in range(nrep):
        Xl = rng.uniform(-1, 1, (B, N)); F = FUN[name](Xl) + noise * rng.standard_normal(B); Xq = rng.uniform(-1, 1, (M, N)); ft = FUN[name](Xq)
        us, a_s, o_s = cv_field(Xl, F, Xq, N, alphas, "same", rng); uq, a_q, o_q = cv_field(Xl, F, Xq, N, alphas, "quad", rng)
        res.append([np.mean((us - ft) ** 2), np.mean((uq - ft) ** 2), np.mean((knn_cv(Xl, F, Xq, rng) - ft) ** 2), np.mean((gp(Xl, F, Xq) - ft) ** 2), a_s, a_q])
    r = np.median(np.array(res), 0)
    print(f"N={N} noise {noise:.2f} {name:5s} B={B:5d}: field |r|^a {r[0]:.2e} (alpha {r[4]:.0f}) | field r^2 {r[1]:.2e} (alpha {r[5]:.0f}) | kNN {r[2]:.2e} | GP Matern {r[3]:.2e}", flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "wellposed": wellposed(int(sys.argv[2]), float(sys.argv[3]))
    else: case(int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6]))
