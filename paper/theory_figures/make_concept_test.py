"""
Learning the concept against learning the examples (Section 5, prediction by alignment): the samples needed to reach an accuracy, against the number N of components of the context.

Lawful responses: an orbit of two commuting generators acting on a four-dimensional representation, F(x) = c^T exp(x_k Q^k) w0, which is two plane waves,
  F(x) = a1 cos(om1.x) + b1 sin(om1.x) + a2 cos(om2.x) + b2 sin(om2.x),   x in [-1, 1]^N,
with frequency vectors om1, om2 of norm 6 in random directions (about two oscillations across the domain along each), the four amplitudes normal; unit variance after normalisation;
labels with an error of variance 1e-4 of the variance. A generic response for contrast: a Gaussian field of Matern smoothness 5/2 and correlation length 0.25 (misspecified for the concept).
Two learners on the same B labelled samples:
  the field     Section 4: Gaussian-process regression with a Matern 5/2 prior, its length, variance and noise by the evidence (scikit-learn), the posterior mean;
  the concept   the generators by the evidence of the same samples: the frequencies by alignment, the matched filter |sum_t F_t e^{-i om.x_t}|^2 maximised over 20000 random candidate
                frequencies, the strongest wave subtracted and the second found the same way, then all 2N frequencies refined jointly by least squares with the amplitudes solved
                linearly at each step (variable projection), five starts kept by their residual.
Measured: the error on 2000 new contexts relative to the variance, median of two draws, for B from 10 to 1280 (field) and 10 to 160 (concept), N = 1, 2, 3, 4; and the B at which each
learner first reaches an error of 1e-2 (and 1e-3). Output: concept_test_results.txt.
Usage: python3 make_concept_test.py
"""
import numpy as np, time, warnings
from scipy.optimize import least_squares
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel, WhiteKernel
warnings.filterwarnings("ignore")
out = []; t0 = time.time()
def lawful(N, rng):
    oms = [6.0 * (lambda u: u / np.linalg.norm(u))(rng.standard_normal(N)) for _ in range(2)]; amp = rng.standard_normal(4)
    def F(X): return amp[0] * np.cos(X @ oms[0]) + amp[1] * np.sin(X @ oms[0]) + amp[2] * np.cos(X @ oms[1]) + amp[3] * np.sin(X @ oms[1])
    return F
def generic(N, rng, ell=0.25, nfeat=3000):                                    # a Matern-5/2 field by random Fourier features (Student-t spectral density, nu = 5/2)
    nu = 2.5; W = rng.standard_normal((nfeat, N)) / ell * np.sqrt(nu / rng.gamma(nu, 1.0, nfeat))[:, None]; b = rng.uniform(0, 2 * np.pi, nfeat); c = rng.standard_normal(nfeat)
    def F(X): return np.sqrt(2.0 / nfeat) * np.cos(X @ W.T + b) @ c
    return F
def design(X, oms): return np.column_stack([f(X @ om) for om in oms for f in (np.cos, np.sin)])
def fit_concept(X, y, rng, K=2, ncand=20000, starts=5):
    N = X.shape[1]; best = None
    for st in range(starts):
        oms = []; r = y.copy()
        for _ in range(K):                                                    # alignment: the matched filter over candidate frequencies
            cand = rng.uniform(-10, 10, (ncand, N)); P = np.abs(np.exp(-1j * X @ cand.T).T @ r) ** 2
            om = cand[np.argmax(P)]; oms.append(om); A = design(X, oms); coef = np.linalg.lstsq(A, y, rcond=None)[0]; r = y - A @ coef
        def res(th):
            A = design(X, list(th.reshape(K, N))); coef = np.linalg.lstsq(A, y, rcond=None)[0]; return A @ coef - y
        sol = least_squares(res, np.concatenate(oms), method="lm" if len(y) >= 2 * K * N else "trf", max_nfev=400)
        if best is None or sol.cost < best[0]: best = (sol.cost, sol.x)
    oms = list(best[1].reshape(K, N)); A = design(X, oms); coef = np.linalg.lstsq(A, y, rcond=None)[0]
    return lambda Xq: design(Xq, oms) @ coef
def fit_field(X, y):
    N = X.shape[1]; k = ConstantKernel(1.0) * Matern(length_scale=np.full(N, 0.3), nu=2.5, length_scale_bounds=(1e-3, 1e2)) + WhiteKernel(1e-4, (1e-8, 1e-1))
    gp = GaussianProcessRegressor(kernel=k, normalize_y=True, n_restarts_optimizer=0, random_state=0).fit(X, y); return gp.predict
Bf = [10, 20, 40, 80, 160, 320, 640, 1280]; Bc = [10, 15, 20, 30, 40, 60, 80, 120, 160]
def curve(kind, N, learner, Bs, draws=2):
    errs = np.zeros((draws, len(Bs)))
    for d in range(draws):
        rng = np.random.default_rng(1000 * N + d); F = lawful(N, rng) if kind == "lawful" else generic(N, rng)
        Xq = rng.uniform(-1, 1, (2000, N)); Fq = F(Xq); sd = Fq.std(); Fq = Fq / sd
        Xall = rng.uniform(-1, 1, (Bs[-1], N)); yall = F(Xall) / sd + 1e-2 * rng.standard_normal(Bs[-1])
        for j, B in enumerate(Bs):
            pred = fit_field(Xall[:B], yall[:B]) if learner == "field" else fit_concept(Xall[:B], yall[:B], rng)
            errs[d, j] = np.mean((pred(Xq) - Fq) ** 2)
            print(f"      {kind} N={N} {learner} draw {d} B={B}: {errs[d, j]:.1e} ({time.time() - t0:.0f} s)", flush=True)
    return np.median(errs, 0)
def first(Bs, e, tol):
    i = np.where(e <= tol)[0]; return Bs[i[0]] if len(i) else None
for kind, Ns in (("lawful", (1, 2, 3, 4)), ("generic", (2,))):
    for N in Ns:
        ec = curve(kind, N, "concept", Bc); ef = curve(kind, N, "field", Bf if not (kind == "lawful" and N >= 3) else Bf)
        out.append(f"{kind} response, N={N}: concept errors " + " ".join(f"{x:.1e}" for x in ec) + f"  (B = {Bc})")
        out.append(f"{kind} response, N={N}: field   errors " + " ".join(f"{x:.1e}" for x in ef) + f"  (B = {Bf})")
        out.append(f"   B to reach 1e-2: concept {first(Bc, ec, 1e-2)}, field {first(Bf, ef, 1e-2)};  to reach 1e-3: concept {first(Bc, ec, 1e-3)}, field {first(Bf, ef, 1e-3)}  ({time.time() - t0:.0f} s)")
        print("\n".join(out[-3:]), flush=True)
open("concept_test_results.txt", "w").write("\n".join(out))
