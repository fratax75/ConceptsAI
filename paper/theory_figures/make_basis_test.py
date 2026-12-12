"""
The choice of the polynomials (Section 4 of the main text; SI, Section "The choice of the polynomials").

A context of two Gaussian components, F = tanh(2 x1) cos(x2) with a noise of standard deviation 0.02, B = 4000 samples, new samples drawn from the same distribution.
The polynomials of total degree d = 4 and 8 in the two components (15 and 45 functions) are written in three bases of the same space:
the power series, the Chebyshev polynomials on [-4, 4] and the Hermite polynomials, orthogonal for the Gaussian distribution of the context.
Printed for each basis: the condition number of the metric gamma = <f f>, and the median, mean and largest squared error of the least-squares prediction on new samples.
"""
import numpy as np
from numpy.polynomial import hermite_e as He, chebyshev as Ch
rng = np.random.default_rng(0); B = 4000
F = lambda X: np.tanh(2 * X[:, 0]) * np.cos(X[:, 1])
X = rng.standard_normal((B, 2)); y = F(X) + 0.02 * rng.standard_normal(B)
Xt = rng.standard_normal((20000, 2)); Ft = F(Xt)
for d in (4, 8):
    idx = [(i, j) for i in range(d + 1) for j in range(d + 1) if i + j <= d]
    def design(X, kind):
        e = np.eye(d + 1); cols = []
        for i, j in idx:
            if kind == "power":     cols.append(X[:, 0] ** i * X[:, 1] ** j)
            if kind == "chebyshev": cols.append(Ch.chebval(X[:, 0] / 4, e[i]) * Ch.chebval(X[:, 1] / 4, e[j]))
            if kind == "hermite":   cols.append(He.hermeval(X[:, 0], e[i]) * He.hermeval(X[:, 1], e[j]))
        return np.stack(cols, 1)
    for kind in ("power", "chebyshev", "hermite"):
        A = design(X, kind); c = np.linalg.lstsq(A, y, rcond=None)[0]; err = (design(Xt, kind) @ c - Ft) ** 2
        print(f"degree {d} ({len(idx)} functions), {kind:9s}: condition number of the metric {np.linalg.cond(A.T @ A / B):.1e};  "
              f"squared error on new samples: median {np.median(err):.2e}, mean {np.mean(err):.2e}, largest {np.max(err):.1e}")
