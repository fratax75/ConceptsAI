"""The evidence with the unknowns integrated out, and the count of the unknowns (Section 3.3).
Model: y = X a + noise of unit variance, a of d numbers with a Gaussian prior of variance tau^2. Everything is in closed form.
 1. L_n - ( L[a_hat] - (d/2) ln B ) does not grow with the number of samples B (the method of Laplace).
 2. Data made with 2 unknowns, learners with n = 1..5: the best evidence L[a_hat] grows with n; the integrated evidence L_n is largest at n = 2.
"""
import numpy as np
rng = np.random.default_rng(1); tau = 3.0; out = []
def P(s): print(s); out.append(s)
def both(X, y):
    B, d = X.shape; G = X.T @ X; a = np.linalg.solve(G, X.T @ y); r = y - X @ a
    Lhat = -0.5 * B * np.log(2 * np.pi) - 0.5 * r @ r
    A = np.eye(d) + tau**2 * G; Xy = X.T @ y                      # y ~ N(0, 1 + tau^2 X X^T): determinant lemma and Woodbury
    Ln = -0.5 * B * np.log(2 * np.pi) - 0.5 * np.linalg.slogdet(A)[1] - 0.5 * (y @ y - tau**2 * Xy @ np.linalg.solve(A, Xy))
    return Lhat, Ln
P("1. L_n - (L[a_hat] - (d/2) ln B), d = 3, for B = 10^2 .. 10^6:")
a0 = np.array([1.0, -0.5, 0.3]); row = []
for B in [10**2, 10**3, 10**4, 10**5, 10**6]:
    X = rng.normal(size=(B, 3)); y = X @ a0 + rng.normal(size=B); Lh, Ln = both(X, y); row.append(Ln - (Lh - 1.5 * np.log(B)))
P("   " + "  ".join("%.3f" % v for v in row) + "   (the terms left: ln p(a_hat) + (d/2) ln 2 pi - (1/2) ln det J = %.3f for J = 1)" % (-0.5 * a0 @ a0 / tau**2 - 3 * np.log(tau)))
P("2. data with 2 unknowns (1, 0.5), B = 400; learners with n = 1..5 unknowns:")
B = 400; X = rng.normal(size=(B, 5)); y = X[:, :2] @ np.array([1.0, 0.5]) + rng.normal(size=B)
res = [both(X[:, :n], y) for n in range(1, 6)]
P("   best evidence  L[a_hat] - L[a_hat]_(n=2): " + "  ".join("%+.2f" % (r[0] - res[1][0]) for r in res))
P("   integrated     L_n - L_2:                 " + "  ".join("%+.2f" % (r[1] - res[1][1]) for r in res))
P("   each unknown that is not needed costs about (1/2) ln B = %.2f, less what it gains by chance" % (0.5 * np.log(B)))
open("check_model_evidence_results.txt", "w").write("\n".join(out) + "\n")
