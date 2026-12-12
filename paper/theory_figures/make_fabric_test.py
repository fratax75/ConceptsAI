"""
A field theory of the fabric, first numerical example: linear fabrics shared by many channels (Section 4.1 of the main text, working).

Context: two independent standard Gaussian components. Dictionary: the Hermite polynomials of total degree up to 6 in the two components, D = 28 functions, orthonormal for
the distribution of the context (the Wiener-Askey choice). The unknown function has L = 20 channels that share a fabric of K* = 4 dimensions: F_o = sum_k c_ok g_k, with
g_k = sum_nu Q_nu,k phi_nu orthonormal combinations of the dictionary (Q a random D x K* matrix with orthonormal columns) and c_ok random; each response is observed with a
Gaussian noise of standard deviation sigma = 0.3.
A linear fabric is a subspace V of the span of the dictionary; on it the motion of Eq. (18) ends at the least-squares prediction. The field equation chooses V of dimension K
to maximise sum_o |P_V F_o|^2 on the record: V is spanned by the K leading left singular vectors of the matrix of the least-squares coefficients of all channels on the
dictionary (reduced-rank regression; the stationarity condition (1 - P_V) C P_V = 0, with C the covariance of these coefficients, makes V an invariant subspace of C).
The size K is chosen by the criterion  record error + sigma_hat^2 p(K) / (B L), p(K) = L K + K (D - K) the number of fitted parameters, with sigma_hat^2 from the residual of
the full dictionary.
Printed, for B = 60, 120, 250, 500 and 2000 samples (10 repetitions each, medians):
  the largest principal angle between the fabric found with K = K* and the true one;
  the error of the predictions on new contexts (against the noise-free response, mean over channels) for: the full dictionary fitted channel by channel (K = D); the
  fabric of the field equation with K = K*; with the K chosen by the criterion; and the K that minimises the error on new contexts (oracle);
  the K chosen by the criterion and the oracle K.
"""
import numpy as np
from numpy.polynomial import hermite_e as He
from math import factorial
rng = np.random.default_rng(12)
deg, L, Kstar, sigma = 6, 20, 4, 0.3
idx = [(i, j) for i in range(deg + 1) for j in range(deg + 1) if i + j <= deg]; D = len(idx)
def design(X):
    e = np.eye(deg + 1)
    return np.stack([He.hermeval(X[:, 0], e[i]) * He.hermeval(X[:, 1], e[j]) / np.sqrt(factorial(i) * factorial(j)) for i, j in idx], 1)
Q, _ = np.linalg.qr(rng.standard_normal((D, Kstar)))                       # the true shared fabric, in dictionary coefficients
C = rng.standard_normal((Kstar, L))                                         # the channels on it
Xt = rng.standard_normal((20000, 2)); Pt = design(Xt); Ft = Pt @ Q @ C       # new contexts, noise-free responses

def run(B):
    X = rng.standard_normal((B, 2)); P = design(X); Y = P @ Q @ C + sigma * rng.standard_normal((B, L))
    A = np.linalg.lstsq(P, Y, rcond=None)[0]                                 # least-squares coefficients of all channels on the dictionary, D x L
    rss_full = np.sum((Y - P @ A) ** 2); s2 = rss_full / max(B * L - D * L, 1)
    G = P.T @ P / B; Gh = np.linalg.cholesky(G)                              # work in coordinates orthonormal on the record
    U, sv, _ = np.linalg.svd(Gh.T @ A, full_matrices=False)
    res = {}
    for K in range(1, D + 1):
        V = np.linalg.solve(Gh.T, U[:, :K])                                  # basis of the fabric in dictionary coefficients
        PV = P @ V; coef = np.linalg.lstsq(PV, Y, rcond=None)[0]              # motion on the fabric: least squares, Eq. (18) ends there
        rec = np.mean((Y - PV @ coef) ** 2); crit = rec + 2 * s2 * (L * K + K * (D - K)) / (B * L)
        test = np.mean((Pt @ V @ coef - Ft) ** 2)
        res[K] = (crit, test, V)
    Vs = res[Kstar][2]; Qo, _ = np.linalg.qr(Vs)
    angle = np.degrees(np.arccos(np.clip(np.linalg.svd(Qo.T @ Q, compute_uv=False).min(), -1, 1)))
    Kc = min(res, key=lambda k: res[k][0]); Ko = min(res, key=lambda k: res[k][1])
    full = np.mean((Pt @ A - Ft) ** 2)
    return angle, full, res[Kstar][1], res[Kc][1], res[Ko][1], Kc, Ko

print(f"dictionary D = {D}, channels L = {L}, shared fabric K* = {Kstar}, noise sigma = {sigma}; variance of the noise-free responses {np.mean(Ft ** 2):.3f}")
for B in (60, 120, 250, 500, 2000):
    out = np.array([run(B) for _ in range(10)])
    med = np.median(out, 0)
    print(f"B = {B:5d}: largest principal angle {med[0]:5.1f} deg;  error on new contexts: full dictionary {med[1]:.4f}, fabric K* {med[2]:.4f}, "
          f"fabric chosen {med[3]:.4f}, oracle {med[4]:.4f};  K chosen {med[5]:.0f} (range {out[:,5].min():.0f}-{out[:,5].max():.0f}), oracle K {med[6]:.0f}")
