"""Self-attention as the posterior of a selection among the earlier records: formula checks.
 1. A record z = G x_j + e (noise of variance s2) and an answer F = R x_j, with j hidden among n earlier records x_1..x_n (prior p_j).
    The posterior of j is softmax_j( z.G x_j / s2 - |G x_j|^2 / (2 s2) + ln p_j ), and the answer is sum_j a_j R x_j:
    one head of attention with the matrix of the pair G / s2 and the matrix of the output R.
 2. The weight is the element of the step of the walk between the two records: exp(D p^2) with D = s2 / 2, normalised over j.
 3. A hidden amount: z = exp(s Q) x_j + e, s with a Gaussian prior. Heads at H values of s against the integral over s.
 5. The exponents of the scaling laws of transformers read with the law of the samples of Section 2 (arithmetic only).
 4. A walk with a selection: s_t = rho s_(t-d) + noise, with d drawn from p(d). Then C(tau) = rho sum_d p(d) C(|tau - d|).
    d = 1: C = rho^tau. p(d) ~ d^-(1+a): C ~ tau^-(1+a), the law of the selection. Equation against a simulation.
"""
import numpy as np
from scipy.linalg import expm
from scipy.signal import fftconvolve
out = []
def P(s): print(s); out.append(s)
rng = np.random.default_rng(7)
softmax = lambda v: np.exp(v - v.max()) / np.exp(v - v.max()).sum()
# 1
n, d, s2 = 12, 8, 0.3
X = rng.normal(size=(n, d)); X /= np.linalg.norm(X, axis=1)[:, None]
Aq = rng.normal(size=(d, d)); Q = Aq - Aq.T; Q /= np.linalg.norm(Q, 2); G = expm(0.7 * Q); R = rng.normal(size=(d, d))
pj = 0.8 ** np.arange(n)[::-1]; pj /= pj.sum(); j0 = 4
z = G @ X[j0] + np.sqrt(s2) * rng.normal(size=d)
bayes = pj * np.exp(-((z - X @ G.T) ** 2).sum(1) / (2 * s2)); bayes /= bayes.sum()
att = softmax(X @ G.T @ z / s2 - ((X @ G.T) ** 2).sum(1) / (2 * s2) + np.log(pj))
att_unit = softmax(X @ G.T @ z / s2 + np.log(pj))
P("1. posterior of the selection by Bayes against softmax of the bilinear form: largest difference %.1e ; without the norm term (G a rotation, records of unit norm) %.1e" % (np.abs(bayes - att).max(), np.abs(bayes - att_unit).max()))
P("   the answer sum_j a_j R x_j against the mean of F over the posterior: %.1e ; weight on the true record %.3f (prior %.3f)" % (np.abs(att @ (X @ R.T) - sum(bayes[j] * R @ X[j] for j in range(n))).max(), bayes[j0], pj[j0]))
# 2
D = s2 / 2; s = np.linspace(-6, 6, 601); ds = s[1] - s[0]; m = len(s)
Lap = (np.diag(np.ones(m - 1), 1) - 2 * np.eye(m) + np.diag(np.ones(m - 1), -1)) / ds**2; K = expm(D * Lap) / ds
ys = np.array([-1.3, -0.4, 0.2, 0.9, 1.7]); zi = 0.35; iz = np.argmin(np.abs(s - zi)); iy = [np.argmin(np.abs(s - y)) for y in ys]
w_op = K[iz, iy] / K[iz, iy].sum(); w_g = softmax(-(s[iz] - s[iy]) ** 2 / (2 * s2))
P("2. weights from the element of exp(D p^2), D = s2/2, between the records, against the softmax: largest difference %.1e" % np.abs(w_op - w_g).max())
# 3
v = 0.25; sf = np.linspace(-4, 4, 4001) * np.sqrt(v); wf = np.exp(-sf**2 / (2 * v)); wf /= wf.sum()
evals, U = np.linalg.eig(Q)
def Gs(a): return np.real(U @ np.diag(np.exp(a * evals)) @ np.linalg.inv(U))
z3 = Gs(0.6) @ X[j0] + np.sqrt(s2) * rng.normal(size=d)
def post(sgrid, w):
    lj = np.array([[np.log(w[k]) + z3 @ Gs(a) @ X[j] / s2 for k, a in enumerate(sgrid)] for j in range(n)])
    pjs = np.exp(lj - lj.max()) * pj[:, None]; return pjs.sum(1) / pjs.sum()
ref = post(sf[::10], wf[::10] / wf[::10].sum())
P("3. hidden amount with a Gaussian prior of variance %.2f: posterior of j from H heads at H values of s, against the integral over s" % v)
for H in [1, 3, 5, 9, 17]:
    sg = np.array([0.0]) if H == 1 else np.linspace(-3, 3, H) * np.sqrt(v); w = np.exp(-sg**2 / (2 * v)); w /= w.sum()
    P("   H = %2d: largest difference %.1e ; weight on the true record %.3f (integral %.3f)" % (H, np.abs(post(sg, w) - ref).max(), post(sg, w)[j0], ref[j0]))
# 4
rho, a, M = 0.8, 0.5, 6000
dd = np.arange(1, 4 * M + 1); p = dd ** -(1.0 + a); p /= (p.sum() + (4 * M) ** -a / a)  # tail of the sum added
C = rho ** np.arange(M + 1.0)
for it in range(400):
    Cs = np.concatenate([C[:0:-1], C]); conv = fftconvolve(Cs, np.concatenate([[0.0], p]))  # index k <-> x = k - M ; conv[i] = sum_d p(d) Cs[i - d]
    Cn = C.copy(); Cn[1:] = rho * conv[M + 1: 2 * M + 1]
    if np.abs(Cn - C).max() < 1e-14: break
    C = Cn
t1, t2 = 200, 2000; slope = np.polyfit(np.log(np.arange(t1, t2)), np.log(C[t1:t2]), 1)[0]
P("4. walk with a selection, rho = %.1f, p(d) ~ d^-(1+a) with a = %.1f: slope of ln C against ln tau between %d and %d = %.3f ; -(1+a) = %.3f" % (rho, a, t1, t2, slope, -(1 + a)))
loc = lambda t1, t2: np.log(C[t2] / C[t1]) / np.log(t2 / t1)
P("   local slopes between 100 and 300, 300 and 1000, 1000 and 3000: %.3f, %.3f, %.3f" % (loc(100, 300), loc(300, 1000), loc(1000, 3000)))
S = 1 + 2 * C[1:].sum() + 2 * C[M] * M / a  # sum of C over all separations, with the tail beyond M as a power law
P("   C(tau) / p(tau) at tau = 100, 300, 1000, 3000: %s ; its limit rho S / (1 - rho) with S the sum of C over all separations = %.1f" % (", ".join("%.2f" % (C[t] / p[t - 1]) for t in [100, 300, 1000, 3000]), rho * S / (1 - rho)))
P("   for the chain (d = 1) C(tau) = rho^tau: at tau = 100 it is %.1e, against %.1e with the selection" % (rho ** 100, C[100]))
T = 1500000; cdf = np.cumsum(p / p.sum()); dsamp = np.searchsorted(cdf, rng.random(T)) + 1; xi = rng.normal(size=T) * np.sqrt(1 - rho**2); x = np.zeros(T)
for t in range(T):
    k = t - dsamp[t]; x[t] = (rho * x[k] if k >= 0 else 0.0) + xi[t]
x = x[T // 10:]; f = np.fft.rfft(x - x.mean(), 2 * len(x)); ac = np.fft.irfft(f * np.conj(f))[:200] / len(x); ac /= ac[0]
P("   simulation of %d steps against the equation, C at tau = 1, 3, 10, 30, 100: %s | %s" % (T, ", ".join("%.4f" % ac[t] for t in [1, 3, 10, 30, 100]), ", ".join("%.4f" % C[t] for t in [1, 3, 10, 30, 100])))
# 5. the exponents of Kaplan et al. 2020 for transformers on text (loss ~ N^-0.076 in the parameters, D^-0.095 in the tokens), read with the law of the samples, exponent 2 nu / N
P("5. exponents of the loss of transformers on text read as 2 nu / N: components N for nu = 2, and the factor that halves the loss")
for name, al in [("parameters", 0.076), ("tokens", 0.095)]:
    P("   %s: alpha = %.3f ; N / (2 nu) = %.1f ; N = %.0f for nu = 2 ; factor 2^(1/alpha) = %.0f" % (name, al, 1 / al, 4 / al, 2 ** (1 / al)))
open("check_attention_selection_results.txt", "w").write("\n".join(out) + "\n")
