"""The frame as the field between the tokens: formula check in the harmonic model of equation_check 34.4.
Each token t couples to the frame at its own time only, exp(u_t s_t - c s_t^2 / 2); the frame walks with step D from a Gaussian start of variance S0.
With the frame integrated out, ln Z(u) - ln Z(0) = (1/2) sum_{t,t'} u_t G_{tt'} u_t', G = (Sigma^-1 + c)^-1, Sigma_{tt'} = S0 + 2 D min(t, t'):
an interaction between all pairs of tokens, whose range is the memory of the frame.
"""
import numpy as np
out = []
def P(s): print(s); out.append(s)
D, c, S0 = 0.02, 0.9, 1.0; uw = np.array([-1.0, 0.2, 1.3]); text = [0, 1, 2, 0, 2, 1, 1, 0] * 15; T = len(text); u = uw[text]
s = np.linspace(-8, 8, 801); ds = s[1] - s[0]; K = np.exp(-(s[:, None] - s[None, :])**2 / (4 * D)) * ds / np.sqrt(4 * np.pi * D)
def lnZ(uv):
    f = np.exp(-s**2 / (2 * S0)) / np.sqrt(2 * np.pi * S0); l = 0.0
    for t in range(T):
        f = np.exp(uv[t] * s - 0.5 * c * s**2) * (K @ f); n = f.sum() * ds; f /= n; l += np.log(n)
    return l
tt = np.arange(1, T + 1); Sig = S0 + 2 * D * np.minimum.outer(tt, tt); G = np.linalg.inv(np.linalg.inv(Sig) + c * np.eye(T))
P("1. ln Z(u) - ln Z(0) with the operator on a grid: %.8f ; (1/2) u G u: %.8f" % (lnZ(u) - lnZ(np.zeros(T)), 0.5 * u @ G @ u))
m = T // 2; Sv = -D + np.sqrt(D * D + 2 * D / c); rho = Sv / (Sv + 2 * D)
P("2. the interaction in the middle of the text, G(t, t+k) / G(t, t) for k = 1, 2, 4, 8: %s ; rho^k: %s" % (", ".join("%.4f" % (G[m, m + k] / G[m, m]) for k in [1, 2, 4, 8]), ", ".join("%.4f" % rho**k for k in [1, 2, 4, 8])))
P("   G(t, t) = %.4f ; numbers kept: one vector for each word and D, c, against one matrix for each pair of words" % G[m, m])
# 3. the vector of a word: d ln p / d u_w = sum_{t: w_t = w} <s>_t - sum_t <p(w|s) s>_t, averages over the posterior of the frame (log-linear words, no harmonic approximation)
text3 = [0, 1, 2, 0, 2, 1, 1, 0] * 3; T3 = len(text3)
def run(uv, post=False):
    A = np.log(np.exp(np.outer(uv, s)).sum(0)); l = np.outer(uv, s) - A; f = np.exp(-s**2 / (2 * S0)) / np.sqrt(2 * np.pi * S0); a = []; tot = 0.0
    for t in range(T3):
        f = np.exp(l[text3[t]]) * (K @ f); n = f.sum() * ds; f /= n; tot += np.log(n); a.append(f.copy())
    if not post: return tot
    b = [None] * T3; b[T3 - 1] = np.ones_like(s)
    for t in range(T3 - 1, 0, -1): b[t - 1] = K @ (np.exp(l[text3[t]]) * b[t]); b[t - 1] /= b[t - 1].max()
    g = np.zeros(len(uv))
    for t in range(T3):
        gam = a[t] * b[t]; gam /= gam.sum(); pw = np.exp(l); g[text3[t]] += (gam * s).sum(); g -= (pw * gam * s).sum(1)
    return tot, g
tot, g = run(uw, True); eps = 1e-5; fd = np.array([(run(uw + eps * np.eye(3)[w]) - run(uw - eps * np.eye(3)[w])) / (2 * eps) for w in range(3)])
P("3. the vector of a word, text of %d words: d ln p / d u_w from the posterior: %s ; by finite difference: %s ; largest difference %.1e" % (T3, ", ".join("%+.6f" % x for x in g), ", ".join("%+.6f" % x for x in fd), np.abs(g - fd).max()))
open("check_text_field_results.txt", "w").write("\n".join(out) + "\n")
