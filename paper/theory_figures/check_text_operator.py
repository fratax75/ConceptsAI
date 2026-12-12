"""Text as a stream of told labels: first checks (one frame parameter, three symbols).
A symbol w has the potential l_w(s) = u_w s - A(s), A = ln sum_w exp(u_w s): the probability of w at the frame s, log-linear in s.
Operator of a symbol: T_w = exp(l_w) exp(D p^2); in the limit of small steps exp(X_w), X_w = D p^2 + l_w.
 1. sum_w exp(l_w) = 1: the symbols are the outcomes of one selection.
 2. [X_a, X_b] = 2 D (u_b - u_a) p, whatever A: the commutator of two symbols is a shift of the frame along the difference of their vectors.
 3. The order of two symbols moves the frame: mean after "a b" minus mean after "b a", against 2 D (u_b - u_a).
 4. A text as a path: ln( product of exp(g X_w) ) against the counts (first order) and the counts with the ordered pairs times the commutators (second order).
 5. With A replaced by c s^2 / 2 the frame stays Gaussian and the operator is the Kalman recursion.
 6. The memory of the frame is the inverse of the gap of L = D p^2 - c s^2 / 2, which is sqrt(2 D c).
"""
import numpy as np
from scipy.linalg import expm, logm
out = []
def P(s): print(s); out.append(s)
D = 0.02; u = np.array([-1.0, 0.2, 1.3]); names = "abc"
def grid(n, L=8.0):
    s = np.linspace(-L, L, n); return s, s[1] - s[0]
s, ds = grid(801); A = np.log(np.exp(np.outer(u, s)).sum(0)); l = np.outer(u, s) - A
P("1. largest |sum_w exp(l_w) - 1| = %.1e" % np.abs(np.exp(l).sum(0) - 1).max())
K = np.exp(-(s[:, None] - s[None, :])**2 / (4 * D)) * ds / np.sqrt(4 * np.pi * D)
T = [np.exp(l[w])[:, None] * K for w in range(3)]
pi0 = np.exp(-s**2 / 2.0); pi0 /= pi0.sum() * ds
mean = lambda f: (s * f).sum() / f.sum()
P("3. mean of the frame after 'x y' minus after 'y x' (same start), and 2 D (u_y - u_x):")
for a, b in [(0, 2), (0, 1), (1, 2)]:
    ab = T[b] @ (T[a] @ pi0); ba = T[a] @ (T[b] @ pi0)
    P("   %s%s: %+.5f   %+.5f    probabilities of the two orders %.5f, %.5f" % (names[a], names[b], mean(ab) - mean(ba), 2 * D * (u[b] - u[a]), ab.sum() * ds, ba.sum() * ds))
# generators on a smaller grid
s2, d2 = grid(161, 6.0); n = len(s2); A2 = np.log(np.exp(np.outer(u, s2)).sum(0))
Lap = (np.diag(np.ones(n - 1), 1) - 2 * np.eye(n) + np.diag(np.ones(n - 1), -1)) / d2**2; Dp = (np.diag(np.ones(n - 1), 1) - np.diag(np.ones(n - 1), -1)) / (2 * d2)
X = [D * Lap + np.diag(u[w] * s2 - A2) for w in range(3)]
C = X[0] @ X[2] - X[2] @ X[0]; inner = slice(3, n - 3)
P("2. |[X_a, X_c] - 2 D (u_c - u_a) p| / |2 D (u_c - u_a) p| away from the walls = %.1e" % (np.linalg.norm((C - 2 * D * (u[2] - u[0]) * Dp)[inner, inner]) / np.linalg.norm((2 * D * (u[2] - u[0]) * Dp)[inner, inner])))
text = [0, 1, 2, 0, 2, 1, 1, 0]
P("4. the text '%s' as a path, each symbol acting for a time g:" % "".join(names[w] for w in text))
for g in [0.2, 0.1, 0.05]:
    th = np.eye(n)
    for w in text: th = expm(g * X[w]) @ th
    lg = np.real(logm(th)); first = g * sum(X[w] for w in text)
    second = first + 0.5 * g * g * sum(X[text[j]] @ X[text[i]] - X[text[i]] @ X[text[j]] for i in range(len(text)) for j in range(i + 1, len(text)))
    P("   g = %.2f: |ln - counts| / |ln| = %.1e ;  with the ordered pairs and the commutators %.1e" % (g, np.linalg.norm(lg - first) / np.linalg.norm(lg), np.linalg.norm(lg - second) / np.linalg.norm(lg)))
# harmonic well: the Kalman recursion
c = 0.9; Th = [np.exp(u[w] * s - 0.5 * c * s**2)[:, None] * K for w in range(3)]
f = pi0.copy(); m, S = 0.0, 1.0; worst = 0.0
for w in text * 3:
    f = Th[w] @ f; f /= f.sum() * ds
    Pn = 1 / (S + 2 * D) + c; m = (m / (S + 2 * D) + u[w]) / Pn; S = 1 / Pn
    mg = mean(f); Sg = ((s - mg)**2 * f).sum() / f.sum(); worst = max(worst, abs(mg - m), abs(Sg - S))
rho = 1 / ((S + 2 * D) * (1 / (S + 2 * D) + c))
P("5. harmonic well, 24 symbols: largest difference between the operator on the grid and the Kalman recursion, in mean and variance: %.1e" % worst)
P("   in the steady state the mean frame is a sum of the vectors of the symbols read, each weighted by %.3f for every symbol read after it: a memory of %.1f symbols" % (rho, -1 / np.log(rho)))
# the gain of the order in the harmonic well (point 3), from the same start S = 1
S1 = 1 / (1 / (1 + 2 * D) + c); S2 = 1 / (1 / (S1 + 2 * D) + c)
P("   harmonic well: the order of two symbols moves the mean by 2 D (u_y - u_x) times S2 / (S1 + 2 D) = %.3f" % (S2 / (S1 + 2 * D)))
ab = Th[2] @ (Th[0] @ pi0); ba = Th[0] @ (Th[2] @ pi0)
P("   on the grid, for a and c: %+.5f against %+.5f" % (mean(ab) - mean(ba), 2 * D * (u[2] - u[0]) * S2 / (S1 + 2 * D)))
# 6. the memory is the inverse of the gap of L = D p^2 - c s^2 / 2, sqrt(2 D c)
P("6. memory of the frame in symbols, from the steady state of the recursion, against 1 / sqrt(2 D c), and the gap of L on a grid:")
for Dv in [0.02, 0.002, 0.0002]:
    Sv = -Dv + np.sqrt(Dv * Dv + 2 * Dv / c); r = Sv / (Sv + 2 * Dv)
    sg, dg = grid(1201, 6.0 * (2 * Dv / c) ** 0.25 / (2 * 0.02 / c) ** 0.25); ng = len(sg)
    Lg = Dv * (np.diag(np.ones(ng - 1), 1) - 2 * np.eye(ng) + np.diag(np.ones(ng - 1), -1)) / dg**2 - np.diag(0.5 * c * sg**2)
    ev = np.sort(np.linalg.eigvalsh(Lg))[::-1]
    P("   D = %.4f: memory %.2f ; 1 / sqrt(2 D c) = %.2f ; gap of L = %.5f ; sqrt(2 D c) = %.5f ; -ln(rho) = %.5f" % (Dv, -1 / np.log(r), 1 / np.sqrt(2 * Dv * c), ev[0] - ev[1], np.sqrt(2 * Dv * c), -np.log(r)))
open("check_text_operator_results.txt", "w").write("\n".join(out) + "\n")
