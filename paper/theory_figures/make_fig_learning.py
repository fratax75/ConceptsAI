"""
Fig. learning: the motion of Section 4 (Eqs. (13)-(18) of the main text) on a learning space of two coordinates.

One channel, one context component uniform on [-1, 1], response F = tanh(4x). Prediction with one coefficient in the numerator and one in the denominator,
    F_hat = a x / P,   P = 1 + c^2 x^2   (a ratio whose denominator is one plus a square, never below one),
with the coordinates beta = (a, c). Averages over a dense grid of the context (the mean motion).
  (a) the learning space: the level sets of the mean error <E>(a, c), with E = 1/2 (F - F_hat)^2 the error of one sample, the paths of learning from four starts (the descent along the gradient
      raised by the metric of the predictions, tilde gamma, Eq. (19), the geodesics of the metric of the learning space, gamma), and, for one start, the plain gradient descent, which raises nothing.
  (b) the predictions along one path of learning, approaching the response.
  (c) the optical path in the metric of the learning space, gamma = |grad <E>|^2 tilde gamma, against the error removed: equal along the paths of learning (Eq. (18)),
      larger along the plain gradient descent (the inequality of Eq. (18)).
  (d) the two times along one path: the error removed against the time of the iterations theta, and the rate of the time of learning, d tau / d theta = |grad <E>|^2 / c_0, c_0 = 1.
Printed: the largest relative difference between length and error removed along the paths of learning, and the ratio of the two along the plain descent.
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

x = np.linspace(-1, 1, 2001); avg = lambda u: np.trapezoid(u, x, axis=-1) / 2
F = np.tanh(4 * x)
def parts(b):
    a, c = b; P = 1 + c ** 2 * x ** 2; Fh = a * x / P
    T = np.stack([x / P, -a * x * 2 * c * x ** 2 / P ** 2])            # tangent vectors d F_hat / d(a, c)
    return Fh, T
E = lambda b: 0.5 * avg((F - parts(b)[0]) ** 2)
def grad(b): Fh, T = parts(b); return -avg(T * (F - Fh))
def metric(b): _, T = parts(b); return avg(T[:, None] * T[None])
nat = lambda t, b: -np.linalg.solve(metric(b), grad(b))               # Eq. (17), in the time of the iterations
plain = lambda t, b: -grad(b)                                          # plain gradient descent

def length(path):                                                      # optical path in the metric of the learning space, |grad <E>|^2 tilde gamma
    L = [0.0]
    for p, q in zip(path[:-1], path[1:]):
        m = (p + q) / 2; g = grad(m); G = metric(m); phi = g @ np.linalg.solve(G, g); d = q - p
        L.append(L[-1] + np.sqrt(phi * (d @ G @ d)))
    return np.array(L)

starts = [np.r_[0.2, 0.3], np.r_[3.5, 0.4], np.r_[0.5, 3.6], np.r_[3.8, 3.4]]
paths = []
for b0 in starts:
    s = solve_ivp(nat, (0, 12), b0, rtol=1e-10, atol=1e-12, dense_output=True); th = np.linspace(0, 12, 1201)
    paths.append((th, s.sol(th).T))
sp = solve_ivp(plain, (0, 400), starts[0], rtol=1e-10, atol=1e-12, dense_output=True); thp = np.linspace(0, 400, 4001); pp = sp.sol(thp).T

fig, axs = plt.subplots(2, 2, figsize=(11, 8.6)); plt.subplots_adjust(wspace=0.38, hspace=0.42); ax = axs.ravel()
A, Cc = np.meshgrid(np.linspace(0, 4.2, 160), np.linspace(0, 4.2, 160)); Z = np.vectorize(lambda a, c: E((a, c)))(A, Cc)
ax[0].contour(A, Cc, np.log10(Z), levels=14, colors="0.75", linewidths=0.7)
for i, (th, p) in enumerate(paths):
    ax[0].plot(p[:, 0], p[:, 1], color="C3", lw=1.8, label="learning, Eq. (17)" if i == 0 else None); ax[0].plot(*p[0], "o", color="C3", ms=4)
ax[0].plot(pp[:, 0], pp[:, 1], "--", color="C0", lw=1.4, label="plain gradient descent")
bstar = paths[0][1][-1]; ax[0].plot(*bstar, "k*", ms=11)
ax[0].set_xlabel("numerator coefficient $a$"); ax[0].set_ylabel("denominator coordinate $c$"); ax[0].legend(fontsize=8, loc="upper right")
ax[0].set_title("(a) The learning space: levels of the error\nand the paths of learning", fontsize=10)
th, p = paths[0]
for k, (frac, col) in enumerate(zip([0, 0.4, 1.0, 2.5, 12], plt.cm.Reds(np.linspace(0.3, 1, 5)))):
    b = p[np.argmin(abs(th - frac))]; ax[1].plot(x, parts(b)[0], color=col, lw=1.4, label=f"$\\vartheta={frac:g}$")
ax[1].plot(x, F, "k--", lw=1.2, label="response $F$"); ax[1].legend(fontsize=7, loc="lower right"); ax[1].set_xlabel("context $\\tilde x$")
ax[1].set_title("(b) The predictions along one path", fontsize=10)
worst = 0
for i, (th, p) in enumerate(paths):
    Lp = length(p); dE = E(p[0]) - np.array([E(b) for b in p]); worst = max(worst, np.max(np.abs(Lp - dE)[1:] / np.maximum(dE[1:], 1e-12)))
    ax[2].plot(dE, Lp, color="C3", lw=1.8, label="learning, Eq. (17)" if i == 0 else None)
Lq = length(pp); dEq = E(pp[0]) - np.array([E(b) for b in pp])
ax[2].plot(dEq, Lq, "--", color="C0", lw=1.4, label="plain gradient descent")
mx = max(dEq.max(), max(E(p[0]) - E(p[-1]) for _, p in paths)); ax[2].plot([0, mx], [0, mx], ":", color="k", lw=0.8)
ax[2].set_xlabel("error removed, $\\langle\\mathcal{E}\\rangle$(start) $-\\ \\langle\\mathcal{E}\\rangle$"); ax[2].set_ylabel("length in $\\gamma$"); ax[2].legend(fontsize=8)
ax[2].set_title("(c) Length and error removed, Eq. (18)", fontsize=10)
th, p = paths[0]; tau = E(p[0]) - np.array([E(b) for b in p]); rate = np.array([grad(b) @ np.linalg.solve(metric(b), grad(b)) for b in p])
ax[3].plot(th, tau, color="C3", lw=1.8, label="error removed $\\tau$")
ax3 = ax[3].twinx(); ax3.semilogy(th, rate, color="C2", lw=1.4, label="rate $d\\tau/d\\vartheta=|\\nabla\\langle\\mathcal{E}\\rangle|^2/c_0$")
ax[3].set_xlabel("time of the iterations $\\vartheta$"); ax[3].set_ylabel("$\\tau$"); ax3.set_ylabel("$d\\tau/d\\vartheta$")
h1, l1 = ax[3].get_legend_handles_labels(); h2, l2 = ax3.get_legend_handles_labels(); ax[3].legend(h1 + h2, l1 + l2, fontsize=8, loc="center right")
ax[3].set_title("(d) The two clocks, Eq. (17)", fontsize=10)
fig.savefig("fig_learning.pdf", bbox_inches="tight")
print(f"minimum at a = {bstar[0]:.3f}, c = {bstar[1]:.3f}, error {E(bstar):.3e}")
print(f"paths of learning: largest relative difference between length and error removed {worst:.1e}")
print(f"plain gradient descent: length {Lq[-1]:.4f} for an error removed {dEq[-1]:.4f}, ratio {Lq[-1] / dEq[-1]:.3f}")
print(f"clock rate along the first path: {rate[0]:.2e} at the start, {rate[len(rate)//4]:.2e} at theta = 3, {rate[-1]:.2e} at theta = 12")
