"""
Two figures. fig_law_simulations.pdf (SI, Fig. S1): the law of the samples of a predictor on the simulations of the field equation, with its constant [called (a) below].
fig_memory.pdf (main text, Fig. 1): its panel (a), what the law costs on the tasks of practice [called (b) below]; its panel (b), the complexity within reach against time, at the pace
at which the parameters of language models have grown and at the pace of Moore's law [called (c) below].

(a) The points are those of make_complexity_collapse.py (learning curves of make_complexity_curves.py: Matern targets nu = 3/2 and 5/2, N = 1 to 4, correlation length l = 0.5 on [-1, 1]^N,
    B = 30 to 6000): for each curve and accuracy eps, the samples B at which the error reaches eps. The law with its constant: a predictor resolves the modes of the target up to a wavenumber k_c,
    as many as the samples it keeps divided by c, B / c = V_N (L k_c / 2 pi)^N (V_N the volume of the unit ball), and its error is the variance of the target in the modes beyond,
    eps / sigma_F^2 = A (k_c l)^(-2 nu), A = Gamma(nu + N/2) (2 nu)^nu / (nu Gamma(nu) Gamma(N/2)) for the Matern spectrum. Hence B = c 2^(Sigma N) with the complexity
      Sigma(eps) = log2(L / 2 pi l) + (1 / 2 nu) log2(A sigma_F^2 / eps) + (1/N) log2 V_N,
    and c the one number measured, the samples kept per mode resolved. Plotted: B against Sigma N; the line B = c 2^(Sigma N) with c from the mean of log2 B - Sigma N.
(b) The exponents alpha of the learning curves of deep networks measured by Hestness et al. (2017, Table 1), error ~ B^(-alpha): to halve the error the samples must grow by 2^(1/alpha), and at one
    doubling of the memory every two years (Moore) that is 2/alpha years. No constant of (a) enters (b).
(c) By the law, log2 B = Sigma N + const: each doubling of what is kept adds one bit to the complexity within reach. With a doubling time tau the complexity gained after t years is t / tau bits.
    Band: tau = 4 to 8 months, the doubling time of the number of parameters of language models after 2016-2018 reported by Sevilla et al. (2022, quoting their 2021 study); line: tau = 24
    months, Moore's law. The parameters are taken to carry the fixed points.
Usage: python3 make_fig_memory.py
"""
import numpy as np, matplotlib
from scipy.special import gammaln
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import make_complexity_collapse as cc
L = 2.0; ell = 0.5; out = []
def SigmaN(N, nu, eps):
    lnA = gammaln(nu + N / 2) + nu * np.log(2 * nu) - np.log(nu) - gammaln(nu) - gammaln(N / 2); lnV = (N / 2) * np.log(np.pi) - gammaln(N / 2 + 1)
    return (lnV + N * np.log(L / (2 * np.pi * ell)) + (N / (2 * nu)) * (lnA + np.log(1 / eps))) / np.log(2)
X = np.array([SigmaN(N, nu, eps) for N, nu, eps, b, x, y, ok in cc.points]); Y = np.array([np.log2(b) for N, nu, eps, b, x, y, ok in cc.points]); NU = np.array([p[1] for p in cc.points]); NN = np.array([p[0] for p in cc.points])
off = np.mean(Y - X); c = 2 ** off; a, i0 = np.polyfit(X, Y, 1)
out.append(f"(a) {len(X)} points: log2 B = Sigma N + {off:.2f} on average, c = {c:.2f} samples per mode resolved; scatter about the line {np.std(Y - X):.2f} bits (a factor {2 ** np.std(Y - X):.2f} in B); free fit: slope {a:.3f}, intercept {i0:.2f}")
for nu in (1.5, 2.5): s = NU == nu; out.append(f"    nu = {nu}: slope {np.polyfit(X[s], Y[s], 1)[0]:.3f}, mean offset {np.mean(Y[s] - X[s]):.2f} bits")
for N in (1, 2, 3, 4): s = NN == N; out.append(f"    N = {N}: mean offset {np.mean(Y[s] - X[s]):.2f} bits ({s.sum()} points)")
col = {1.5: "C1", 2.5: "C2"}; mk = {1: "o", 2: "s", 3: "^", 4: "D"}
# ---- the law on the simulations: a figure of its own, for the SI
figS, axS = plt.subplots(figsize=(6.4, 4.9))
for nu in (1.5, 2.5):
    for N in (1, 2, 3, 4):
        s_ = (NU == nu) & (NN == N); axS.plot(X[s_], 2.0 ** Y[s_], mk[N], color=col[nu], ms=6, mfc="none" if nu == 2.5 else col[nu])
t = np.linspace(X.min() - 0.5, X.max() + 0.5, 5); axS.plot(t, c * 2.0 ** t, "k-", lw=1.2, label="$B\\propto2^{\\Sigma N}$")
for N in (1, 2, 3, 4): axS.plot([], [], mk[N], color="0.4", label=f"$N={N}$")
axS.plot([], [], "s", color="C1", label="$\\nu=3/2$"); axS.plot([], [], "s", color="C2", mfc="none", label="$\\nu=5/2$")
axS.set_yscale("log"); axS.set_xlabel("complexity of the task, $\\Sigma(\\varepsilon)\\,N$ (bits)"); axS.set_ylabel("samples kept, $B$"); axS.legend(frameon=False, fontsize=9, ncol=2, loc="upper left")
figS.tight_layout(); figS.savefig("fig_law_simulations.pdf"); figS.savefig("fig_law_simulations.png", dpi=110)
# ---- the main figure: (a) the cost of accuracy, (b) the pace
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.9))
tasks = [("image\nclassification", 0.309), ("speech\nrecognition", 0.299), ("machine\ntranslation", 0.128), ("language model,\ncharacters", 0.094), ("language model,\nwords", 0.066)]
al = np.array([t[1] for t in tasks]); fac = 2 ** (1 / al); ax[0].bar(range(len(tasks)), fac, color="0.6", width=0.6); ax[0].set_yscale("log"); ax[0].set_xticks(range(len(tasks))); ax[0].set_xticklabels([t[0] for t in tasks], fontsize=9)
for i, (f, x) in enumerate(zip(fac, al)): ax[0].text(i, f * 1.25, f"$\\alpha={x}$\n$\\times{f:,.0f}$".replace(",", "\\,"), ha="center", fontsize=9)
ax[0].set_ylim(1, 4e5); ax[0].set_ylabel("samples, and memory, to halve the error: $2^{1/\\alpha}$")
ax2 = ax[0].twinx(); ax2.set_ylim(0, 2 * np.log2(4e5)); ax2.set_ylabel("years, at one doubling of the memory every two years"); ax[0].set_title("(a) the cost of accuracy on the tasks of practice", fontsize=12)
for name, x in tasks: out.append(f"(a) {name.replace(chr(10), ' ')}: alpha = {x}: samples x{2 ** (1 / x):,.0f} to halve the error, {2 / x:.1f} years at one doubling every two years; N = 4/alpha = {4 / x:.0f} if nu = 2")
yrs = np.linspace(0, 10, 50); ax[1].fill_between(yrs, 12 * yrs / 8, 12 * yrs / 4, color="0.75", label="parameters of language models:\ndoubling every 4 to 8 months")
ax[1].plot(yrs, yrs / 2, "k-", lw=1.5, label="Moore's law: doubling every 2 years"); ax[1].set_xlabel("years"); ax[1].set_ylabel("complexity gained, $\\Sigma N$ (bits)")
ax[1].legend(frameon=False, fontsize=9, loc="upper left"); ax[1].set_title("(b) the pace asked and the pace sustained", fontsize=12)
out.append(f"(b) complexity gained in 10 years: {12 * 10 / 8:.0f} to {12 * 10 / 4:.0f} bits at a doubling every 8 to 4 months, {10 / 2:.0f} bits at a doubling every 2 years; per year {12 / 8:.1f} to {12 / 4:.1f} against {1 / 2:.1f}")
fig.tight_layout(); fig.savefig("fig_memory.pdf"); fig.savefig("fig_memory.png", dpi=110); open("fig_memory_results.txt", "w").write("\n".join(out)); print("\n".join(out))
