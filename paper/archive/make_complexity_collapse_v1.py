"""
The complexity as the one number that sets the samples (Section 4): a data collapse of the learning curves of learning_curve_results.txt (make_learning_curve_test.py).

The law B = 2^{Sigma N}, Sigma = log2(L/l) + log2(sigma_F^2/eps)/(2 nu), says that every combination of the size of the context L, the correlation length l, the smoothness nu, the variance
sigma_F^2 and the accuracy eps enters the samples needed through one number per component. The simulations have L = 2, l = 0.5, sigma_F^2 = 1, nu in {1/2, 3/2, 5/2}, N = 1..6, errors
measured at B = 125 to 4000 (medians of three training sets). For each curve and each accuracy eps in {0.3, 0.1, 0.03, 0.01} within the range of that curve, the B at which the error
crosses eps is read by interpolation of log(error) against log(B); Sigma is computed from (L/l, nu, eps); the law predicts log2 B = Sigma N + const, the constant the prefactor hidden in
"approximately", the same for every point. Measured: the slope and intercept of log2 B against Sigma N over all points, with the scatter about the line; the slope within each nu;
the points with B > (L/l)^N (the condition of the law) and those without. Also the normalised collapse, B(N)/B(N0) at the same accuracy and smoothness, which cancels the family's constant: the law predicts log2 B(N)/B(N0) = Sigma (N - N0).
Output: complexity_collapse_results.txt and fig_complexity.pdf (log2 B against Sigma N, colour nu, marker eps).
Usage: python3 make_complexity_collapse.py
"""
import re, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
Bs = np.array([125, 250, 500, 1000, 2000, 4000]); L_over_l = 2.0 / 0.5; s2 = 1.0
rows = []
for l in open("learning_curve_results.txt").read().strip().split("\n"):
    N = int(re.search(r"N=(\d)", l).group(1))
    for nu_s, nu in (("1/2", 0.5), ("3/2", 1.5), ("5/2", 2.5)):
        m = re.search(rf"nu={nu_s}: .*?errors ([\d.e+\- ]+?)(?: \||$)", l); e = np.array([float(x) for x in m.group(1).split()])
        if N == 1 and nu == 2.5: continue                                      # the floor of the generator of the response
        for eps in (0.3, 0.1, 0.03, 0.01):
            if eps < e.min() or eps > e.max(): continue                        # within the range of the curve only
            lB = np.interp(np.log(eps), np.log(e[::-1]), np.log(Bs[::-1]))      # error decreasing with B
            Sigma = np.log2(L_over_l) + np.log2(s2 / eps) / (2 * nu)
            rows.append((N, nu, eps, np.exp(lB), Sigma, Sigma * N, np.log2(np.exp(lB)), np.exp(lB) > L_over_l ** N))
rows.sort()
x = np.array([r[5] for r in rows]); y = np.array([r[6] for r in rows]); ok = np.array([r[7] for r in rows])
out = []
def fit(sel, name):
    a, b = np.polyfit(x[sel], y[sel], 1); res = y[sel] - (a * x[sel] + b)
    out.append(f"{name}: {sel.sum()} points, slope {a:.3f}, intercept {b:.2f} (prefactor 2^b = {2**b:.2f}), rms scatter {res.std():.2f} in log2 B (a factor {2**res.std():.2f} in B), "
               f"Sigma N from {x[sel].min():.1f} to {x[sel].max():.1f}, B from {2**y[sel].min():.0f} to {2**y[sel].max():.0f}")
fit(np.ones(len(x), bool), "all points"); fit(ok, "points with B > (L/l)^N, the condition of the law"); fit(~ok, "points with B < (L/l)^N")
for nu in (0.5, 1.5, 2.5): fit(np.array([r[1] == nu for r in rows]), f"nu = {nu}")
# the normalised collapse: B(N)/B(N0) at the same accuracy and smoothness cancels the family's constant; the law predicts log2 B(N)/B(N0) = Sigma (N - N0)
ratios = []
for nu in (0.5, 1.5, 2.5):
    for eps in (0.3, 0.1, 0.03, 0.01):
        av = [(r[0], r[3]) for r in rows if r[1] == nu and r[2] == eps]
        if len(av) < 2: continue
        N0, B0 = av[0]; Sg = np.log2(L_over_l) + np.log2(s2 / eps) / (2 * nu)
        for N, b in av[1:]: ratios.append((nu, eps, N0, N, Sg * (N - N0), np.log2(b / B0)))
xr = np.array([q[4] for q in ratios]); yr = np.array([q[5] for q in ratios]); ar = (xr * yr).sum() / (xr ** 2).sum()
out.append(f"normalised collapse, B(N)/B(N0) at the same accuracy and smoothness: {len(ratios)} ratios, slope through the origin {ar:.3f}, rms scatter {np.std(yr - ar * xr):.2f} bits (a factor {2 ** np.std(yr - ar * xr):.2f} in B)")
for nu in (1.5, 2.5):
    sel = np.array([q[0] == nu for q in ratios]); out.append(f"   nu = {nu}: slope {(xr[sel] * yr[sel]).sum() / (xr[sel] ** 2).sum():.3f} on {sel.sum()} ratios")
for q in ratios: out.append(f"   nu={q[0]} eps={q[1]}: N0={q[2]} -> N={q[3]}: Sigma (N - N0) = {q[4]:.2f}, log2 B/B0 = {q[5]:.2f}")
out.append("points (N, nu, eps, B at eps, Sigma, Sigma N, condition):")
for r in rows: out.append(f"   N={r[0]} nu={r[1]} eps={r[2]}: B={r[3]:.0f}, Sigma={r[4]:.2f}, Sigma N={r[5]:.2f}, {'law' if r[7] else 'before the law'}")
open("complexity_collapse_results.txt", "w").write("\n".join(out)); print("\n".join(out[:6]))
fig, ax = plt.subplots(figsize=(6, 5)); mk = {0.3: "o", 0.1: "s", 0.03: "^", 0.01: "D"}; col = {0.5: "C0", 1.5: "C1", 2.5: "C2"}
for r in rows: ax.plot(r[5], r[6], mk[r[2]], color=col[r[1]], ms=7, mfc=col[r[1]] if r[7] else "none")
a, b = np.polyfit(x[ok], y[ok], 1); t = np.linspace(0, x.max() + 1, 10); ax.plot(t, a * t + b, "k-", lw=0.8, label=f"fit on the law's points: slope {a:.2f}")
for nu in col: ax.plot([], [], "o", color=col[nu], label=f"$\\nu={nu:g}$")
for eps in mk: ax.plot([], [], mk[eps], color="0.4", label=f"$\\varepsilon/\\sigma_F^2={eps:g}$")
ax.plot([], [], "o", mfc="none", color="0.4", label="open: $B<(L/\\ell)^N$")
ax.set_xlabel("$\\Sigma N$ (bits)"); ax.set_ylabel("$\\log_2 B$ at the accuracy $\\varepsilon$"); ax.legend(fontsize=8, frameon=False, ncol=2); ax.set_title("the samples set by the complexity", fontsize=12)
plt.tight_layout(); plt.savefig("fig_complexity.pdf"); plt.savefig("fig_complexity.png", dpi=110)
