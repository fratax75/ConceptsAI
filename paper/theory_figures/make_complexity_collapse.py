"""
The complexity as the one number that sets the samples (Section 4, Fig. 2): the data collapse of the learning curves of complexity_curves_results.txt (make_complexity_curves.py:
responses Gaussian fields of Matern spectrum, L = 2, l = 0.5, sigma_F^2 = 1, nu in {3/2, 5/2}, N = 1..4, errors at B = 30 to 6000, medians of two draws).

The law B = C_nu 2^{Sigma(eps) N}, Sigma(eps) = log2(L/l) + log2(sigma_F^2/eps)/(2 nu): every parameter enters the samples through one number per component, up to the constant C_nu of the
family that a scaling law leaves open. For each curve and each accuracy eps in {50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.2, 0.1}% of the variance within the range of the curve, the B at which the error
crosses eps is read by interpolation of log(error) against log(B).
  (a) the collapse: log2 B against Sigma(eps) N; a line fitted per family (slope predicted 1; the intercept is log2 C_nu).
  (b) the universal line: the ratio B(N)/B(N0) at the same accuracy and smoothness, N0 the smallest dimension that crosses eps, cancels C_nu; the law predicts log2 B(N)/B(N0) = Sigma(eps) (N - N0)
      with no constant; the slope through the origin over all ratios, by family, and the scatter; the anchor B(N = 1, eps = 1%).
Output: complexity_collapse_results.txt, and the arrays for make_fig_scaling.py (import).
Usage: python3 make_complexity_collapse.py
"""
import re, numpy as np
Bs = np.array([30, 60, 125, 250, 500, 1000, 2000, 4000, 6000]); L_over_l = 4.0; s2 = 1.0; EPS = [0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001]
curves = {}
for l in open("complexity_curves_results.txt").read().strip().split("\n"):
    N = int(re.search(r"N=(\d)", l).group(1)); nu = 1.5 if "nu=3/2" in l else 2.5
    curves[(N, nu)] = np.array([float(x) for x in re.search(r"errors ([\d.e+\- ]+?) +\(", l).group(1).split()])
def B_at(N, nu, eps):
    e = curves[(N, nu)]
    if eps < e.min() or eps > e.max(): return None
    return float(np.exp(np.interp(np.log(eps), np.log(e[::-1]), np.log(Bs[::-1]))))
Sigma = lambda nu, eps: np.log2(L_over_l) + np.log2(s2 / eps) / (2 * nu)
points = [(N, nu, eps, B_at(N, nu, eps)) for (N, nu) in sorted(curves) for eps in EPS if B_at(N, nu, eps)]
points = [(N, nu, eps, b, Sigma(nu, eps) * N, np.log2(b), b > L_over_l ** N) for N, nu, eps, b in points]
ratios = []
for nu in (1.5, 2.5):
    for eps in EPS:
        av = [(N, B_at(N, nu, eps)) for N in (1, 2, 3, 4)]; av = [(N, b) for N, b in av if b]
        if len(av) < 2: continue
        N0, B0 = av[0]
        for N, b in av[1:]: ratios.append((nu, eps, N0, N, Sigma(nu, eps) * (N - N0), np.log2(b / B0), b > L_over_l ** N))
fam = {}
for nu in (1.5, 2.5):
    x = np.array([p[4] for p in points if p[1] == nu]); y = np.array([p[5] for p in points if p[1] == nu]); fam[nu] = np.polyfit(x, y, 1)
xr = np.array([q[4] for q in ratios]); yr = np.array([q[5] for q in ratios]); slope = float((xr * yr).sum() / (xr ** 2).sum()); scatter = float(np.std(yr - slope * xr))
anchor = B_at(1, 2.5, 0.01)
if __name__ == "__main__":
    out = [f"collapse (a): {len(points)} points; per family: " + "; ".join(f"nu={nu}: slope {fam[nu][0]:.2f}, intercept {fam[nu][1]:.2f} (C = {2 ** fam[nu][1]:.1f})" for nu in fam),
           f"universal line (b): {len(ratios)} ratios, slope through the origin {slope:.3f}, scatter {scatter:.2f} bits (a factor {2 ** scatter:.2f} in B); "
           + "; ".join(f"nu={nu}: slope {(xr[s] * yr[s]).sum() / (xr[s] ** 2).sum():.3f} on {s.sum()} ratios" for nu in (1.5, 2.5) for s in [np.array([q[0] == nu for q in ratios])]),
           f"anchor: one component at 1% error, nu = 5/2, needs B = {anchor:.0f} samples (nu = 3/2 is below 1% already at 30)",
           "ratios (nu, eps, N0 -> N, Sigma (N - N0), log2 B/B0, law regime):"] + [f"   {q[0]} {q[1]} {q[2]}->{q[3]}: {q[4]:.2f} {q[5]:.2f} {q[6]}" for q in ratios]
    open("complexity_collapse_results.txt", "w").write("\n".join(out)); print("\n".join(out[:3]))
