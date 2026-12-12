"""
The profile equation of the nonlinear game (Section 5.4, SI): the fixed point of the evidence in the footprint, with the frame integrated out, from the blurred profile of the linear step.

One component on a ring of M = 200 pixels: footprint w* a Gaussian bump of width a = 4 at pixel 100, of energy E = |w*|^2; context x ~ N(0, 1) with persistence 0.99; frame a shift by s(t)
pixels, s(t+1) = 0.8 s(t) + 2.4 n(t) (spread about 4), rounded to the grid; white background of unit variance. The evidence of the stream in the profile w, per sample,
  l_t[w] = log sum_s p(s) exp( u_t(s)^2 / (2 (1 + |w|^2)) ) - (1/2) log(1 + |w|^2),   u_t(s) = <T_s w, z_t>  (the cross-correlation of the profile with the record at shift s),
has the stationarity  w = (sum_t sum_s post_t(s) xhat_ts T_s^-1 z_t) / (sum_t sum_s post_t(s) (xhat_ts^2 + c_ts)),  with post_t(s) the posterior over the frame, xhat_ts = u_t(s)/(1+|w|^2) the
posterior mean of the context and c_ts = 1/(1 + |w|^2) its variance: the fixed point of the M-step. Averaged over the stream it reads w = A (w* convolved with G_delta), the true profile blurred
by the residual error delta of the frame, with delta set by the Fisher information of the frame in the profile itself, delta^2 = sigma^2 / (<x^2> |w'|^2): a strongly nonlocal nonlinearity
(Snyder-Mitchell), linear in w at given delta, delta from the scalar equation delta^2 = 2 (a^2 + delta^2)^{3/2} / (E a) for a Gaussian footprint (sigma = 1, <x^2> = 1).
Threshold: with y = delta^2/a^2 the scalar equation reads y = kappa (1 + y)^{3/2}, kappa = 2 sigma^2/E, solvable only for kappa <= 2/3^{3/2}, E >= 3 sqrt 3 sigma^2 = 5.2:
below it the nonlinear game has no localised fixed point and the blur runs away.
Peaks: the posterior as a sum over its local maxima, each with its second-order form, the K = 1, 2, 3 largest kept; the evidence recovered against the exact.
Closure: at the fixed point, the evidence per sample under the exact posterior over the grid of shifts against its Laplace form (the Gaussian of the peak integrated), the
spread and excess kurtosis of the exact posterior, and the share of samples with a second mode (above a tenth of the peak).
Measured: starting from the profile of the linear step (the leading eigenvector of C_0, the footprint blurred by the whole spread of the frame), the width of the profile at each iteration of the
fixed point (the Gaussian width a that fits w^2 on its core, |d| <= 10), its agreement with w* (the modulus of the cosine), and the final width against the prediction sqrt(a^2 + delta^2); the evidence per
sample along the iteration.
Start: a second argument chooses the start, 'linear' (the leading eigenvector of C_0, the linear limit's profile), 'random' (a random vector of the records) or 'mean' (the mean record),
to test whether the linear limit is needed or only a start.
Usage: python3 make_profile_equation_test.py energy [linear|random|mean]
"""
import numpy as np, sys
E = float(sys.argv[1]); M = 200; a = 4.0; pix = np.arange(M); rng = np.random.default_rng(21); T = 6000
d = (pix - 100 + M / 2) % M - M / 2; wstar = np.exp(-0.5 * d ** 2 / a ** 2); wstar *= np.sqrt(E) / np.linalg.norm(wstar)
x = np.zeros(T); s = np.zeros(T); x[0] = rng.standard_normal()
for t in range(T - 1): x[t + 1] = 0.99 * x[t] + np.sqrt(1 - 0.99 ** 2) * rng.standard_normal(); s[t + 1] = 0.8 * s[t] + 2.4 * rng.standard_normal()
si = np.rint(s).astype(int); Z = np.stack([np.roll(wstar, k) * x[t] for t, k in enumerate(si)]) + rng.standard_normal((T, M))
grid = np.arange(-15, 16); S = len(grid); mu_s, sd_s = si.mean(), si.std()
def width(w):                                                               # the width of the profile from its core, |d| <= 10, as the Gaussian a that fits w^2 there (a / sqrt 2 is its std)
    c = 100; dd = (pix - c + M / 2) % M - M / 2; core = np.abs(dd) <= 10; e = w[core] ** 2 / (w[core] ** 2).sum(); return np.sqrt(2 * (e * dd[core] ** 2).sum())
def agree(w): return abs(w @ wstar) / (np.linalg.norm(w) * np.linalg.norm(wstar))
def step(w):                                                                 # one iteration of the fixed point, and the evidence per sample
    Tw = np.stack([np.roll(w, k) for k in grid]); U = Z @ Tw.T; n2 = w @ w  # U[t, s] = <T_s w, z_t>
    lp = U ** 2 / (2 * (1 + n2)) - 0.5 * ((grid - mu_s) / sd_s) ** 2; lmax = lp.max(1, keepdims=True); post = np.exp(lp - lmax); Zs = post.sum(1, keepdims=True); post /= Zs
    ev = (lmax[:, 0] + np.log(Zs[:, 0]) - 0.5 * np.log(1 + n2)).mean()
    xhat = U / (1 + n2); num = np.zeros(M); den = (post * (xhat ** 2 + 1 / (1 + n2))).sum()
    for j, k in enumerate(grid): num += (post[:, j] * xhat[:, j]) @ np.roll(Z, -k, axis=1)   # T_s^-1 z = roll back by k
    return num / den, ev
C0 = Z.T @ Z / T; evals, V = np.linalg.eigh(C0); w0 = V[:, -1] * np.sqrt(max(evals[-1] - 1, 1e-6)); w0 *= np.sign(w0 @ wstar)
print(f"energy {E}: true width {width(wstar):.2f} (a = {a}); the linear step's profile (leading eigenvector of C_0): width {width(w0):.2f}, agreement {agree(w0):.3f}, energy {w0 @ w0:.1f}")
START = sys.argv[2] if len(sys.argv) > 2 else "linear"                        # the start: "linear" (the linear limit's profile), "random" (a random vector of the records), "mean" (the mean record)
if START == "random": w0 = rng.standard_normal(M); w0 *= np.sqrt(E) / np.linalg.norm(w0)
elif START == "mean": w0 = Z.mean(0) + 1e-3 * rng.standard_normal(M); w0 *= np.sqrt(E) / np.linalg.norm(w0)
print(f"   start '{START}': width {width(w0):.2f}, agreement {agree(w0):.3f}")
w = w0.copy(); ws = []
for it in range(60):
    w, ev = step(w); ws.append((it + 1, width(w), agree(w), w @ w, ev))
    if it < 5 or (it + 1) % 5 == 0: print(f"   iteration {it + 1:2d}: width {width(w):.2f}, agreement {agree(w):.4f}, energy {w @ w:.1f}, evidence per sample {ev:.3f}")
kappa = 2.0 / E; Ec = 3 * np.sqrt(3)                                     # y = delta^2/a^2 solves y = kappa (1 + y)^{3/2}; a solution exists only for kappa <= 2/3^{3/2}, i.e. E >= 3 sqrt 3
if E > Ec:
    y = 0.0
    for _ in range(200): y = kappa * (1 + y) ** 1.5
    print(f"   prediction: residual blur delta = {np.sqrt(y) * a:.2f} pixels, fixed-point width a sqrt(1 + delta^2/a^2) = {a * np.sqrt(1 + y):.2f}; measured final width {width(w):.2f}, "
          f"agreement with w* {agree(w):.4f}; the frame's spread {sd_s:.2f} pixels blurred the linear step's profile to {width(w0):.2f}")
else: print(f"   prediction: no localised fixed point, E = {E} below the threshold E_c = 3 sqrt 3 = {Ec:.2f} of the nonlinear game; measured final width {width(w):.2f}, agreement {agree(w):.4f}")
print(f"   threshold of the nonlinear game: E_c = 3 sqrt 3 sigma^2 = {Ec:.2f}, independent of the width of the footprint")
# the closure: the evidence under the exact posterior over the grid of shifts against the evidence under its Laplace form, at the fixed point
Tw = np.stack([np.roll(w, k) for k in grid]); U = Z @ Tw.T; n2 = w @ w; lp = U ** 2 / (2 * (1 + n2)) - 0.5 * ((grid - mu_s) / sd_s) ** 2
lmax = lp.max(1); ev_exact = (lmax + np.log(np.exp(lp - lmax[:, None]).sum(1))).mean()                    # log sum over the grid (unit spacing)
j = lp.argmax(1); jj = np.clip(j, 1, S - 2); c = lp[np.arange(T), jj + 1] + lp[np.arange(T), jj - 1] - 2 * lp[np.arange(T), jj]   # the curvature at the peak, from three points
curv = np.minimum(c, -1e-3); ev_laplace = (lmax + 0.5 * np.log(2 * np.pi / -curv)).mean()                 # the Gaussian of the peak, integrated
post = np.exp(lp - lmax[:, None]); post /= post.sum(1, keepdims=True); m = (post * grid).sum(1); v = (post * (grid - m[:, None]) ** 2).sum(1)
kurt = ((post * (grid - m[:, None]) ** 4).sum(1) / v ** 2 - 3)                                            # excess kurtosis of the exact posterior over the shift
loc = (post[:, 1:-1] > post[:, :-2]) & (post[:, 1:-1] >= post[:, 2:]) & (post[:, 1:-1] > 0.1 * post.max(1, keepdims=True))   # local maxima above a tenth of the peak
sep = np.array([np.sum(loc[t] & (np.abs(np.arange(1, S - 1) - j[t]) > 2)) > 0 for t in range(T)])                           # a second peak, more than two pixels from the main one
print(f"   closure: evidence per sample exact {ev_exact:.3f}, Laplace {ev_laplace:.3f}, difference {ev_exact - ev_laplace:+.3f} nats ({100 * (ev_exact - ev_laplace) / ev_exact:.1f}%); "
      f"posterior over the shift: spread {np.sqrt(v).mean():.2f} px, excess kurtosis {np.median(kurt):+.2f} (median), share of samples with a second peak above 1/10 of the main one {sep.mean():.2f}")
# the posterior as a sum over peaks: at the fixed point, each local maximum of the log-weight on the grid with its own second-order (Gaussian) form, the K largest kept;
# the evidence recovered by the mixture against the exact one, for K = 1, 2, 3 (K = 1 is the Gaussian step above)
ev_mix = {}
for K in (1, 2, 3):
    tot = np.zeros(T)
    for t in range(T):
        lpt = lp[t]; pk = [j for j in range(1, S - 1) if lpt[j] > lpt[j - 1] and lpt[j] >= lpt[j + 1]]
        pk = sorted(pk, key=lambda j: -lpt[j])[:K]
        contrib = [lpt[j] + 0.5 * np.log(2 * np.pi / max(-(lpt[j + 1] + lpt[j - 1] - 2 * lpt[j]), 1e-3)) for j in pk]
        tot[t] = np.logaddexp.reduce(contrib) if contrib else lmax[t]
    ev_mix[K] = tot.mean()
print("   peaks: evidence per sample exact {:.3f}; with 1, 2, 3 peaks {:.3f}, {:.3f}, {:.3f}; loss {:.1f}%, {:.1f}%, {:.1f}%".format(
    ev_exact, ev_mix[1], ev_mix[2], ev_mix[3], *[100 * (ev_exact - ev_mix[K]) / ev_exact for K in (1, 2, 3)]))
open(f"profile_equation_results_{E:g}.txt", "w").write("\n".join(f"{it} {wd:.3f} {ag:.4f} {en:.2f} {ev:.4f}" for it, wd, ag, en, ev in ws))
