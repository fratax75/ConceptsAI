"""
The cloud average of the error of exponent p (Section 4.1, working): with a Gaussian cloud and the field expanded to first order across it, the error of a sample
averaged over its cloud is E = <|r - sigma Z|^p>, Z standard normal, sigma^2 = grad F^T Sigma grad F. Checked against Monte Carlo:
  the closed form  E = sigma^p c_p 1F1(-p/2; 1/2; -r^2/(2 sigma^2)),  c_p = 2^(p/2) Gamma((p+1)/2)/sqrt(pi);
  the fitted regime (|r| << sigma):  E ~ c_p sigma^p + (p(p-1)/2) c_(p-2) sigma^(p-2) r^2;
  the regime of a large residual (|r| >> sigma):  E ~ |r|^p + (p(p-1)/2) |r|^(p-2) sigma^2;
  for p = 2 both are exactly r^2 + sigma^2.
"""
import numpy as np
from scipy.special import hyp1f1, gamma
rng = np.random.default_rng(0); Z = rng.standard_normal(4_000_000)
c = lambda p: 2 ** (p / 2) * gamma((p + 1) / 2) / np.sqrt(np.pi)
def closed(r, s, p): return s ** p * c(p) * hyp1f1(-p / 2, 0.5, -r ** 2 / (2 * s ** 2))
print(" p     r     sigma   Monte Carlo   closed form   fitted approx   large-r approx")
for p in (2.0, 3.0, 4.0, 6.0):
    for r, s in ((0.05, 1.0), (0.5, 1.0), (1.0, 1.0), (3.0, 0.3), (10.0, 0.5)):
        mc = np.mean(np.abs(r - s * Z) ** p); cf = closed(r, s, p)
        fit = c(p) * s ** p + p * (p - 1) / 2 * c(p - 2) * s ** (p - 2) * r ** 2
        big = abs(r) ** p + p * (p - 1) / 2 * abs(r) ** (p - 2) * s ** 2
        print(f"{p:4.1f} {r:6.2f} {s:6.2f}   {mc:11.5g}   {cf:11.5g}   {fit:13.5g}   {big:14.5g}")
