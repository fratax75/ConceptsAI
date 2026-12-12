"""The wave function of the frame along a stream: one action, a bound, and the packet (equation check, section 27).

One frame parameter, a record that moves, small samples:  d pi/dtau = L pi,  -d beta/dtau = L beta,
L = D p^2 + ell(s, tau).   psi^2 = pi beta / Z (the posterior),  sigma = (1/2) ln(pi/beta),  v = -2 D dsigma/ds.

A. The bound.  For any psi^2 and velocity v that obey the continuity equation,
     ln Z  >=  int dtau [ <ell> - D int psi'^2 - (1/4D) int psi^2 v^2 ]  +  (H_T - H_0)/2  -  KL(q_0 || p_0),
   H the entropy of psi^2, p_0 the density of the frame before the stream; equality for the exact pair.
B. The equations of the frame are Ehrenfest's:  d<M>/dtau = <[M, L]>,  <M> = <beta|M|pi>/<beta|pi>,
   for M = s:  d<s>/dtau = -2D <sigma'>;   for M = p:  d<sigma'>/dtau = <ell'>.
C. The Gaussian packet, psi^2 = N(m, C), v linear: the bound is a functional of m(tau), C(tau),
     int dtau [ <ell>_{m,C} - D/(4C) - mdot^2/(4D) - Cdot^2/(16 D C) ] + (1/4) ln(C_T/C_0) - KL_0,
   made largest over the two functions; compared with the exact evidence, mean and variance.
   At the largest value:  m'' = -2D <ell'>,  and with B = -Cdot/(4DC):  Bdot = 2 D B^2 + <ell''> + D/(2 C^2).
"""
import numpy as np
from scipy.optimize import minimize

D, T = 0.5, 6.0
n, half = 1024, 30.0
s = np.linspace(-half, half, n, endpoint=False); ds = s[1] - s[0]
k = 2 * np.pi * np.fft.fftfreq(n, d=ds)
A0, w = 1.5, 1.3
cen = lambda t: 2.0 * np.sin(0.9 * t) + 0.5 * t
ell = lambda t: A0 * np.exp(-0.5 * (s - cen(t)) ** 2 / w**2)
V0 = 9.0
p0 = np.exp(-0.5 * s**2 / V0); p0 /= p0.sum() * ds

dt = 1.0e-3; nt = int(round(T / dt)); tau = np.arange(nt + 1) * dt
Kh = lambda f: np.real(np.fft.ifft(np.exp(-D * k**2 * dt / 2) * np.fft.fft(f)))
d1 = lambda f: np.real(np.fft.ifft(1j * k * np.fft.fft(f)))
P = np.zeros((nt + 1, n)); P[0] = p0; lf = np.zeros(nt + 1)
for i in range(nt):
    f = Kh(np.exp(dt * ell(tau[i] + dt / 2)) * Kh(P[i])); c = f.sum() * ds
    P[i + 1] = f / c; lf[i + 1] = lf[i] + np.log(c)
lnZ = lf[-1]
Bk = np.zeros((nt + 1, n)); Bk[nt] = 1.0; lb = np.zeros(nt + 1)
for i in range(nt - 1, -1, -1):
    f = Kh(np.exp(dt * ell(tau[i] + dt / 2)) * Kh(Bk[i + 1])); c = f.max()
    Bk[i] = f / c; lb[i] = lb[i + 1] + np.log(c)
post = np.maximum(P * Bk, 0.0); post /= post.sum(1, keepdims=True) * ds
m_ex = (post * s).sum(1) * ds; C_ex = (post * (s - m_ex[:, None]) ** 2).sum(1) * ds
print("exact:  ln Z = %.6f  (free frame: 0);  posterior mean from %.3f to %.3f, variance from %.3f to %.3f"
      % (lnZ, m_ex[0], m_ex[-1], C_ex[0], C_ex[-1]))

print("A. the bound at the exact pair")
sig = 0.5 * (np.log(np.maximum(P, 1e-300)) - np.log(np.maximum(Bk, 1e-300)))
tot = 0.0
for i in range(nt + 1):
    p = post[i]; psi = np.sqrt(p); wgt = 0.5 if i in (0, nt) else 1.0
    mask = p > 1e-12 * p.max()
    v = -2 * D * np.gradient(sig[i], ds); v[~mask] = 0.0          # where the posterior vanishes sigma is not defined
    tot += wgt * dt * ((p * ell(tau[i])).sum() * ds - D * (np.gradient(psi, ds) ** 2).sum() * ds - (p * v**2).sum() * ds / (4 * D))
ent = lambda p: -(p[p > 0] * np.log(p[p > 0])).sum() * ds
kl0 = (post[0][post[0] > 0] * np.log(post[0][post[0] > 0] / p0[post[0] > 0])).sum() * ds
bound = tot + 0.5 * (ent(post[-1]) - ent(post[0])) - kl0
print("   bound = %.6f   ln Z = %.6f   difference = %.1e" % (bound, lnZ, bound - lnZ))

print("B. Ehrenfest")
avg = lambda i, f: (post[i] * f).sum() * ds
for t0 in (1.5, 3.0, 4.5):
    i = int(round(t0 / dt)); h = 20
    dsig = lambda j: np.where(post[j] > 1e-12 * post[j].max(), np.gradient(sig[j], ds), 0.0)
    lhs1 = (m_ex[i + h] - m_ex[i - h]) / (2 * h * dt); rhs1 = -2 * D * avg(i, dsig(i))
    lhs2 = (avg(i + h, dsig(i + h)) - avg(i - h, dsig(i - h))) / (2 * h * dt); rhs2 = avg(i, np.gradient(ell(tau[i]), ds))
    print("   tau = %.1f:  d<s>/dtau = %+.5f, -2D<sigma'> = %+.5f;   d<sigma'>/dtau = %+.5f, <ell'> = %+.5f" % (t0, lhs1, rhs1, lhs2, rhs2))

print("C. the Gaussian packet along the stream")
K = 120; tk = np.linspace(0, T, K + 1); dk = T / K; tm = 0.5 * (tk[1:] + tk[:-1])
def parts(m, C, t):
    S = w**2 + C; g = A0 * w / np.sqrt(S) * np.exp(-0.5 * (m - cen(t)) ** 2 / S)
    return g, -g * (m - cen(t)) / S, g * ((m - cen(t)) ** 2 / S**2 - 1 / S)      # <ell>, <ell'>, <ell''>
def neg_bound(x):
    m, C = x[:K + 1], np.exp(x[K + 1:])
    mm, Cm = 0.5 * (m[1:] + m[:-1]), 0.5 * (C[1:] + C[:-1]); md, Cd = np.diff(m) / dk, np.diff(C) / dk
    integ = parts(mm, Cm, tm)[0] - D / (4 * Cm) - md**2 / (4 * D) - Cd**2 / (16 * D * Cm)
    kl = 0.5 * (C[0] / V0 + m[0] ** 2 / V0 - 1 - np.log(C[0] / V0))
    return -(integ.sum() * dk + 0.25 * np.log(C[-1] / C[0]) - kl)
x0 = np.concatenate([cen(tk), np.log(np.full(K + 1, 0.6))])
res = minimize(neg_bound, x0, method="L-BFGS-B", options=dict(maxiter=20000, maxfun=2000000, ftol=1e-13, gtol=1e-9))
m, C = res.x[:K + 1], np.exp(res.x[K + 1:])
ii = np.round(tk / dt).astype(int)
print("   bound of the Gaussian packet = %.5f   ln Z = %.5f   missed: %.5f (%.2f %%)" % (-res.fun, lnZ, lnZ + res.fun, 100 * (lnZ + res.fun) / lnZ))
print("   mean:     largest |m - exact| = %.4f  (the record moves over %.2f)" % (np.abs(m - m_ex[ii]).max(), np.ptp(cen(tk))))
print("   variance: packet from %.3f to %.3f (exact %.3f to %.3f); largest |C - exact|/exact = %.3f"
      % (C[0], C[-1], C_ex[0], C_ex[-1], (np.abs(C - C_ex[ii]) / C_ex[ii]).max()))
mdd = (m[2:] - 2 * m[1:-1] + m[:-2]) / dk**2; f1 = -2 * D * parts(m[1:-1], C[1:-1], tk[1:-1])[1]
Bq = -np.gradient(C, dk) / (4 * D * C); Bd = np.gradient(Bq, dk)
f2 = 2 * D * Bq**2 + parts(m, C, tk)[2] + D / (2 * C**2)
sl = slice(8, -8)
print("   Newton:   largest |m'' + 2D<ell'>| = %.3f  of  %.3f" % (np.abs(mdd - f1)[sl].max(), np.abs(f1)[sl].max()))
print("   width:    largest |Bdot - (2DB^2 + <ell''> + D/2C^2)| = %.3f  of  %.3f" % (np.abs(Bd - f2)[sl].max(), np.abs(parts(m, C, tk)[2])[sl].max()))
