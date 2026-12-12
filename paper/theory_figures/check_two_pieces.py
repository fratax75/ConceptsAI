"""The wave function in two pieces (equation check, section 25).

A. A record that is held: the operator of the evidence T = e^{ell} K (K the step) is not symmetric,
   but it is symmetric in the metric eta = e^{-ell}:  T^T eta = eta T.  Its right and left
   eigenfunctions are e^{+ell/2} psi_a and e^{-ell/2} psi_a with psi_a those of the symmetric
   S = e^{ell/2} K e^{ell/2}; they are biorthogonal, and the posterior is their product psi_0^2.
B. Records that change: no single metric; pi_t and beta_t are two functions.  With
   psi = sqrt(pi beta) and sigma = (1/2) ln(pi/beta), in the limit of small samples
     d(psi^2)/dtau = d/ds [ 2 D psi^2 dsigma/ds ]                    (continuity; ell drops out)
     dsigma/dtau  = D psi''/psi + D (dsigma/ds)^2 + ell               (Hamilton-Jacobi)
C. The gauge: pi -> e^{g} pi, beta -> e^{-g} beta leaves every probability unchanged; moving half
   of the record from one factor to the other is such a change (sigma -> sigma - ell/2).
"""
import numpy as np

rng = np.random.default_rng(0)
n, Lbox = 400, 40.0
s = np.linspace(-Lbox / 2, Lbox / 2, n, endpoint=False)
ds = s[1] - s[0]
k = 2 * np.pi * np.fft.fftfreq(n, d=ds)
D = 0.5


def step_matrix(dt):
    """K = exp(dt D d^2/ds^2) as a matrix (periodic box)."""
    F = np.fft.fft(np.eye(n), axis=0)
    return np.real(np.fft.ifft(np.exp(-D * k**2 * dt)[:, None] * F, axis=0))


def d1(f):
    return np.real(np.fft.ifft(1j * k * np.fft.fft(f)))


def d2(f):
    return np.real(np.fft.ifft(-(k**2) * np.fft.fft(f)))


print("A. a record that is held")
ell = 1.2 * np.exp(-0.5 * (s - 1.0) ** 2 / 1.5**2) + 0.7 * np.exp(-0.5 * (s + 6.0) ** 2 / 0.8**2)
K = step_matrix(1.0)
T = np.exp(ell)[:, None] * K
eta = np.exp(-ell)
lhs, rhs = T.T * eta[None, :], eta[:, None] * T
print("   |T^T eta - eta T| / |T|            = %.1e" % (np.abs(lhs - rhs).max() / np.abs(T).max()))
S = np.exp(ell / 2)[:, None] * K * np.exp(ell / 2)[None, :]
lam, psi = np.linalg.eigh((S + S.T) / 2)
lam, psi = lam[::-1], psi[:, ::-1]
wr, vr = np.linalg.eig(T)
print("   largest imaginary part of the spectrum of T = %.1e" % np.abs(wr.imag).max())
order = np.argsort(-wr.real)
print("   three leading eigenvalues, T and S: ", np.round(wr.real[order][:3], 6), np.round(lam[:3], 6))
phi = np.exp(ell / 2)[:, None] * psi[:, :6]   # right eigenfunctions
chi = np.exp(-ell / 2)[:, None] * psi[:, :6]  # left eigenfunctions
print("   |T phi - lam phi|, |T^T chi - lam chi|   = %.1e, %.1e"
      % (np.abs(T @ phi - phi * lam[:6]).max(), np.abs(T.T @ chi - chi * lam[:6]).max()))
print("   |<chi_a|phi_b> - delta_ab|             = %.1e" % np.abs(chi.T @ phi - np.eye(6)).max())
# forward and backward factors far from both ends
pi_, be_ = np.ones(n), np.ones(n)
for _ in range(400):
    pi_ = T @ pi_; pi_ /= pi_.sum()
    be_ = T.T @ be_; be_ /= be_.sum()
post = pi_ * be_; post /= post.sum()
print("   |pi beta - psi_0^2| (posterior)       = %.1e" % np.abs(post - psi[:, 0] ** 2 / (psi[:, 0] ** 2).sum()).max())
sig = 0.5 * np.log(pi_ / be_); core = psi[:, 0] ** 2 > 1e-6 * (psi[:, 0] ** 2).max()
dev = (sig - ell / 2)[core]
print("   sigma - ell/2 constant over the packet to  %.1e   (sigma = ell/2 + const: a gauge)" % (dev.max() - dev.min()))

print("B. records that change, small samples")
dt, nt = 2.0e-3, 3000
tau = np.arange(nt) * dt


def ell_t(t):
    c = 2.0 * np.sin(0.9 * t) + 0.5 * t
    return 1.5 * np.exp(-0.5 * (s - c) ** 2 / 1.3**2) + 0.4 * np.cos(0.6 * s + 1.3 * t)


Kh = lambda f: np.real(np.fft.ifft(np.exp(-D * k**2 * dt / 2) * np.fft.fft(f)))
ells = [ell_t(t + dt / 2) for t in tau]
P = np.zeros((nt + 1, n)); P[0] = np.exp(-0.5 * s**2 / 9.0)
logn_f = np.zeros(nt + 1)
for i in range(nt):                       # forward: d pi/dtau = D pi'' + ell pi  (Strang)
    f = Kh(np.exp(dt * ells[i]) * Kh(P[i]))
    c = f.sum(); P[i + 1] = f / c; logn_f[i + 1] = logn_f[i] + np.log(c)
B = np.zeros((nt + 1, n)); B[nt] = 1.0 / n
logn_b = np.zeros(nt + 1)
for i in range(nt - 1, -1, -1):           # backward: -d beta/dtau = D beta'' + ell beta
    f = Kh(np.exp(dt * ells[i]) * Kh(B[i + 1]))
    c = f.sum(); B[i] = f / c; logn_b[i] = logn_b[i + 1] + np.log(c)
i0, i1 = nt // 3, 2 * nt // 3
res_c, res_h, scale_c, scale_h = 0.0, 0.0, 0.0, 0.0
for i in range(i0, i1, 50):
    def fields(j):
        p = P[j] * B[j]; p = p / (p.sum() * ds)
        sg = 0.5 * (np.log(P[j]) + logn_f[j] - np.log(B[j]) - logn_b[j])
        return p, sg
    pm, sm = fields(i - 1); p0, s0 = fields(i); pp, sp = fields(i + 1)
    dp, dsg = (pp - pm) / (2 * dt), (sp - sm) / (2 * dt)
    psi0 = np.sqrt(p0)
    cont = d1(2 * D * p0 * d1(s0))
    lt = 0.5 * (ells[i - 1] + ells[i])
    hj = D * d2(psi0) / psi0 + D * d1(s0) ** 2 + lt
    w = p0 > 1e-4 * p0.max()
    # the two logs carry constants in tau; sigma is defined up to a function of tau alone:
    # compare the two sides of the Hamilton-Jacobi equation up to a constant over s
    r = (dsg - hj)[w]; r = r - np.average(r, weights=p0[w])
    res_c = max(res_c, np.abs(dp - cont).max()); scale_c = max(scale_c, np.abs(dp).max())
    res_h = max(res_h, np.abs(r).max()); scale_h = max(scale_h, np.abs((hj - np.average(hj[w], weights=p0[w]))[w]).max())
print("   continuity:       max |d(psi^2)/dtau - d/ds(2 D psi^2 dsigma/ds)| = %.1e  of %.1e" % (res_c, scale_c))
print("   Hamilton-Jacobi:  max |dsigma/dtau - (D psi''/psi + D sigma'^2 + ell)| = %.1e  of %.1e  (over the packet, up to a constant)" % (res_h, scale_h))
j = (i0 + i1) // 2
p = P[j] * B[j]; p /= p.sum()
v = -2 * D * d1(0.5 * (np.log(P[j]) - np.log(B[j])))
mean = lambda jj: (lambda q: (q * s).sum() / q.sum())(P[jj] * B[jj])
print("   velocity of the packet: <v> = %.4f,  d<s>/dtau = %.4f" % ((p * v).sum(), (mean(j + 1) - mean(j - 1)) / (2 * dt)))

print("C. the gauge")
g = 0.3 * np.sin(0.4 * s) + 0.5 * ells[j]
p2 = (np.exp(g) * P[j]) * (np.exp(-g) * B[j]); p2 /= p2.sum()
print("   |posterior after pi -> e^g pi, beta -> e^-g beta  -  before| = %.1e" % np.abs(p2 - p).max())
