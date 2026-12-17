"""Script C of algebra.md section 11.1(e): the one-parameter "field equation" of the game.

A held record on a periodic lattice of N sites is seen through a frame s_t (an integer shift) that performs a random walk,
s_{t+1} = s_t + xi_t, with xi drawn from the lattice kernel K_D(xi) ~ exp(-xi^2 / 4D) (variance 2D in the continuum), in a
white Gaussian background of variance v.  D is the coefficient of the law of the frame, the "metric" p^2 of the stream: the
operator of the evidence is T_t = exp(l(z_t, s)) exp(D p^2).  The evidence ln p(z_{1:T}; D) is computed exactly by the forward
recursion on the N frame states, for a range of D, and the script checks:
  1. Hellmann-Feynman along the stream: d ln p / dD = sum_t E_post[ d ln K_D(Delta_t) / dD ], with Delta_t = s_t - s_{t-1} and
     the expectation over the posterior pair marginals of the frame (forward-backward), against a finite difference;
  2. the stationarity of the evidence in D is the weak field equation: the mean square step of the posterior equals the mean
     square step of the kernel itself,  (1/T) sum_t E_post[Delta_t^2] = <Delta^2>_{K_D},  i.e. the "stress" of the posterior
     sources the law, balanced by the kernel's own term (the complexity of the diffusion);
  3. the maximiser D_hat against the D that generated the stream.

Run: python3 check_field_equation_1d.py > check_field_equation_1d_results.txt
"""
import numpy as np

rng = np.random.default_rng(1)
N, T, v = 64, 400, 0.25
D_true = 1.0
sites = np.arange(N)
dist = (sites[:, None] - sites[None, :] + N // 2) % N - N // 2        # periodic signed distance s' - s
zbar = np.exp(-((sites - N / 2) ** 2) / (2 * 3.0 ** 2))              # the held record, a bump of width 3

def kernel(D):
    K = np.exp(-dist ** 2 / (4 * D))                                  # K[s', s] ~ p(s' | s)
    return K / K.sum(axis=0, keepdims=True)

def msq_kernel(D):
    K = kernel(D)
    return float((K[:, 0] * dist[:, 0] ** 2).sum())                   # <Delta^2> under the kernel

# the stream
Ktrue = kernel(D_true)
s = np.zeros(T, dtype=int); s[0] = rng.integers(N)
for t in range(1, T):
    s[t] = rng.choice(N, p=Ktrue[:, s[t - 1]])
shifts = np.array([np.roll(zbar, k) for k in range(N)])               # shifts[k] = record seen at frame k
Z = shifts[s] + rng.normal(scale=np.sqrt(v), size=(T, N))

# the log-likelihood of each record at each frame, l[t, k]
ell = -((Z[:, None, :] - shifts[None, :, :]) ** 2).sum(-1) / (2 * v) - N / 2 * np.log(2 * np.pi * v)

def forward_backward(D):
    """Evidence, posteriors and posterior pair sums of Delta^2 and of d ln K / dD, by scaled forward-backward."""
    K = kernel(D)
    dlogK = dist ** 2 / (4 * D ** 2) - msq_kernel(D) / (4 * D ** 2)   # d ln K_D(Delta) / dD on the lattice
    alpha = np.zeros((T, N)); c = np.zeros(T)
    a = np.full(N, 1.0 / N) * np.exp(ell[0] - ell[0].max()); c[0] = a.sum(); alpha[0] = a / c[0]
    logZ = np.log(c[0]) + ell[0].max()
    for t in range(1, T):
        a = (K @ alpha[t - 1]) * np.exp(ell[t] - ell[t].max())
        c[t] = a.sum(); alpha[t] = a / c[t]; logZ += np.log(c[t]) + ell[t].max()
    beta = np.zeros((T, N)); beta[-1] = 1.0
    for t in range(T - 2, -1, -1):
        bt = K.T @ (beta[t + 1] * np.exp(ell[t + 1] - ell[t + 1].max()))
        beta[t] = bt / bt.sum()
    post = alpha * beta; post /= post.sum(axis=1, keepdims=True)
    msq_post = 0.0; dlogp = 0.0
    for t in range(1, T):
        pair = (beta[t] * np.exp(ell[t] - ell[t].max()))[:, None] * K * alpha[t - 1][None, :]   # pair[s', s] ~ p(s_t=s', s_{t-1}=s | z)
        pair /= pair.sum()
        msq_post += (pair * dist ** 2).sum()
        dlogp += (pair * dlogK).sum()
    return logZ, post, msq_post / (T - 1), dlogp

print(f"N = {N} sites, T = {T} samples, background variance v = {v}, D_true = {D_true}")
print("\n   D        ln p(z|D)      d ln p/dD (HF)   finite diff      <Delta^2>_post   <Delta^2>_K")
Ds = np.array([0.5, 0.7, 0.85, 1.0, 1.15, 1.3, 1.6, 2.0])
vals = []
for D in Ds:
    logZ, post, msq_post, dlogp = forward_backward(D)
    h = 1e-3
    fd = (forward_backward(D + h)[0] - forward_backward(D - h)[0]) / (2 * h)
    vals.append((D, logZ, dlogp, fd, msq_post, msq_kernel(D)))
    print(f"   {D:.2f}   {logZ:12.4f}   {dlogp:+12.4f}   {fd:+12.4f}   {msq_post:12.4f}   {msq_kernel(D):12.4f}")

# the maximiser by golden search on the evidence, and the stationarity identity there
lo, hi = 0.4, 2.5
for _ in range(40):
    m1 = hi - (hi - lo) * 0.618; m2 = lo + (hi - lo) * 0.618
    if forward_backward(m1)[0] > forward_backward(m2)[0]: hi = m2
    else: lo = m1
D_hat = (lo + hi) / 2
logZ, post, msq_post, dlogp = forward_backward(D_hat)
true_msq = np.mean(((s[1:] - s[:-1] + N // 2) % N - N // 2) ** 2)
print(f"\nD_hat (max of the evidence) = {D_hat:.4f};  D_true = {D_true};  mean square of the true steps = {true_msq:.4f}")
print(f"at D_hat: <Delta^2>_post = {msq_post:.4f}   <Delta^2>_K = {msq_kernel(D_hat):.4f}   (equal: the weak field equation)")
print(f"          d ln p / dD = {dlogp:+.2e}   (zero at the maximiser)")
print(f"the posterior puts the frame at the true site with probability {np.mean(post[np.arange(T), s]):.3f} on average")
