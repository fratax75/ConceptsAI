"""loop_lib.py -- shared pieces of the loop of the first step (forward-backward on a periodic grid of shifts, closures, accelerators). 2026-12-03."""
import numpy as np
F = lambda v, ax=-1: np.fft.fft(v, axis=ax); iF = lambda v, ax=-1: np.real(np.fft.ifft(v, axis=ax))
def ring_dist(N): x = np.arange(N); return (x + N // 2) % N - N // 2
def kernel1(D, N):
    d = ring_dist(N); k = np.exp(-d ** 2 / (4 * D)); return k / k.sum()
def D_from_msd(msd, N):
    Ds = np.exp(np.linspace(np.log(0.02), np.log(80), 600)); d = ring_dist(N)
    var = np.array([np.sum(kernel1(D_, N) * d ** 2) for D_ in Ds]); return float(np.interp(msd, var, Ds))
def forward_backward(L, K_ft, Kd2_fts, shape):
    """L: (T, M) log-likelihood of each record at each frame (M = prod(shape)); K_ft: FFT of the step kernel on the grid of frames;
    Kd2_fts: list of FFTs of kernel * (step along axis a)^2. Returns posterior (T, M), mean square step per axis (averaged over t), log evidence."""
    T = L.shape[0]; lmax = L.max(1, keepdims=True); E = np.exp(L - lmax)
    fft = lambda v: np.fft.fftn(v.reshape(shape)); ifft = lambda v: np.real(np.fft.ifftn(v)).ravel()
    alpha = np.zeros_like(E); cs = np.zeros(T)
    a = E[0] / E.shape[1]; cs[0] = a.sum(); alpha[0] = a / cs[0]
    for t in range(1, T):
        a = np.maximum(E[t] * ifft(fft(alpha[t - 1]) * K_ft), 0); cs[t] = a.sum(); alpha[t] = a / cs[t]
    beta = np.ones_like(E)
    for t in range(T - 2, -1, -1):
        beta[t] = np.maximum(ifft(fft(E[t + 1] * beta[t + 1]) * np.conj(K_ft)), 0) / cs[t + 1]
    post = alpha * beta; post /= post.sum(1, keepdims=True)
    msd = [np.mean([np.sum(E[t + 1] * beta[t + 1] * ifft(fft(alpha[t]) * Kf)) / cs[t + 1] for t in range(T - 1)]) for Kf in Kd2_fts]
    return post, msd, float(np.sum(np.log(cs)) + lmax.sum())
def squarem(themap, th0, tol=1e-6, maxit=500):
    """SqS3 with fallback; themap(th) -> (new th, evidence at th). Returns th, number of maps, evidences."""
    th = th0.copy(); evs = []; nm = 0
    for it in range(maxit):
        th1, ev0 = themap(th); th2, _ = themap(th1); nm += 2
        r = th1 - th; v = th2 - 2 * th1 + th; al = -np.linalg.norm(r) / max(np.linalg.norm(v), 1e-300); al = min(al, -1.0)
        thn = th - 2 * al * r + al ** 2 * v; thn2, evn = themap(thn); nm += 1
        if not np.isfinite(evn) or evn < ev0 - 1e-9: thn2, evn = th2, ev0
        evs.append(evn)
        if it > 1 and abs(evs[-1] - evs[-2]) < tol: return thn2, nm, evs
        th = thn2
    return th, nm, evs
def plain(themap, th0, tol=1e-6, maxit=3000, tau_schedule=None, kick=None, rng=None):
    """plain loop; with tau_schedule, 30 turns at each temperature first. kick: (number of leading entries, size) of a small random push given at each temperature,
    since the flat record is a fixed point of the loop at any temperature (the symmetric phase of the annealing) and has to be pushed out of it."""
    th = th0.copy(); evs = []; nm = 0
    if tau_schedule:
        for tau in tau_schedule:
            if kick is not None:
                th = th.copy(); th[:kick[0]] += kick[1] * rng.standard_normal(kick[0])
            for _ in range(30): th, _ = themap(th, tau); nm += 1
    for it in range(maxit):
        th, ev = themap(th); nm += 1; evs.append(ev)
        if it > 2 and abs(evs[-1] - evs[-2]) < tol: break
    return th, nm, evs
def circ_mean(p, N):
    x = np.arange(N); return (np.angle(np.sum(p * np.exp(2j * np.pi * x / N), -1)) * N / (2 * np.pi)) % N
