"""
Compression of the field by the eigenfunctions of its prior, in one or two components, with the matched prior or the prior of Section 4.

Periodic grid on [0, 2)^N (4096 nodes in one component, 256^2 in two). Response: a Gaussian field of Matern spectrum of index nu, length 0.3, unit variance, synthesised on the grid.
Samples at Btr = 4000 random nodes (error 1e-4), 3000 other nodes for the error, relative to the variance. The prior is stationary, so its eigenfunctions are the Fourier modes,
ordered by wavenumber; the compressed field keeps the k of longest wavelength (cosine and sine) and is the posterior mean of Bayesian linear regression on them, from the
sufficient statistics Phi'Phi/s^2 + Lambda^-1 (k x k) and Phi'y/s^2 (k). Priors: matern (the spectrum of the response); sec4 (C = 1/(beta (sigma^2 k^2 + lambda k^2m)), sigma^2 the
cloud of Btr uniform samples, m in {2, 3} (m > N/2), lambda and beta by the evidence of the compressed field at the largest k, computed in the basis with k x k matrices).
Printed: the error against k and its slope (predicted -2 nu / N); and the modes needed for the error of the full field (matched prior) trained on B samples.
Usage: python3 make_pca_test2.py N nu prior
"""
import sys, numpy as np
def run(N, nu, prior, reps=2, Btr=4000):
    n = 4096 if N == 1 else 256; L = 2.0; ell = 0.3
    k1 = 2 * np.pi * np.fft.fftfreq(n, d=L / n)
    if N == 1: KX = [k1]; K2 = k1 ** 2
    else: KX = np.meshgrid(k1, k1, indexing="ij"); K2 = KX[0] ** 2 + KX[1] ** 2
    Sm = (2 * nu / ell ** 2 + K2) ** (-(nu + N / 2)); Sm[(0,) * N] = 0; Sm = Sm / Sm.sum()
    # the modes: one representative of each pair +-k, ordered by |k|
    idx = np.array(np.unravel_index(np.arange(K2.size), K2.shape)).T
    kv = np.stack([KX[a].ravel() for a in range(N)], 1); k2v = K2.ravel()
    half = [i for i in range(K2.size) if k2v[i] > 0 and (tuple(kv[i]) > tuple(-kv[i]))]
    half = np.array(sorted(half, key=lambda i: k2v[i]))
    ks = [16, 32, 64, 128, 256, 512] if N == 1 else [32, 64, 128, 256, 512, 1024]
    Bfull = ks; ec = np.zeros((reps, len(ks))); ef = np.zeros((reps, len(Bfull))); chosen = []
    coords = idx * (L / n)
    for rep in range(reps):
        rng = np.random.default_rng(3 + rep + 10 * N + int(10 * nu))
        Wn = rng.standard_normal(K2.shape) + 1j * rng.standard_normal(K2.shape)
        f = np.real(np.fft.ifftn(np.sqrt(Sm) * Wn)); f = (f - f.mean()) / f.std(); fl = f.ravel()
        perm = rng.permutation(K2.size); tr = perm[:Btr]; te = perm[Btr:Btr + 3000]
        y = fl[tr] + 1e-4 * rng.standard_normal(Btr); s2n = 1e-8
        kmax = ks[-1] // 2; sel = half[:kmax]
        def feats(nodes, m):
            ph = coords[nodes] @ kv[sel[:m]].T; return np.c_[np.cos(ph), np.sin(ph)]
        Phi_all = feats(tr, kmax); Pq_all = feats(te, kmax); k2s = k2v[sel]
        if prior == "matern":
            lam_m = Sm.ravel()[sel] * K2.size; lam_m = lam_m / 1.0
            scale_fit = lambda lam: lam
        sig2 = (2.0 / Btr) ** 2 / 12 if N == 1 else (4.0 / Btr) / (4 * np.pi)
        if prior == "sec4":
            def logev(lam):
                lam2 = np.r_[lam, lam]; G = Phi_all.T @ Phi_all / s2n + np.diag(1 / lam2); h = Phi_all.T @ y / s2n
                cf = np.linalg.cholesky(G); w = np.linalg.solve(G, h)
                return -0.5 * (y @ y / s2n - h @ w) - np.sum(np.log(np.diag(cf))) - 0.5 * np.sum(np.log(lam2))
            best = (-np.inf, None)
            for m in (2, 3):
                for lr in 10.0 ** np.arange(-6, 3.1, 1.0):
                    for bs in 10.0 ** np.arange(-4, 6.1, 1.0):
                        lam = 1.0 / (bs * (sig2 * k2s + lr * sig2 * k2s ** m))
                        le = logev(lam)
                        if le > best[0]: best = (le, lam, (m, lr, bs))
            lam_m = best[1]; chosen.append(best[2])
        for j, k in enumerate(ks):
            m = k // 2; Phi = np.c_[Phi_all[:, :m], Phi_all[:, kmax:kmax + m]]; Pq = np.c_[Pq_all[:, :m], Pq_all[:, kmax:kmax + m]]
            lam2 = np.r_[lam_m[:m], lam_m[:m]]
            G = Phi.T @ Phi / s2n + np.diag(1 / lam2); h = Phi.T @ y / s2n            # the sufficient statistics
            ec[rep, j] = np.mean((Pq @ np.linalg.solve(G, h) - fl[te]) ** 2)
        kern = np.real(np.fft.ifftn(Sm * K2.size)).ravel()
        for j, B in enumerate(Bfull):
            tb = tr[:B]; d = (idx[tb][:, None, :] - idx[tb][None, :, :]) % n; ii = np.ravel_multi_index(tuple(d[..., a] for a in range(N)), K2.shape)
            Kt = kern[ii] + 1e-8 * np.eye(B); dq = (idx[te][:, None, :] - idx[tb][None, :, :]) % n; iq = np.ravel_multi_index(tuple(dq[..., a] for a in range(N)), K2.shape)
            ef[rep, j] = np.mean((kern[iq] @ np.linalg.solve(Kt, y[:B]) - fl[te]) ** 2)
    e1 = np.median(ec, 0); e2 = np.median(ef, 0); sl = np.polyfit(np.log(ks[1:5]), np.log(e1[1:5]), 1)[0]
    print(f"N={N} nu={nu} prior={prior}: slope of the compressed error against k {sl:.2f}, predicted {-2*nu/N:.2f}" + (f"; evidence chose (m, lambda/sigma^2 ratio, beta) {chosen}" if chosen else ""))
    print("   k       " + " ".join(f"{k:8d}" for k in ks)); print("   err(k)  " + " ".join(f"{e:8.1e}" for e in e1))
    out = []
    for B, e in zip(Bfull[2:], e2[2:]):
        if e > e1.min():
            kneed = np.exp(np.interp(-np.log(e), -np.log(e1), np.log(ks))); out.append(f"B={B}: k={kneed:.0f} ({kneed/B:.2f} B)")
    print("   full field (matched prior) with B samples: " + " ".join(f"{e:8.1e}" for e in e2) + "\n   modes needed for the same error: " + "; ".join(out))
if __name__ == "__main__":
    run(int(sys.argv[1]), float(sys.argv[2]), sys.argv[3])
