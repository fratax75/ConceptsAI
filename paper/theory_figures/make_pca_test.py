"""
Compression of the field by the eigenfunctions of its prior (principal components of the prior): a test in one component.

Periodic context [0, 2). Response: a Gaussian field of Matern spectrum of index nu, length 0.3, unit variance, synthesised from 4096 Fourier modes. B samples uniform, error 1e-4.
The prior: the matched Matern spectrum (stationary, so its eigenfunctions are the Fourier modes, ordered by wavenumber). The compressed field keeps the k modes of longest
wavelength and is the posterior mean of Bayesian linear regression on them: it stores the k x k matrix Phi'Phi/s^2 + Lambda^-1 and the k-vector Phi'y/s^2, whatever B.
Measured on 4000 new contexts, relative to the variance: (1) the error against k at B = 4000, and its slope, predicted -2 nu; (2) the error of the full field with B samples
(exact posterior mean with the Matern kernel), to compare k modes with B = k samples.
Usage: python3 make_pca_test.py nu
"""
import sys, numpy as np
def run(nu, reps=3):
    L = 2.0; M = 4096; kk = 2 * np.pi * np.fft.rfftfreq(M, d=L / M)[1:]; ell = 0.3
    S = (2 * nu / ell ** 2 + kk ** 2) ** (-(nu + 0.5)); S = S / (2 * S.sum())          # variance per cos and per sin mode, total variance 1
    ks = [8, 16, 32, 64, 128, 256]; Bfull = [8, 16, 32, 64, 128, 256]; Bbig = 4000
    ec = np.zeros((reps, len(ks))); ef = np.zeros((reps, len(Bfull)))
    for rep in range(reps):
        rng = np.random.default_rng(5 + rep + int(10 * nu))
        A = rng.standard_normal(len(kk)) * np.sqrt(S); Bc = rng.standard_normal(len(kk)) * np.sqrt(S)
        F = lambda x: (np.cos(np.outer(x, kk)) @ A + np.sin(np.outer(x, kk)) @ Bc)
        xq = rng.uniform(0, L, 4000); fq = F(xq)
        xs = rng.uniform(0, L, Bbig); ys = F(xs) + 1e-4 * rng.standard_normal(Bbig)
        for j, k in enumerate(ks):
            nm = k // 2; kw = kk[:nm]
            Phi = np.c_[np.cos(np.outer(xs, kw)), np.sin(np.outer(xs, kw))]; lam = np.r_[S[:nm], S[:nm]]
            G = Phi.T @ Phi / 1e-8 + np.diag(1 / lam); h = Phi.T @ ys / 1e-8           # the sufficient statistics, k x k and k
            w = np.linalg.solve(G, h); Pq = np.c_[np.cos(np.outer(xq, kw)), np.sin(np.outer(xq, kw))]
            ec[rep, j] = np.mean((Pq @ w - fq) ** 2)
        dgrid = np.linspace(0, L, 40001); ktab = np.cos(np.outer(dgrid, kk)) @ (2 * S)          # the kernel tabulated, periodic in L
        kern = lambda d: np.interp(np.mod(d, L), dgrid, ktab)
        for j, B in enumerate(Bfull):
            xb = xs[:B]; yb = ys[:B]; K = kern(xb[:, None] - xb[None, :]) + 1e-8 * np.eye(B)
            ef[rep, j] = np.mean((kern(xq[:, None] - xb[None, :]) @ np.linalg.solve(K, yb) - fq) ** 2)
    e1 = np.median(ec, 0); e2 = np.median(ef, 0)
    sl = np.polyfit(np.log(ks[1:5]), np.log(e1[1:5]), 1)[0]
    print(f"nu={nu}: compressed field with k modes (B = {Bbig}): slope {sl:.2f}, predicted {-2*nu:.1f}")
    print("   k      " + " ".join(f"{k:8d}" for k in ks)); print("   err(k) " + " ".join(f"{e:8.1e}" for e in e1))
    print("   full field with B = k samples: " + " ".join(f"{e:8.1e}" for e in e2) + "   ratio full/compressed: " + " ".join(f"{a/b:6.1f}" for a, b in zip(e2, e1)))
if __name__ == "__main__":
    run(float(sys.argv[1]))
