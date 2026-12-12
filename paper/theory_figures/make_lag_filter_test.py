"""
The next-step game with a filter over the lags, a polynomial Krylov filter on the data (Section 5, working): whether the threshold in samples of the game can be lowered without changing what it returns.

The configuration of make_nextstep_game_test.py (M records, N = 4 components of persistence mu = (0.98, 0.9, 0.7, 0.3), footprints of energy s = 1, K_a = s/(1+s) = 0.5, white background).
The predictor at lag k, P_k = C(t+k, t) C(t, t)^-1, has the N eigenvalues mu_a^k K_a and a random bulk of radius about sqrt(M/T), the bulks at different lags being nearly independent;
the filter P_(K) = (1/K) sum_{k=1..K} P_k keeps the eigenvectors of the context, gives them the eigenvalue K_a mean_k mu_a^k, and lowers the bulk by about sqrt(K), so that a component
emerges at T > M/(K_a mean_k mu_a^k)^2 / K: the filter favours the persistent components and costs the fast ones. A monotone function of P_1 alone, the resolvent included, changes
neither the eigenvectors nor the order of the eigenvalues, so cannot move the edge; the lags must enter. Measured, for K = 1, 2, 4, 8 and T from 1.5 M to 25 M: the radius of the bulk
of the filtered predictor with no context; the leading eigenvalues; the number found above 1.05 times that radius; the overlap (worst direction) of the leading N eigenvectors with the
span of the footprints; and the overlap of the eigenvectors found with the footprints of the components they stand for.
Usage: python3 make_lag_filter_test.py M
"""
import sys, numpy as np
def run(M, reps=3):
    N = 4; mu = np.array([0.98, 0.9, 0.7, 0.3]); s = 1.0; Kth = s / (1 + s)
    for Klag in (1, 2, 4, 8):
        sig = Kth * np.mean([mu ** k for k in range(1, Klag + 1)], 0)
        print(f"M={M}, lags K={Klag}: predicted eigenvalues {np.round(sig, 3)}; emergence at T > M/(K eig^2) = {np.round(M / sig ** 2 / Klag).astype(int)}")
        for T in [int(M * f) for f in (1.5, 3, 6, 12, 25)]:
            rows = []
            for rep in range(reps):
                rng = np.random.default_rng(100 * M + T + rep)
                Q, _ = np.linalg.qr(rng.standard_normal((M, N))); w = Q * np.sqrt(s)
                x = np.zeros((T + Klag, N)); x[0] = rng.standard_normal(N)
                for t in range(T + Klag - 1): x[t + 1] = mu * x[t] + np.sqrt(1 - mu ** 2) * rng.standard_normal(N)
                def filt(Z):
                    Z = Z - Z.mean(0); C0i = np.linalg.inv(Z[:T].T @ Z[:T] / T); return np.mean([(Z[k:T + k].T @ Z[:T] / T) @ C0i for k in range(1, Klag + 1)], 0)
                P = filt(x @ w.T + rng.standard_normal((T + Klag, M))); Pn = filt(rng.standard_normal((T + Klag, M)))
                ev, V = np.linalg.eig(P); o = np.argsort(-np.abs(ev)); ev = ev[o]; V = V[:, o]; null = np.abs(np.linalg.eigvals(Pn)).max()
                Vr = np.linalg.qr(np.c_[V[:, :N].real, V[:, :N].imag])[0]; sub = np.sort(np.linalg.svd(Q.T @ Vr, compute_uv=False))[-N:].min()
                found = int(np.sum(np.abs(ev[:N]) > 1.05 * null)); ovf = np.linalg.norm(Q.T @ np.linalg.qr(np.c_[V[:, :found].real, V[:, :found].imag])[0], axis=0).mean() if found else 0.0
                rows.append((np.abs(ev[:N]), null, sub, found, ovf))
            lead = np.median([r[0] for r in rows], 0); null = np.median([r[1] for r in rows]); sub = np.median([r[2] for r in rows]); found = int(np.median([r[3] for r in rows])); ovf = np.median([r[4] for r in rows])
            print(f"   T={T:6d}: bulk measured {null:.3f} (no context; sqrt(M/T)/sqrt(K) = {np.sqrt(M / T / Klag):.3f}); leading |eig| {np.round(lead, 3)}, found {found} of {N}; "
                  f"overlap of the leading N (worst) {sub:.2f}, of those found {ovf:.2f}", flush=True)
if __name__ == "__main__":
    run(int(sys.argv[1]))
