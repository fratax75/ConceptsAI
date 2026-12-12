"""
check_order_of_operators.py -- Eqs. 19-21 of the main text: is the order of the two factors of the operator of the evidence fixed by the model? (equation check, 2026-12-02)

A ring of M = 7 frames, a stream of T = 4 samples, small enough to sum over EVERY path of the frame.
Model (Eq. 18 and the premise of Eq. 19): s_0 drawn from pi_0; s_t = s_{t-1} + xi with a step density p_xi on the ring; the record of sample t depends on ITS OWN frame s_t only,
p(z_t | s_t) = exp(ell_t(s_t)), with ell_t a different random function for each sample (records that change).
(a) BRUTE FORCE: p(z_{1:T}, s_T) = sum over s_0 .. s_{T-1} of pi_0(s_0) prod_t p_xi(s_t - s_{t-1}) exp(ell_t(s_t)).
(b) Eq. 21 as written, step THEN record: pi_t = E_t K pi_{t-1}, E_t = diag(exp(ell_t)), K the step (the matrix of e^{D p p} on the ring).
(c) the other order, record THEN step: pi_t = K E_t pi_{t-1}.
(d) the kernel form: pi_t(s') = sum_s T_t(s', s) pi_{t-1}(s), T_t(s', s) = exp(ell_t(s')) p_xi(s' - s): each entry a product of two numbers.
Printed: the largest relative difference of (b), (c), (d) from (a); what model (c) is, checked by brute force on the model in which the record of sample t depends on the frame
s_{t-1} before the step; and the difference between the two orders as a product of FUNCTIONS (pointwise) and as a product of OPERATORS.
Usage: python3 check_order_of_operators.py
"""
import itertools, numpy as np
M, T = 7, 4; rng = np.random.default_rng(1)
p_xi = np.exp(-0.5 * (((np.arange(M) + M // 2) % M - M // 2) / 1.0) ** 2); p_xi /= p_xi.sum()         # step density on the ring, indexed by the step
K = np.array([[p_xi[(a - b) % M] for b in range(M)] for a in range(M)])                                # K[s', s] = p_xi(s' - s)
ell = rng.normal(0, 1, (T + 1, M)); pi0 = rng.random(M); pi0 /= pi0.sum()
def brute(record_at_new_frame=True):
    out = np.zeros(M)
    for path in itertools.product(range(M), repeat=T + 1):                                             # s_0, ..., s_T
        w = pi0[path[0]]
        for t in range(1, T + 1):
            w *= p_xi[(path[t] - path[t - 1]) % M] * np.exp(ell[t][path[t] if record_at_new_frame else path[t - 1]])
        out[path[T]] += w
    return out
a = brute(True); b = pi0.copy(); c = pi0.copy(); d = pi0.copy()
for t in range(1, T + 1):
    E = np.diag(np.exp(ell[t])); b = E @ K @ b; c = K @ E @ c
    Tk = np.exp(ell[t])[:, None] * K; d = Tk @ d
rel = lambda x, y: np.max(np.abs(x - y) / np.abs(y))
f, g = np.exp(ell[1]), K @ pi0
out = [f"(b) step then record, Eq. 21 as written: largest relative difference from the sum over all paths {rel(b, a):.1e}",
       f"(c) record then step, the other order:   {rel(c, a):.2f}",
       f"(d) kernel form, entries exp(ell(s')) p_xi(s' - s), products of numbers: {rel(d, a):.1e}",
       f"(c) against the sum over all paths of the OTHER model, in which the record of sample t is read at the frame s_(t-1) before the step: {rel(c, brute(False)):.1e}",
       f"as functions, the two factors of Eq. 19 commute: max |f g - g f| = {np.max(np.abs(f * g - g * f)):.1e}; "
       f"as operators on pi_t they do not: max |E K - K E| = {np.max(np.abs(np.diag(f) @ K - K @ np.diag(f))):.2f}"]
open("check_order_of_operators_results.txt", "w").write("\n".join(out)); print("\n".join(out))
