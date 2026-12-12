"""
concepts_game.py -- a reference code for Section 4, "The self-consistent game of concepts".

Written to be read, not to be fast. Every function names the equation of the main text that it implements. The records live on a ring of M pixels; the background is white, of variance
sigma2 (so the metric of the background is h = 1/sigma2); the context and the background are Gaussian, the case in which every step of the game is explicit.

THE SETTING (Eq. 8)
    record:    z(t) = exp(s_k(t) Q^k) wbar x(t) + e(t)            wbar: M x N, the footprints in the reference frame;  Q^k: M x M, the generators on the records
    response:  F(t) = [ exp(s_k(t) R^k) c ]_0 + eta(t)            c: d numbers;  R^k: d x d, the generators on the response;  only channel 0 of the d channels is observed
    s_k(t) is ONE NUMBER for each generator k and each sample t, and the same number enters both lines. Its prior is a Gaussian of unit variance, which fixes the scale of the generators.
    In this version the response follows the frame alone (the constant component of the context of Eq. 8).

THE STAGES (Section 4.2)
    practice(Z, ...)        records only        ->  wbar, the generators Q^k being known                           Eqs. 13, 14, 15
    train_law(...)          a few (z, F)        ->  c and the parameters of the R^k                                 Eq. 16
    answer(...)             a new record        ->  its response, read on the orbit at the frames that align it     Eq. 17

CONTENTS
    1. generators on a ring          derivative, transport, smoothing, gain, frame, frame_bank
    2. the data                      simulate
    3. practice                      e_step, m_step_footprints, pca_start, practice
    4. learning a generator          learn_generator_by_evidence, learn_generator_from_increments
    5. training and the answer       orbit_features, train_law, answer
    6. small tools                   agreement

Usage: see demo_concepts_game.py.
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.special import logsumexp


# =====================================================================================================================
# 1. GENERATORS ON A RING
# =====================================================================================================================
def derivative(M):
    """The derivative along the ring as an M x M matrix, D f = df/dp, exact on the Fourier modes of the grid (a real, antisymmetric matrix)."""
    k = 2 * np.pi * np.fft.fftfreq(M)                      # the wavenumbers of the grid, in radians per pixel
    if M % 2 == 0: k[M // 2] = 0.0                         # the mode at the edge of the band has no well-defined sign: its derivative is set to zero
    F = np.fft.fft(np.eye(M), axis=0)                      # the Fourier transform as a matrix
    return np.real(np.fft.ifft(1j * k[:, None] * F, axis=0))


def transport(M, v=1.0):
    """The generator of a shift, Q = -v D:  exp(s Q) w (p) = w(p - v s). Antisymmetric, so the frame keeps the white background as it is (a symmetry)."""
    return -v * derivative(M)


def smoothing(M, nu=1.0):
    """The generator of a smoothing, Q = nu D^2: exp(s Q) is a blur for s > 0. Symmetric: the frame changes the background, and loses information."""
    D = derivative(M); return nu * D @ D


def gain(a):
    """The generator of a gain, Q = diag(a(p)): exp(s Q) multiplies pixel p by e^{s a(p)}. Symmetric: the frame changes the background, and is invertible."""
    return np.diag(np.asarray(a, float))


def frame(Q_list, s):
    """One frame, the matrix exp(s_k Q^k) of Eq. 8, for the frame parameters s = (s_1, ..., s_K)."""
    return expm(sum(sk * Q for sk, Q in zip(np.atleast_1d(s), Q_list)))


def frame_bank(Q_list, grid):
    """All the frames of a grid: grid is an array (G, K) of frame parameters, the result an array (G, M, M). The posterior over the frame is computed on this grid."""
    return np.stack([frame(Q_list, s) for s in grid])


def grid_1d(half_width=3.0, points=61):
    """A grid for ONE frame parameter, as an array (G, 1), from -half_width to +half_width (the prior has unit variance)."""
    return np.linspace(-half_width, half_width, points)[:, None]


# =====================================================================================================================
# 2. THE DATA (Eq. 8)
# =====================================================================================================================
def simulate(B, wbar, Q_list, sigma2=1.0, persistence_s=0.0, persistence_x=0.0, context="gaussian", R_list=None, c=None, s_o=0.05, seed=0):
    """
    A stream of B samples of Eq. 8.
      wbar            M x N footprints in the reference frame
      Q_list          the K generators on the records
      persistence_s   the frames follow s(t+1) = a s(t) + sqrt(1 - a^2) n(t), unit variance; a = 0 gives independent frames, a near 1 a slow stream (temporal continuity)
      persistence_x   the same for the context
      context         "gaussian": x ~ N(0, 1);  "present": random sign and modulus 1 + 0.2 n (every record holds the component)
      R_list, c       if given, the response F = [exp(s_k R^k) c]_0 + eta, eta of standard deviation s_o
    Returns a dictionary with Z (B x M), s (B x K), x (B x N), and F (B) if a response was asked.
    """
    rng = np.random.default_rng(seed); M, N = wbar.shape; K = len(Q_list)
    def ar1(a, shape):                                     # a stationary sequence of unit variance and persistence a
        out = np.zeros((B,) + shape); out[0] = rng.standard_normal(shape)
        for t in range(1, B): out[t] = a * out[t - 1] + np.sqrt(1 - a ** 2) * rng.standard_normal(shape)
        return out
    s = ar1(persistence_s, (K,)); x = ar1(persistence_x, (N,))
    if context == "present": x = np.sign(x) * (1 + 0.2 * rng.standard_normal((B, N)))
    Z = np.sqrt(sigma2) * rng.standard_normal((B, M))      # the background
    for t in range(B): Z[t] += frame(Q_list, s[t]) @ wbar @ x[t]                                            # Eq. 8, left
    data = dict(Z=Z, s=s, x=x)
    if R_list is not None:
        data["F"] = np.array([(frame(R_list, s[t]) @ c)[0] for t in range(B)]) + s_o * rng.standard_normal(B)   # Eq. 8, right
    return data


# =====================================================================================================================
# 3. PRACTICE: the footprints from the records alone (Eqs. 13, 14, 15)
# =====================================================================================================================
def e_step(Z, wbar, bank, grid, sigma2=1.0, Sigma0=None):
    """
    The first step of the iteration: the posterior of every record over the grid of frames, and its context read in each frame (Eq. 14).
    For the frame g of the grid, with W_g = T_g wbar the footprints seen in that frame:
        match        u_g = W_g^T h z                       (the record projected on the footprints in the frame; h = 1/sigma2)
        information  J_g = Sigma0^-1 + W_g^T h W_g         (of a record on its context, in that frame)
        log p(z | g) = 1/2 u_g^T J_g^-1 u_g - 1/2 log det(Sigma0 J_g) + a term that does not depend on the frame
        context read xhat_g = J_g^-1 u_g, with covariance J_g^-1
    Returns post (B x G), xhat (B x G x N), Jinv (G x N x N), and the evidence of the stream, sum_t log p(z_t), up to a constant that does not depend on wbar or on the generators.
    """
    B = len(Z); G = len(bank); N = wbar.shape[1]; Sigma0 = np.eye(N) if Sigma0 is None else Sigma0
    log_prior = -0.5 * (grid ** 2).sum(1); log_prior -= logsumexp(log_prior)             # the prior on the frame: unit variance for each parameter, on the grid
    loglik = np.zeros((B, G)); xhat = np.zeros((B, G, N)); Jinv = np.zeros((G, N, N))
    for g in range(G):
        W = bank[g] @ wbar                                                              # the footprints in the frame g
        u = Z @ W / sigma2                                                              # the match, one row per record
        J = np.linalg.inv(Sigma0) + W.T @ W / sigma2
        Jinv[g] = np.linalg.inv(J); xhat[:, g] = u @ Jinv[g]
        loglik[:, g] = 0.5 * np.einsum("ta,ab,tb->t", u, Jinv[g], u) - 0.5 * np.linalg.slogdet(Sigma0 @ J)[1]
    joint = loglik + log_prior; evidence = logsumexp(joint, axis=1)
    return np.exp(joint - evidence[:, None]), xhat, Jinv, evidence.sum()


def m_step_footprints(Z, post, xhat, Jinv, bank):
    """
    The second step for the footprints: Eq. 13 solved for wbar at the current posteriors,
        sum_g T_g^T T_g wbar S_g = sum_g T_g^T Y_g,     S_g = sum_t post_tg (xhat xhat^T + J_g^-1),     Y_g = sum_t post_tg z_t xhat_tg^T.
    For frames that keep the background (T_g^T T_g = 1) this is Eq. 15: the records brought back to the reference, weighted by the context they carry, normalised by its second moment.
    For any other frame it is a linear system of size MN, solved as it stands.
    """
    G, M, _ = bank.shape; N = xhat.shape[2]; A = np.zeros((M * N, M * N)); b = np.zeros((M, N))
    for g in range(G):
        wx = post[:, g, None] * xhat[:, g]                                              # B x N: the posterior weight times the context read
        S = wx.T @ xhat[:, g] + post[:, g].sum() * Jinv[g]                              # N x N
        Y = Z.T @ wx                                                                    # M x N
        TtT = bank[g].T @ bank[g]
        A += np.kron(S.T, TtT); b += bank[g].T @ Y                                      # vec(TtT wbar S) = (S^T kron TtT) vec(wbar), columns stacked
    return np.linalg.solve(A, b.reshape(-1, order="F")).reshape(M, N, order="F")


def pca_start(Z, N, sigma2=1.0):
    """The start of the iteration: the N leading eigenvectors of the covariance of the records, each scaled by the square root of its eigenvalue above the background."""
    val, vec = np.linalg.eigh(Z.T @ Z / len(Z))
    return vec[:, -N:][:, ::-1] * np.sqrt(np.maximum(val[-N:][::-1] - sigma2, 1e-6))


def practice(Z, Q_list, grid, N=1, sigma2=1.0, iterations=10, wbar=None, verbose=False):
    """
    Practice with the generators given: the two steps alternated (Section 4.2). Returns the footprints, the posteriors of the records over the grid, and the evidence after each iteration,
    which must not decrease.
    """
    bank = frame_bank(Q_list, grid); wbar = pca_start(Z, N, sigma2) if wbar is None else wbar; history = []
    for it in range(iterations):
        post, xhat, Jinv, L = e_step(Z, wbar, bank, grid, sigma2); history.append(L)
        wbar = m_step_footprints(Z, post, xhat, Jinv, bank)
        if verbose: print(f"   iteration {it}: evidence per record {L / len(Z):.4f}")
    post, xhat, Jinv, L = e_step(Z, wbar, bank, grid, sigma2); history.append(L)
    return wbar, post, np.array(history)


# =====================================================================================================================
# 4. LEARNING A GENERATOR
#    In the paper the generators on the records are KNOWN in practice (the concepts already acquired). These two baselines are tools for where a first generator has to come from
#    the records themselves; they are not part of the scheme of Section 4.2.
# =====================================================================================================================
def learn_generator_by_evidence(Z, basis, theta0, grid, N=1, sigma2=1.0, rounds=3, iterations=4, verbose=False):
    """
    (a) A generator in a family, by the evidence. The generator is Q(theta) = sum_p theta_p basis_p, for instance basis = [-D, D^2] (a transport and a smoothing), and theta is moved
    to make the evidence of the stream largest, the footprints following by practice: the evidence is computed and climbed
    (Nelder-Mead), which is slow but has nothing to derive and nothing to get wrong.
    Returns theta, the footprints, and the evidence.
    """
    theta = np.array(theta0, float); wbar = None; Q = lambda th: [sum(t * b for t, b in zip(th, basis))]
    for r in range(rounds):
        wbar, _, hist = practice(Z, Q(theta), grid, N, sigma2, iterations, wbar)                                   # the footprints at the current generator
        cost = lambda th: -e_step(Z, wbar, frame_bank(Q(th), grid), grid, sigma2)[3]                              # minus the evidence at the current footprints
        theta = minimize(cost, theta, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-2, maxiter=80)).x
        if verbose: print(f"   round {r}: theta = {np.round(theta, 3)}, evidence per record {-cost(theta) / len(Z):.4f}")
    wbar, _, hist = practice(Z, Q(theta), grid, N, sigma2, iterations, wbar)
    return theta, wbar, hist[-1]


def learn_generator_from_increments(Z, half_width=3, iterations=30, seed=0):
    """
    (b) A generator from the increments of a slow stream, with no footprint and no posterior. When the frame changes little from one record to the next and the context persists,
        z(t+1) - z(t-1)  ~  delta(t) Q z(t),      delta(t) = s(t+1) - s(t-1),
    which is the derivative of the left of Eq. 8 in the frame, read on the records. The increment is taken between the records before and after, so that its background is independent of that of the record in the middle (with
    z(t+1) - z(t) the background of z(t) is on both sides, and the least squares returns minus the identity). The unknowns are one number delta(t) for each triple and the generator.
    Here the generator is taken the same at every pixel, a stencil q of 2 half_width + 1 numbers, (Q z)(p) = sum_j q_j z(p - j), and the two are found in turn by least squares: q given
    the delta, the delta given q. The scale and the sign of the generator are a gauge (they can be exchanged with those of delta); the delta are returned with unit variance.
    Returns Q (M x M), the stencil, and the delta.
    """
    rng = np.random.default_rng(seed); B, M = Z.shape; dZ = Z[2:] - Z[:-2]; Z0 = Z[1:-1]; offsets = np.arange(-half_width, half_width + 1)
    rolled = np.stack([np.roll(Z0, j, axis=1) for j in offsets], axis=2)                 # (B-2, M, 2r+1): the record displaced by each offset of the stencil
    q = 0.1 * rng.standard_normal(len(offsets))
    for _ in range(iterations):
        Qz = rolled @ q                                                                  # (B-2, M): the generator applied to each record
        delta = (dZ * Qz).sum(1) / ((Qz ** 2).sum(1) + 1e-12)                            # the change of the frame across each triple, by least squares
        design = (delta[:, None, None] * rolled).reshape(-1, len(offsets))               # the generator, by least squares
        q = np.linalg.lstsq(design, dZ.reshape(-1), rcond=None)[0]
    scale = delta.std(); delta = delta / scale; q = q * scale                            # the gauge: delta of unit variance
    Q = sum(qj * np.roll(np.eye(M), j, axis=0) for qj, j in zip(q, offsets))
    return Q, q, delta


# =====================================================================================================================
# 5. TRAINING AND THE ANSWER (Eqs. 16, 17)
# =====================================================================================================================
def orbit_features(R_list, grid):
    """The response on the orbit, for every frame of the grid: row g is the first row of exp(s_k R^k), so that the response in the frame g is features[g] @ c (Eq. 8, right)."""
    return np.stack([frame(R_list, s)[0] for s in grid])


def train_law(post, F, R_family, theta_grid, grid, s_o=0.05):
    """
    Training: the law of the response from a few samples (Eq. 16). post (n x G) are the posteriors over the frame of the n records of training, from practice; F their responses.
    R_family(theta) returns the list of the generators on the response; for each theta of theta_grid the footprint c is found by least squares weighted by the posteriors,
        sum_t sum_g post_tg f_g f_g^T c = sum_t F_t sum_g post_tg f_g,
    and the theta kept is the one of largest evidence of the responses, sum_t log sum_g post_tg N(F_t; f_g.c, s_o^2).
    Returns theta, c, and that evidence.
    """
    best = None
    for theta in theta_grid:
        f = orbit_features(R_family(theta), grid)                                        # G x d
        A = np.einsum("tg,gi,gj->ij", post, f, f); b = np.einsum("t,tg,gi->i", F, post, f)
        c = np.linalg.solve(A + 1e-9 * np.eye(len(A)), b)
        ev = logsumexp(np.log(post + 1e-300) - 0.5 * (F[:, None] - (f @ c)[None, :]) ** 2 / s_o ** 2, axis=1).sum()
        if best is None or ev > best[2]: best = (theta, c, ev)
    return best


def answer(post, R_list, c, grid):
    """The answer to new records (Eq. 17): the response read on the orbit, averaged over the posterior of each record over its frame. post is (n x G)."""
    return post @ (orbit_features(R_list, grid) @ c)


# =====================================================================================================================
# 6. SMALL TOOLS
# =====================================================================================================================
def agreement(w, w_true):
    """The modulus of the cosine between two footprints (1 = the same up to sign and size)."""
    return abs(w.ravel() @ w_true.ravel()) / (np.linalg.norm(w) * np.linalg.norm(w_true))
