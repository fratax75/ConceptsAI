"""The first step of the game (Section 3.5), on the records alone, in a loop. One function for each item of the text.

 (i)   given:      the records z_t and the known generators, which fix the frame and how a record is carried (Eq. 8).
 (ii)  assumed:    the density of the background p_e, the density of the step p_xi, the record that is held. Fixed by the loop.
 (iii) integrated: the operator of the evidence of each sample (Eq. 12) is applied, never formed; one pass forwards and one backwards.
 (iv)  what comes out: the frame of each record with its posterior, the evidence, each record carried back and averaged.
 (v)   the closure: what was assumed in (ii) is computed anew, with the posteriors held (Eq. 23).

Background and step are Gaussian here: the closure is then the three formulas written under Eq. 23.
"""
import numpy as np
from scipy.signal import fftconvolve
from concepts import frame_grid, disc, carry_back_turn


# ---------------------------------------------------------------------------------------------------------------- (i) given
def given(records, cfg):
    """The records and the known concepts. Returns the grid of the frame and the records turned back by every angle of it."""
    import concepts; concepts.INTERPOLATION = cfg.interpolation
    shifts, angles = frame_grid(cfg)
    return dict(records=records, shifts=shifts, angles=angles, turned=carry_back_turn(records, angles),
                mask=disc(*records.shape[1:3]), n=float(disc(*records.shape[1:3]).sum() * records.shape[3]))


# -------------------------------------------------------------------------------------------------------------- (ii) assumed
def assumed(g, cfg):
    """First values of what the loop will fix.
    The held record: the first record, placed at the middle of the scene, its edges extended ("first a point").
    The background: Gaussian, its variance read from the differences of consecutive records.
    The step: Gaussian, no drift, the first guess D0 of the configuration."""
    z = g["records"]; R = cfg.max_shift
    scene = np.pad(z[0], ((R, R), (R, R), (0, 0)), mode="edge").astype(np.float64)
    v = float(np.mean((z[1:] - z[:-1]) ** 2)) / 2 + 1e-6
    D = np.array(cfg.D0[:2] + (cfg.D0[2],), dtype=float)
    return dict(scene=scene, v=v, D=D, drift=np.zeros(3))


# ------------------------------------------------------------------------------------------------------------ (iii) integrated
def residual(g, scene):
    """|z_t - exp(s_k Q^k) zbar|^2 for every record and every frame of the grid: array (T, s_y, s_x, angles).
    For each turn, the record turned back is compared with every window of the scene at once (three correlations)."""
    turned, mask = g["turned"], g["mask"]; T, A = turned.shape[:2]; C = scene.shape[2]
    scene2 = sum(fftconvolve(scene[:, :, c] ** 2, mask[::-1, ::-1], mode="valid") for c in range(C))      # the same for every record and turn
    r = np.empty((T, scene2.shape[0], scene2.shape[1], A))
    for t in range(T):
        for a in range(A):
            cross = sum(fftconvolve(scene[:, :, c], turned[t, a, ::-1, ::-1, c], mode="valid") for c in range(C))
            r[t, :, :, a] = float(np.sum(turned[t, a].astype(np.float64) ** 2)) - 2 * cross + scene2
    return np.maximum(r, 0.0)


def potential(r, v, n):
    """ell(z_t, s) = ln p_e(z_t - exp(s_k Q^k) zbar): the logarithm of a Gaussian background of variance v over the n values of a record."""
    return -r / (2 * v) - 0.5 * n * np.log(2 * np.pi * v)


def step_kernel(g, D, drift, cfg):
    """p_xi(s' - s): the Gaussian step on the grid of the frame, with its drift. D and drift are in pixels and degrees."""
    ny, nx, na = len(g["shifts"]), len(g["shifts"]), len(g["angles"])
    dy = (np.arange(ny) - ny // 2)[:, None, None]; dx = (np.arange(nx) - nx // 2)[None, :, None]
    da = ((np.arange(na) - na // 2) * cfg.angle_step)[None, None, :]
    K = np.exp(-(dy - drift[0]) ** 2 / (4 * D[0]) - (dx - drift[1]) ** 2 / (4 * D[1]) - (da - drift[2]) ** 2 / (4 * D[2]))
    return K / K.sum(), (dy + 0 * K, dx + 0 * K, da + 0 * K)


def integrate(ell, K, offsets):
    """The operator of the evidence, T_t = exp(ell) exp(D p p) (Eq. 12), applied along the stream and never formed:
    one multiplication by exp(ell) and one step of the diffusion for each record, forwards for pi_t and backwards for beta_t.
    Returns the posterior of each frame, pi_t beta_t / p(z_1:T); the moments of the step over the posterior of two consecutive
    frames, beta_{t+1}(s') exp(ell_{t+1}(s')) p_xi(s' - s) pi_t(s) / p(z_1:T); and the logarithm of the evidence."""
    T = ell.shape[0]; conv = lambda f, k: fftconvolve(f, k, mode="same")                             # sum over s of k(s' - s) f(s)
    smooth = lambda f, k: np.maximum(conv(f, k), 0.0)                                                     # the same for a density, kept positive
    w = np.exp(ell - ell.max(axis=(1, 2, 3), keepdims=True)); lift = ell.max(axis=(1, 2, 3))              # exp(ell), each record scaled by its largest value
    pi = np.empty_like(w); beta = np.empty_like(w); log_evidence = 0.0
    for t in range(T):                                                                                    # forwards: pi_t = exp(ell_t) exp(D p p) pi_{t-1}
        pi[t] = w[t] * (smooth(pi[t - 1], K) if t else 1.0 / w[0].size)
        norm = pi[t].sum(); pi[t] /= norm; log_evidence += np.log(norm) + lift[t]
    beta[T - 1] = 1.0
    for t in range(T - 1, 0, -1):                                                                         # backwards: beta_{t-1} = exp(D p p)^T exp(ell_t) beta_t
        beta[t - 1] = smooth(w[t] * beta[t], K[::-1, ::-1, ::-1]); beta[t - 1] /= beta[t - 1].max()
    post = pi * beta; post /= post.sum(axis=(1, 2, 3), keepdims=True)
    first = np.zeros(3); second = np.zeros(3)
    for t in range(T - 1):                                                                                # the posterior of two consecutive frames
        B = w[t + 1] * beta[t + 1]; Z = np.sum(B * smooth(pi[t], K))
        for k in range(3):
            first[k] += np.sum(B * conv(pi[t], K * offsets[k])) / Z
            second[k] += np.sum(B * conv(pi[t], K * offsets[k] ** 2)) / Z
    return post, first / (T - 1), second / (T - 1), float(log_evidence)


# --------------------------------------------------------------------------------------------------------- (iv) what comes out
def what_comes_out(g, post):
    """The frame of each record, as the mean and the width of its posterior: arrays (T, 3), in pixels, pixels and degrees."""
    axes = (g["shifts"], g["shifts"], g["angles"]); mean = np.zeros((post.shape[0], 3)); width = np.zeros_like(mean)
    for k, ax in enumerate(axes):
        marg = post.sum(axis=tuple(i for i in (1, 2, 3) if i != k + 1))
        mean[:, k] = marg @ ax; width[:, k] = np.sqrt(np.maximum(marg @ ax ** 2 - mean[:, k] ** 2, 0.0))
    return mean, width


# ------------------------------------------------------------------------------------------------------------ (v) the closure
def closure(g, post, first, second, old_scene):
    """Eq. 23 for a Gaussian background, a Gaussian step and unitary concepts:
       zbar = (1/T) sum_t < exp(-s_k Q^k) z_t >_t     each record carried back by its frame and averaged over the posterior;
       v    = (1/Tn) sum_t < |z_t - exp(s_k Q^k) zbar|^2 >_t     what is left of the records once the held record is taken out;
       2 D  = (1/(T-1)) sum_t < (s' - s)^2 >_{t,t+1}     the differences of consecutive frames (here about their mean, the drift).
    A place of the scene that no record reaches keeps its old value."""
    turned, mask = g["turned"], g["mask"]; T, A = turned.shape[:2]; C = turned.shape[4]
    num = [sum(fftconvolve(post[t, :, :, a], turned[t, a, :, :, c], mode="full") for t in range(T) for a in range(A)) for c in range(C)]
    cover = sum(fftconvolve(post[:, :, :, a].sum(0), mask, mode="full") for a in range(A))
    seen = cover > 1e-3
    scene = np.where(seen[:, :, None], np.stack(num, -1) / np.maximum(cover, 1e-3)[:, :, None], old_scene)
    v = float(np.sum(post * residual(g, scene)) / (T * g["n"]))
    drift = first; D = np.maximum((second - first ** 2) / 2, 1e-3)
    return dict(scene=scene, v=v, D=D, drift=drift), cover


# ------------------------------------------------------------------------------------------------------------------- the loop
def loop(records, cfg, say=print):
    """Items (iii) to (v) repeated. The first turns divide the potential by the numbers of cfg.anneal, so that the scene
    forms before the frames are sharp; then the plain loop, in which no turn lowers the evidence."""
    g = given(records, cfg); a = assumed(g, cfg); history = []; T = records.shape[0]
    for turn_number, tau in enumerate(list(cfg.anneal) + [1.0] * cfg.turns):
        K, offsets = step_kernel(g, a["D"], a["drift"], cfg)
        ell = potential(residual(g, a["scene"]), a["v"], g["n"])
        post, first, second, log_evidence = integrate(ell / tau, K, offsets)
        history.append(log_evidence if tau == 1.0 else integrate(ell, K, offsets)[3])                       # the evidence itself, also in the first turns
        say("turn %2d %s ln p = %.2f  v = %.3e  D = %s  drift = %s" % (turn_number + 1, "(potential / %g)" % tau if tau != 1.0 else "", history[-1], a["v"], np.round(a["D"], 3), np.round(a["drift"], 3)))
        if tau == 1.0 and turn_number > len(cfg.anneal) and abs(history[-1] - history[-2]) < cfg.tol * T * g["n"]: break
        a, cover = closure(g, post, first, second, a["scene"])
    mean, width = what_comes_out(g, post)
    return dict(path=mean, width=width, posterior=post, evidence=np.array(history), first_turns=len(cfg.anneal), cover=cover, grid=(g["shifts"], g["angles"]), n=g["n"], **a)
