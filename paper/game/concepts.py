"""The known concepts and how a record is carried by them: z = exp(s_k Q^k) zbar + e (Eq. 8).

Here the known concepts are the two shifts and the turn of the plane. The frame of a record is s = (s_y, s_x, theta).
A record at the frame s is the held record (the scene) seen through a window placed at (s_y, s_x) and turned by theta about its centre.
To carry a record back, exp(-s_k Q^k) z, it is turned by -theta about its centre and placed at (s_y, s_x) on the scene.
The same concept acts on each colour of a record.
"""
import numpy as np
from scipy.ndimage import rotate


def frame_grid(cfg):
    """The values of the frame on which the operator is applied: shifts in pixels, turns in degrees."""
    shifts = np.arange(-cfg.max_shift, cfg.max_shift + 1)
    angles = np.arange(-cfg.max_angle, cfg.max_angle + 1e-9, cfg.angle_step) if cfg.max_angle > 0 else np.array([0.0])
    return shifts, angles


def disc(h, w):
    """The values of a record that every turn keeps inside it: a disc about its centre.
    Every frame is then asked to explain the same values, which the comparison of their evidence requires."""
    y, x = np.mgrid[:h, :w]
    return ((y - (h - 1) / 2) ** 2 + (x - (w - 1) / 2) ** 2 <= (min(h, w) / 2 - 1) ** 2).astype(np.float32)


INTERPOLATION = 3   # order of the spline with which a turned picture is read between its pixels (set from the configuration)


def turn(picture, angle):
    """exp(theta Q) for the turn: the picture (h, w, colours) turned by `angle` degrees about its centre.
    The concept is unitary; this implementation of it, on a grid of pixels, is so only as far as the interpolation allows.
    With order 1 (linear) a turned picture is blurred, and the game then prefers turned records; order 3 keeps the fine detail."""
    return picture if angle == 0 else rotate(picture, angle, axes=(0, 1), reshape=False, order=INTERPOLATION, mode="constant")


def carry_back_turn(records, angles):
    """Each record turned back by each angle of the grid, inside the disc: array (T, angles, h, w, colours).
    The shift is carried by the correlations with the scene, in step1."""
    T, h, w, C = records.shape
    mask = disc(h, w)[:, :, None]
    return np.stack([[turn(records[t], -a) * mask for a in angles] for t in range(T)]).astype(np.float32)
