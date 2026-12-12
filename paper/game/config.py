"""Every parameter of a run in one place, with the names of the paper (Section 3.5, "The game, step by step")."""
from dataclasses import dataclass


@dataclass
class Config:
    # --- the records ---------------------------------------------------------------------------------------------------
    coarse: int = 4                 # each picture is averaged over blocks of coarse x coarse pixels before the game
    record: tuple = (40, 56)        # height and width of a record, in coarse pixels
    # --- the frame: the grid over which the operator of the evidence is applied exactly -----------------------------------
    max_shift: int = 8              # s_y and s_x run over -max_shift .. +max_shift (coarse pixels)
    max_angle: float = 12.0         # the turn runs over -max_angle .. +max_angle (degrees); 0 leaves the turn out
    angle_step: float = 1.5         # spacing of the grid of the turn (degrees)
    interpolation: int = 3          # order of the spline used to turn a picture: 1 linear (blurs), 3 cubic
    # --- what is assumed at the start, and then fixed by the loop (item ii) ----------------------------------------------
    D0: tuple = (2.0, 2.0, 4.0)     # first guess of the step, D for s_y, s_x (pixels^2) and for the turn (degrees^2)
    # --- the loop --------------------------------------------------------------------------------------------------------
    anneal: tuple = (100.0, 30.0, 10.0, 3.0, 1.5)   # first turns: the potential divided by these numbers, then the plain loop
    turns: int = 40                 # largest number of turns of the plain loop
    tol: float = 1e-6               # the loop stops when the evidence for each value of the records moves by less than tol
