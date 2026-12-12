# The game, first step (Section 3.5), pure states

Python with NumPy, SciPy, imageio, matplotlib (and scikit-learn only for the default picture of the controlled stream).
Each file is one part of the text:

| file | what it holds |
|---|---|
| `config.py` | every parameter of a run, with the names of the paper |
| `concepts.py` | the known concepts (two shifts and the turn) and how a record is carried, Eq. 8 |
| `step1.py` | the five items of Section 3.5: given, assumed, integrated (Eq. 12), what comes out, the closure (Eq. 23); and the loop |
| `make_stream.py` | a controlled stream in colour with its truth |
| `report.py` | the results, the four measures, the figure |
| `run_game.py` | the command |

## To run

    python run_game.py --out runs/stream --gain-of-turn                    # controlled stream, coarse (10 s)
    python run_game.py --out runs/video --video realshort.mp4 --coarse 2 --record 80 112 --max-shift 16 --max-angle 21 --gain-of-turn
    python run_game.py --out runs/video_full --video realshort.mp4 --coarse 1 --record 160 224 --max-shift 32 --max-angle 21     # full resolution

`python run_game.py -h` lists the options. A run writes `results.txt`, `figure.png` and `result.npz` (path, widths, scene, evidence) in `--out`.

## The four measures (controlled stream)

1. **The path**: the frame found for each record against the true one (rms and worst, a common offset removed).
2. **The held record**: the scene found against the true one, where the records reach, against the contrast of the scene.
3. **The evidence**: its value at each turn (no turn of the plain loop lowers it) and what an added concept gains (`--gain-of-turn`).
4. **The closure**: the background and the step returned by the loop against the true ones.

## Choices made, to know

- The frame is an exact grid: shifts in whole pixels, the turn in steps of `angle_step`. A path between the points of the grid is found to the nearest point.
- A record is compared on the disc about its centre, which every turn keeps inside it, so that every frame explains the same values.
- A picture is turned with a cubic spline (`--interpolation 3`). With a linear one a turned picture is blurred and the game is biased at coarse resolution.
- The first turns divide the potential (100, 30, 10, 3, 1.5): the scene forms before the frames are sharp.
