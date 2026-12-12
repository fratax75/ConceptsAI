"""Run the first step of the game (Section 3.5).

  python run_game.py --out runs/stream                      a controlled stream in colour, with its truth and the four measures
  python run_game.py --out runs/video --video file.mp4      a video: the central window of each picture is a record
  options: --coarse 4  --record 40 56  --max-shift 8  --max-angle 12 (0: shifts alone)  --angle-step 1.5  --turns 40  --interpolation 3 (1: linear)
           --T 36  --noise 0.02  --seed 0  --scene picture.png  --off-grid  --grey  --gain-of-turn (also run with shifts alone)
           --true-D 1 1 2 (the step of the true path: pixels^2, pixels^2, degrees^2)  --walk 6 9 (largest shift and turn of the true path)
"""
import argparse, dataclasses, numpy as np
from config import Config
from step1 import loop
from make_stream import make_stream, coarsen
import report

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--out", required=True); p.add_argument("--video"); p.add_argument("--scene")
p.add_argument("--coarse", type=int); p.add_argument("--record", type=int, nargs=2); p.add_argument("--max-shift", type=int, dest="max_shift")
p.add_argument("--max-angle", type=float, dest="max_angle"); p.add_argument("--angle-step", type=float, dest="angle_step"); p.add_argument("--turns", type=int)
p.add_argument("--interpolation", type=int); p.add_argument("--T", type=int, default=36); p.add_argument("--noise", type=float, default=0.02); p.add_argument("--seed", type=int, default=0)
p.add_argument("--true-D", type=float, nargs=3, default=(1.0, 1.0, 2.0), dest="true_D"); p.add_argument("--walk", type=float, nargs=2, default=(6, 9.0))
p.add_argument("--off-grid", action="store_true"); p.add_argument("--grey", action="store_true"); p.add_argument("--gain-of-turn", action="store_true")
a = p.parse_args()
cfg = Config(**{k: (tuple(v) if isinstance(v, list) else v) for k, v in vars(a).items() if k in {f.name for f in dataclasses.fields(Config)} and v is not None})

truth = None
if a.video:                                                                                               # the records: the central window of each picture
    import imageio.v3 as iio
    V = np.stack([coarsen(f.astype(float) / 255.0, cfg.coarse) for f in iio.imread(a.video)]); h, w = cfg.record
    y0, x0 = (V.shape[1] - h) // 2, (V.shape[2] - w) // 2; records = V[:, y0:y0 + h, x0:x0 + w]
else:
    scene = None
    if a.scene:
        import imageio.v3 as iio; scene = iio.imread(a.scene).astype(float)[..., :3] / 255.0
    records, truth = make_stream(cfg, T=a.T, D_true=tuple(a.true_D), noise=a.noise, path_range=(int(a.walk[0]), a.walk[1]), seed=a.seed, scene=scene, on_grid=not a.off_grid)
if a.grey:
    records = records.mean(-1, keepdims=True)
    if truth is not None: truth["scene"] = truth["scene"].mean(-1, keepdims=True)

result = loop(records, cfg); extra = []
if a.gain_of_turn and cfg.max_angle > 0:                                                                  # the third measure: what the added concept gains
    alone = loop(records, dataclasses.replace(cfg, max_angle=0.0), say=lambda s: None)
    extra = ["evidence with the two shifts alone: ln p = %.2f ; with the turn added: %.2f ; the turn gains %.2f" % (alone["evidence"][-1], result["evidence"][-1], result["evidence"][-1] - alone["evidence"][-1])]
report.write(result, cfg, a.out, truth, extra)
