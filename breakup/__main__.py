import argparse
import time
from pathlib import Path

import numpy as np

from . import atmosphere, ensemble
from .fragments import CASES, EVERY_PIECE, FRAGMENTS, SMALL_DEBRIS, draw
from .propagate import track
from .scenario import IMPACT_ENERGY, STATION_MASS

TYPICAL_SEED = 31  # the closest to the median of the 40 published runs, in both cases
ENSEMBLES = {
    "every-piece": (EVERY_PIECE, True, 40, ensemble.PUBLISHED[EVERY_PIECE].name),
    "small-debris": (SMALL_DEBRIS, True, 40, ensemble.PUBLISHED[SMALL_DEBRIS].name),
    "unbalanced": (EVERY_PIECE, False, 20, ensemble.PUBLISHED_UNBALANCED.name),
}


def count(text):
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError("must be zero or larger")
    return value


def positive(text):
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("must be 1 or larger")
    return value


def scale(text):
    value = float(text)
    if not (np.isfinite(value) and value >= 0):
        raise argparse.ArgumentTypeError("must be a finite number, zero or larger")
    return value


def new_file(path):
    """Stop before a long calculation if its result could not be saved."""
    if path.exists():
        raise SystemExit(f"{path} already exists. Move it, or choose another name with --output.")
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def run(args):
    if args.plot:
        from . import plots  # fail now rather than after the run if matplotlib is missing

        args.plot.mkdir(parents=True, exist_ok=True)
    energy = IMPACT_ENERGY / STATION_MASS / 1e3
    print(f"Impact energy: {IMPACT_ENERGY / 1e9:.2f} GJ, {energy:.0f} J/g")
    print(f"Fragments of 10 cm or larger: {FRAGMENTS:,}")
    start = time.time()
    runs = {}
    for case in CASES:
        cloud = draw(np.random.default_rng(args.seed), case=case)
        runs[case] = tracks = track(cloud, drag=args.drag)
        print(f"\nMomentum of the interceptor taken by {case}")
        print(f"Reentered within the first orbit: {tracks.first_orbit_share:.0%}")
        for day in (1, 30, 90, 180):
            print(f"In orbit after {day:3} days: {tracks.in_orbit[day]:,}")
        print(f"Reentered: {tracks.reentered:,}, left Earth: {tracks.escaped}")
    print(f"\n({time.time() - start:.0f} s)")
    if args.plot:
        plots.decay({case: t.in_orbit for case, t in runs.items()}, args.plot / "decay.png")
        plots.spread(args.plot / "spread.png")


def repeat(args):
    case, balanced, runs, name = ENSEMBLES[args.which]
    path = new_file(args.output or Path(name))
    ensemble.run(range(1, (args.runs or runs) + 1), path, balanced, case)


def main():
    parser = argparse.ArgumentParser(
        prog="breakup", description="What happens to the debris if Salyut-7 is shot down?"
    )
    commands = parser.add_subparsers(required=True)

    one = commands.add_parser("run", help="one breakup in both cases, for 180 days")
    one.add_argument("--seed", type=count, default=TYPICAL_SEED)
    one.add_argument("--drag", type=scale, default=1.0, help="scale the drag; 0 switches it off")
    one.add_argument("--plot", type=Path, metavar="FOLDER", help="save the README figures here")
    one.set_defaults(call=run)

    many = commands.add_parser("ensemble", help="repeat with different random draws")
    many.add_argument("which", choices=ENSEMBLES, help="what takes the interceptor's momentum")
    many.add_argument("--runs", type=positive, help="default 40, or 20 for unbalanced")
    many.add_argument("--output", type=Path, help="default ensemble_<which>.csv")
    many.set_defaults(call=repeat)

    air = commands.add_parser("atmosphere", help="recompute the air density table")
    air.add_argument("--output", type=Path, default=Path("density.npz"))
    air.set_defaults(call=lambda args: atmosphere.build(new_file(args.output)))

    args = parser.parse_args()
    args.call(args)


if __name__ == "__main__":
    main()
