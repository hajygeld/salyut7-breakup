"""Repeat the breakup with different random draws."""

import csv
from pathlib import Path

import numpy as np

from .fragments import EVERY_PIECE, SMALL_DEBRIS, draw
from .propagate import track

DATA = Path(__file__).parent / "data"
PUBLISHED = {
    EVERY_PIECE: DATA / "ensemble_every_piece.csv",
    SMALL_DEBRIS: DATA / "ensemble_small_debris.csv",
}
PUBLISHED_UNBALANCED = DATA / "ensemble_unbalanced.csv"
FIELDS = ["seed", "in_orbit_after_180_days", "first_orbit_share", "mass_factor", "shift_along_m_s"]


def run(seeds, path, balanced=True, case=EVERY_PIECE, progress=print):
    """Survivors for each seed, saved one by one. Fails if the file already exists."""
    with open(path, "x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(FIELDS)
        for seed in seeds:
            cloud = draw(np.random.default_rng(seed), balanced, case)
            tracks = track(cloud, coarse=True)
            left = tracks.in_orbit[-1]
            share = round(tracks.first_orbit_share, 4)
            factor, shift = round(cloud.mass_factor, 4), round(cloud.shift[1], 2)
            writer.writerow([seed, left, share, factor, shift])
            f.flush()
            progress(f"seed {seed}: {left} fragments left")


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True, ndmin=1)
