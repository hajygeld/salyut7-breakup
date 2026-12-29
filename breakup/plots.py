"""The two figures in the README."""

import matplotlib.pyplot as plt
import numpy as np

from . import ensemble
from .fragments import EVERY_PIECE, SMALL_DEBRIS

BLUE, ORANGE = "#257de0", "#eb6834"
INK, MUTED, GRID, BASELINE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"

plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": INK,
        "axes.edgecolor": BASELINE,
        "axes.labelcolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "ytick.major.size": 0,
        "axes.axisbelow": True,
        "savefig.dpi": 160,
    }
)


def decay(runs, path):
    """Fragments still in orbit, day by day, for both cases."""
    fig, ax = plt.subplots(figsize=(8, 4.4), layout="constrained")
    ax.set_title(
        "Fragments still in orbit, by what takes the momentum", loc="left", fontweight="bold"
    )
    ax.set_xlabel("Days after the breakup")
    ax.set_xlim(0, 188)
    ax.set_ylim(0, 9000)
    ax.set_xticks(range(0, 181, 30))
    ax.yaxis.set_major_formatter("{x:,.0f}")
    ax.grid(axis="y", color=GRID, lw=0.8)
    for case, color, side in ((SMALL_DEBRIS, ORANGE, 1), (EVERY_PIECE, BLUE, -1)):
        in_orbit = runs[case]
        ax.plot(in_orbit, color=color, lw=2, label=case.capitalize())
        for day in (30, 90, 180):
            ax.plot(day, in_orbit[day], "o", color=color, ms=8, mec="white", mew=2, clip_on=False)
            ax.annotate(
                f"{in_orbit[day]:,}",
                (day, in_orbit[day]),
                (0, 9 * side),
                textcoords="offset points",
                ha="center",
                va="bottom" if side > 0 else "top",
            )
    ax.legend(frameon=False, loc="upper right")
    fig.savefig(path)
    plt.close(fig)


def spread(path, every_piece=None, small_debris=None, unbalanced=ensemble.PUBLISHED_UNBALANCED):
    """The three sets of runs on one scale."""
    panels = (
        (unbalanced, MUTED, "Every piece, momentum corrected after the draw"),
        (every_piece or ensemble.PUBLISHED[EVERY_PIECE], BLUE, "Every piece"),
        (small_debris or ensemble.PUBLISHED[SMALL_DEBRIS], ORANGE, "Small debris"),
    )
    left = [ensemble.load(source)["in_orbit_after_180_days"] for source, _, _ in panels]
    low, high = min(n.min() for n in left), max(n.max() for n in left)
    bins = np.arange(low // 25 * 25, high + 26, 25)
    fig, axes = plt.subplots(3, 1, figsize=(8, 6), sharex=True, layout="constrained")
    for ax, n, (_, color, title) in zip(axes, left, panels, strict=True):
        ax.hist(n, bins, color=color, rwidth=0.88)
        ax.set_title(f"{title}, {len(n)} runs", loc="left", fontweight="bold")
        ax.set_ylabel("Runs")
        ax.yaxis.get_major_locator().set_params(integer=True, nbins=4)
        ax.grid(axis="y", color=GRID, lw=0.8)
    axes[-1].set_xlabel("Fragments still in orbit after 180 days")
    axes[-1].xaxis.set_major_formatter("{x:,.0f}")
    fig.savefig(path)
    plt.close(fig)
