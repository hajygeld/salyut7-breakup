"""The two figures in the README."""

import matplotlib.pyplot as plt
import numpy as np

from . import ensemble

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


def decay(in_orbit, path):
    """Fragments still in orbit, day by day."""
    fig, ax = plt.subplots(figsize=(8, 4.2), layout="constrained")
    ax.plot(in_orbit, color=BLUE, lw=2)
    ax.set_title("Fragments still in orbit", loc="left", fontweight="bold")
    ax.set_xlabel("Days after the breakup")
    ax.set_xlim(0, 188)
    ax.set_ylim(0, 9000)
    ax.set_xticks(range(0, 181, 30))
    ax.yaxis.set_major_formatter("{x:,.0f}")
    ax.grid(axis="y", color=GRID, lw=0.8)
    for day, dx, dy in ((0, 10, -2), (1, 10, 4), (30, 6, 8), (90, 6, 8), (180, -14, 10)):
        ax.plot(day, in_orbit[day], "o", color=BLUE, ms=8, mec="white", mew=2, clip_on=False)
        ax.annotate(
            f"{in_orbit[day]:,}", (day, in_orbit[day]), (dx, dy), textcoords="offset points"
        )
    fig.savefig(path)
    plt.close(fig)


def spread(path, unbalanced=ensemble.PUBLISHED_UNBALANCED, balanced=ensemble.PUBLISHED):
    """What balancing the draw does to the result."""
    fig, axes = plt.subplots(2, 1, figsize=(8, 4.4), sharex=True, layout="constrained")
    before, after = (ensemble.load(p)["in_orbit_after_180_days"] for p in (unbalanced, balanced))
    low, high = min(before.min(), after.min()), max(before.max(), after.max())
    bins = np.arange(low // 25 * 25, high + 26, 25)
    for ax, left, colour, title in (
        (axes[0], before, ORANGE, "Momentum corrected after the draw"),
        (axes[1], after, BLUE, "Only draws that already balance"),
    ):
        ax.hist(left, bins, color=colour, rwidth=0.88)
        ax.set_title(f"{title}, {len(left)} runs", loc="left", fontweight="bold")
        ax.set_ylabel("Runs")
        ax.yaxis.get_major_locator().set_params(integer=True, nbins=4)
        ax.grid(axis="y", color=GRID, lw=0.8)
    axes[1].set_xlabel("Fragments still in orbit after 180 days")
    axes[1].xaxis.set_major_formatter("{x:,.0f}")
    fig.savefig(path)
    plt.close(fig)
