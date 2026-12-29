"""Data files, saved results and figures."""

import numpy as np
import pytest

from breakup import atmosphere, ensemble


def test_data_ships_with_the_package():
    altitudes, log_density = atmosphere.load()
    assert log_density.shape == (atmosphere.DAYS, len(altitudes))
    assert all(len(ensemble.load(path)) == 40 for path in ensemble.PUBLISHED.values())
    assert len(ensemble.load(ensemble.PUBLISHED_UNBALANCED)) == 20


def test_figures_accept_a_single_run(tmp_path):
    pytest.importorskip("matplotlib").use("Agg")
    from breakup import plots
    from breakup.fragments import CASES

    one = tmp_path / "one.csv"
    one.write_text(",".join(ensemble.FIELDS) + "\n1,2000,0.25,1.0,0.0\n", encoding="utf-8")
    plots.spread(tmp_path / "spread.png", every_piece=one)
    line = np.linspace(8571, 843, 181).round().astype(int)
    plots.decay(dict.fromkeys(CASES, line), tmp_path / "decay.png")
    assert (tmp_path / "spread.png").stat().st_size > 0
    assert (tmp_path / "decay.png").stat().st_size > 0
