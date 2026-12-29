"""Data files, saved results and figures."""

import numpy as np
import pytest

from breakup import atmosphere, ensemble


def test_data_ships_with_the_package():
    altitudes, log_density = atmosphere.load()
    assert log_density.shape == (atmosphere.DAYS, len(altitudes))
    assert len(ensemble.load()) == 40
    assert len(ensemble.load(ensemble.PUBLISHED_UNBALANCED)) == 20


def test_figures_accept_a_single_run(tmp_path):
    pytest.importorskip("matplotlib").use("Agg")
    from breakup import plots

    one = tmp_path / "one.csv"
    one.write_text(",".join(ensemble.FIELDS) + "\n1,2000,0.25,1.0,0.0\n", encoding="utf-8")
    plots.spread(tmp_path / "spread.png", balanced=one)
    plots.decay(np.linspace(8571, 754, 181).round().astype(int), tmp_path / "decay.png")
    assert (tmp_path / "spread.png").stat().st_size > 0
    assert (tmp_path / "decay.png").stat().st_size > 0
