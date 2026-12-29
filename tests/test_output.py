"""Saving results, with the slow calculations replaced by stand-ins."""

from types import SimpleNamespace

import numpy as np
import pytest

from breakup import atmosphere, ensemble


@pytest.fixture
def quick(monkeypatch):
    cloud = SimpleNamespace(mass_factor=1.0, shift=np.zeros(3))
    tracks = SimpleNamespace(in_orbit=np.array([8571, 754]), first_orbit_share=0.25)
    monkeypatch.setattr(ensemble, "draw", lambda rng, balanced, case: cloud)
    monkeypatch.setattr(ensemble, "track", lambda cloud, coarse: tracks)
    profile = np.zeros(len(atmosphere.ALTITUDES))
    monkeypatch.setattr(atmosphere, "daily_profile", lambda day, weather: profile)


def test_each_run_is_saved_as_it_finishes(quick, tmp_path):
    path, saved = tmp_path / "runs.csv", []
    ensemble.run(range(1, 4), path, progress=lambda _: saved.append(len(ensemble.load(path))))
    assert saved == [1, 2, 3]


def test_ensemble_does_not_replace_a_file(quick, tmp_path):
    path = tmp_path / "runs.csv"
    path.write_text("earlier", encoding="utf-8")
    with pytest.raises(FileExistsError):
        ensemble.run([1], path)
    assert path.read_text(encoding="utf-8") == "earlier"


def test_two_ensembles_cannot_share_a_file(quick, tmp_path):
    path = tmp_path / "runs.csv"

    def start_another(_):
        with pytest.raises(FileExistsError):
            ensemble.run([2], path)

    ensemble.run([1], path, progress=start_another)
    assert ensemble.load(path)["seed"].tolist() == [1]


def test_density_table_is_saved_under_the_exact_name(quick, tmp_path):
    other = tmp_path / "weather.npz"
    other.write_text("earlier", encoding="utf-8")
    atmosphere.build(tmp_path / "weather")
    assert other.read_text(encoding="utf-8") == "earlier"
    with np.load(tmp_path / "weather") as table:
        assert table["log_density"].shape == (atmosphere.DAYS, len(atmosphere.ALTITUDES))


def test_density_table_does_not_replace_a_file(quick, tmp_path):
    path = tmp_path / "density.npz"
    path.write_text("earlier", encoding="utf-8")
    with pytest.raises(FileExistsError):
        atmosphere.build(path)
    assert path.read_text(encoding="utf-8") == "earlier"
