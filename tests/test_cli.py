"""The command line, without running any simulation."""

import sys

import pytest

from breakup import __main__ as cli
from breakup import atmosphere, ensemble
from breakup.fragments import EVERY_PIECE, SMALL_DEBRIS


@pytest.fixture
def call(monkeypatch, tmp_path):
    """Run a command in an empty folder and return what it would have computed."""
    calls = []
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(ensemble, "run", lambda *args: calls.append(args))
    monkeypatch.setattr(atmosphere, "build", lambda *args: calls.append(args))

    def call(*arguments):
        monkeypatch.setattr(sys, "argv", ["breakup", *map(str, arguments)])
        cli.main()
        return calls[-1]

    call.calls = calls
    return call


def test_ensemble_defaults(call):
    for which, runs, name, balanced, case in (
        ("every-piece", 40, "ensemble_every_piece.csv", True, EVERY_PIECE),
        ("small-debris", 40, "ensemble_small_debris.csv", True, SMALL_DEBRIS),
        ("unbalanced", 20, "ensemble_unbalanced.csv", False, EVERY_PIECE),
    ):
        seeds, path, *rest = call("ensemble", which)
        assert (len(seeds), path.name, *rest) == (runs, name, balanced, case)


@pytest.mark.parametrize("runs", ["0", "-1", "two"])
def test_impossible_number_of_runs_is_rejected(call, runs):
    with pytest.raises(SystemExit):
        call("ensemble", "every-piece", "--runs", runs)
    assert not call.calls


@pytest.mark.parametrize(
    ("command", "path"),
    [
        (["ensemble", "every-piece"], ensemble.PUBLISHED[EVERY_PIECE]),
        (["ensemble", "small-debris"], ensemble.PUBLISHED[SMALL_DEBRIS]),
        (["ensemble", "unbalanced"], ensemble.PUBLISHED_UNBALANCED),
        (["atmosphere"], atmosphere.TABLE),
    ],
)
def test_published_files_are_never_replaced(call, command, path):
    with pytest.raises(SystemExit, match="already exists"):
        call(*command, "--output", path)
    assert not call.calls


def test_earlier_results_are_never_replaced(call, tmp_path):
    (tmp_path / "ensemble_every_piece.csv").write_text("earlier results", encoding="utf-8")
    with pytest.raises(SystemExit, match="already exists"):
        call("ensemble", "every-piece", "--runs", "3")
    assert not call.calls


def test_missing_output_folder_is_created(call, tmp_path):
    call("ensemble", "every-piece", "--output", tmp_path / "new" / "runs.csv")
    assert (tmp_path / "new").is_dir()
