"""The command line, without running any simulation."""

import sys

import pytest

from breakup import __main__ as cli
from breakup import atmosphere, ensemble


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
    seeds, path, balanced = call("ensemble")
    assert (len(seeds), path.name, balanced) == (40, "ensemble.csv", True)
    seeds, path, balanced = call("ensemble", "--unbalanced")
    assert (len(seeds), path.name, balanced) == (20, "ensemble_unbalanced.csv", False)


@pytest.mark.parametrize("runs", ["0", "-1", "two"])
def test_impossible_number_of_runs_is_rejected(call, runs):
    with pytest.raises(SystemExit):
        call("ensemble", "--runs", runs)
    assert not call.calls


@pytest.mark.parametrize(
    ("command", "path"),
    [
        ("ensemble", ensemble.PUBLISHED),
        ("ensemble", ensemble.PUBLISHED_UNBALANCED),
        ("atmosphere", atmosphere.TABLE),
    ],
)
def test_published_files_are_never_replaced(call, command, path):
    with pytest.raises(SystemExit, match="already exists"):
        call(command, "--output", path)
    assert not call.calls


def test_earlier_results_are_never_replaced(call, tmp_path):
    (tmp_path / "ensemble.csv").write_text("earlier results", encoding="utf-8")
    with pytest.raises(SystemExit, match="already exists"):
        call("ensemble", "--runs", "3")
    assert not call.calls


def test_missing_output_folder_is_created(call, tmp_path):
    call("ensemble", "--output", tmp_path / "new" / "runs.csv")
    assert (tmp_path / "new").is_dir()
