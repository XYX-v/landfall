from landfall import __version__
from landfall.cli import main


def test_version_string():
    assert __version__ == "1.1.0"


def test_cli_help_exits_zero():
    assert main([]) == 0


def test_cli_export_braf(capsys):
    assert main(["export", "--query", "BRAF V600E", "--format", "json"]) == 0
    text = capsys.readouterr().out
    assert "BRAF" in text
    assert "0.992106" in text
