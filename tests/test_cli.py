from landfall import __version__
from landfall.cli import main


def test_version_string():
    assert __version__ == "0.0.0"


def test_cli_help_exits_zero():
    assert main([]) == 0
