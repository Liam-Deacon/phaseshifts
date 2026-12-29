import sys

import pytest

from phaseshifts import cli, phsh

PHSH_ARGS = ["-b", "b.bul", "-s", "i.inp", "-f", "cleed", "-S", "store", "-g", "-v"]


@pytest.mark.parametrize(
    "argv, expected",
    [
        (["phsh"] + PHSH_ARGS, PHSH_ARGS),
        (PHSH_ARGS, PHSH_ARGS),
        (["phsh", "--help"], ["--help"]),
        ([], []),
    ],
)
def test_cli_forwards_phsh_arguments_in_order(monkeypatch, argv, expected):
    seen = []
    monkeypatch.setattr(phsh, "main", lambda: seen.append(list(sys.argv)))
    monkeypatch.setattr(sys, "argv", ["phaseshifts"] + argv)

    cli.main()

    assert seen == [["phsh.py"] + expected]


def test_cli_keeps_own_help(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["phaseshifts", "--help"])

    with pytest.raises(SystemExit) as error:
        cli.main()

    assert error.value.code == 0
    assert "atorb" in capsys.readouterr().out


def test_atorb_refuses_an_unknown_option(tmp_path, monkeypatch, capsys):
    """Before version 2.0 a typing error wrote the input files of all elements with the default values."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["phaseshifts", "atorb", "--methd", "LDA"])
    with pytest.raises(SystemExit) as error:
        cli.main()
    assert error.value.code == 2
    assert "--methd" in capsys.readouterr().err
    assert not list(tmp_path.iterdir())
