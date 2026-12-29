"""An option which phsh does not know is an error. A LEED program gets the arguments of phsh, but not its name."""

import os
import re
import sys

import pytest

from phaseshifts import cli, phsh

FILES = ["-b", "ni.bul", "-s", "cu.inp"]
PASSED_ON = "phsh: these are only passed on to the LEED program, because phsh does not know them: "


class Backend:
    """A backend which only counts its calculations."""

    name = "bvh"

    def __init__(self):
        self.calls = 0

    def autogen_from_input(self, bulk_file, slab_file, **kwargs):
        """Do nothing."""
        self.calls += 1
        return []


@pytest.fixture
def backend(tmp_path, monkeypatch):
    """The fake backend, a folder for it, and a LEED program which is not in the environment."""
    result = Backend()
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(phsh._backend_registry, "get_backend", lambda name=None, **kwargs: result)
    for name in ("PHASESHIFTS_LEED", "CSEARCH_LEED", "CLEED_PHASE"):
        monkeypatch.delenv(name, raising=False)
    return result


@pytest.fixture
def leed(backend, monkeypatch):
    """Name a LEED program in the environment, and return the list of its commands."""
    commands = []
    monkeypatch.setenv("PHASESHIFTS_LEED", "cleed_nsym")
    monkeypatch.setattr(phsh.subprocess, "check_call", commands.append)
    return commands


def start(monkeypatch, *arguments, command=("phsh",)):
    """Start phsh, or phaseshifts with the same arguments."""
    monkeypatch.setattr(sys, "argv", [*command, *arguments])
    return cli.main() if command[0] == "phaseshifts" else phsh.main()


@pytest.mark.parametrize("command", [("phsh",), ("phaseshifts", "phsh"), ("phaseshifts",)])
@pytest.mark.parametrize(
    "arguments, message",
    [
        (["--backed", "bvh"], "There is no option --backed. The nearest one is --backend"),
        (["--backed=bvh"], "There is no option --backed. The nearest one is --backend"),
        (["--slap", "cu.inp"], "There is no option --slap. The nearest one is --slab"),
        (["--Range", "20", "60"], "There is no option --Range. The nearest one is --range"),
        (["-R", "20", "60"], "There is no option -R. The nearest one is -r"),
        (["-o", "ni.res"], "There is no option -o"),
        (["--qqqq"], "There is no option --qqqq"),
        # argparse reads this as "-b ackend", and the word bvh is left
        (["-backend", "bvh"], "The word bvh belongs to no option. The option nearest to -backend is --backend"),
        (["-v", "other.inp"], "The word other.inp belongs to no option"),
    ],
)
def test_unknown_option_is_an_error(backend, monkeypatch, capsys, command, arguments, message):
    """'phsh --backed bvh' calculated with the default backend and said nothing."""
    # CLEED sets this for its search, also if phsh is not used there
    monkeypatch.setenv("CSEARCH_LEED", "cleed_nsym")

    assert start(monkeypatch, *arguments, *FILES, command=command) == 2

    output = capsys.readouterr()
    assert output.err.splitlines()[0].endswith(": 'E: %s'" % message)
    assert "--help" in output.err
    assert output.out == "" and backend.calls == 0 and os.listdir(".") == []


@pytest.mark.parametrize("option", ["-g", "-a"])
def test_unknown_option_without_the_leed_program(leed, backend, monkeypatch, capsys, option):
    """With these options no LEED program is started, so nobody else can know the option."""
    assert start(monkeypatch, *FILES, "--backed", "bvh", option) == 2
    assert "nearest one is --backend" in capsys.readouterr().err
    assert leed == [] and backend.calls == 0


@pytest.mark.parametrize("command", [("phsh",), ("phaseshifts", "phsh")])
def test_unknown_option_for_the_leed_program(leed, backend, monkeypatch, capsys, command):
    """The options of CLEED are not those of phsh. One line names them."""
    assert not start(monkeypatch, *FILES, "-o", "ni.res", "-e", command=command)
    assert capsys.readouterr().err == PASSED_ON + "-o ni.res -e\n"
    assert leed == [["cleed_nsym", *FILES, "-o", "ni.res", "-e"]] and backend.calls == 1

    assert not start(monkeypatch, *FILES, command=command)
    assert capsys.readouterr().err == ""


@pytest.mark.parametrize("choice", [["--backend", "bvh"], ["--backend=bvh"], []])
def test_arguments_of_the_leed_program(leed, backend, monkeypatch, choice):
    """CLEED got the name of phsh as its first argument, and present versions stop at a word without an option."""
    assert not start(monkeypatch, *choice, *FILES, "-o", "ni.res")
    assert leed == [["cleed_nsym", *FILES, "-o", "ni.res"]]


def test_arguments_from_python(leed, backend, monkeypatch, capsys):
    """The arguments of a program which calls phsh.main() are not those of phsh, and stay as they are."""
    own = ["script.py", "--own", "word"]
    monkeypatch.setattr(sys, "argv", list(own))
    arguments = ["phsh", *FILES]
    for given in (arguments, arguments[1:]):  # the name of the command was never necessary
        assert not phsh.main(given)
    assert leed == 2 * [["cleed_nsym", *FILES]]
    assert sys.argv == own and arguments == ["phsh", *FILES] and capsys.readouterr().err == ""

    assert phsh.main(["phsh", *FILES, "-g", "--backed", "bvh"]) == 2
    assert "There is no option --backed" in capsys.readouterr().err
    for nothing in (["phsh"], []):
        with pytest.raises(SystemExit) as error:
            phsh.main(nothing)
        assert not error.value.code and re.search("(?m)^ +--backend", capsys.readouterr().out)
