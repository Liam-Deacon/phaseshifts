"""Every file has a row in ORIGIN.md, so that nobody adds a file of other authors by accident."""

import fnmatch
import os
import re
import subprocess

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE = os.path.join(ROOT, "ORIGIN.md")


def test_every_file_has_an_origin():
    if not os.path.exists(os.path.join(ROOT, ".git")) or not os.path.isfile(TABLE):
        pytest.skip("this test needs the repository")
    try:
        output = subprocess.check_output(["git", "-C", ROOT, "ls-files", "-z"], stderr=subprocess.PIPE)
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("this test needs git")
    names = [name for name in output.decode("utf-8").split("\0") if name]
    with open(TABLE, encoding="utf-8") as handle:
        rows = handle.read().split("## Files in this repository")[1].split("\n## ")[0].splitlines()
    patterns = [
        pattern for row in rows if row.startswith("| `") for pattern in re.findall("`([^`]+)`", row.split("|")[1])
    ]

    assert len(names) > 100 and len(patterns) > 50
    assert [name for name in names if not any(fnmatch.fnmatchcase(name, pattern) for pattern in patterns)] == []


def test_git_ignores_no_file_of_the_package():
    """The rule for atorb_C.txt, a file of a test, also left out the example with this name."""
    if not os.path.exists(os.path.join(ROOT, ".git")):
        pytest.skip("this test needs the repository")
    command = ["git", "-C", ROOT, "ls-files", "-z", "--others", "--ignored", "--exclude-standard", "phaseshifts"]
    try:
        output = subprocess.check_output(command, stderr=subprocess.PIPE)
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("this test needs git")
    names = [name for name in output.decode("utf-8").split("\0") if name and "__pycache__" not in name]
    assert names == []
