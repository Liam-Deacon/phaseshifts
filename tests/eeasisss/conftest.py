"""
Builds of EEASiSSS of 2021 for the tests in this folder.

They need a compiler and the supplement of the article: PHASESHIFTS_EEASISSS_FILE names it, or it comes from the
installed program. Without them these tests are skipped. With PHASESHIFTS_REQUIRE_EEASISSS=1 this is an error. This is not
the variable for the programs of Barbieri and Van Hove, because nobody can fetch the supplement with a program.
"""

import os
import shutil
import sys
import warnings

import pytest

from phaseshifts import eeasisss
from phaseshifts.eeasisss import programs, run, selftest

sys.path.insert(0, os.path.dirname(__file__))  # for own_calculation.py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(__file__)), "bvh"))  # for solvers.py


def _file_of_the_user():
    record = eeasisss.installed()
    name = os.environ.get("PHASESHIFTS_EEASISSS_FILE")
    return name or (os.path.join(record["folder"], programs.ARCHIVE_NAME) if record else None)


SUPPLEMENT = _file_of_the_user()


@pytest.fixture(autouse=True)
def no_folder_of_the_user(monkeypatch, tmp_path):
    """No test here uses or changes the program of the user."""
    monkeypatch.setenv("PHASESHIFTS_EEASISSS_DIR", str(tmp_path / "no program"))


@pytest.fixture(scope="session")
def supplement():
    """The path of the supplement of the article."""
    reason = None
    if not SUPPLEMENT or not os.path.isfile(SUPPLEMENT):
        reason = "the supplement is missing, set PHASESHIFTS_EEASISSS_FILE or type: phaseshifts fetch-eeasisss"
    elif not shutil.which((os.environ.get("FC") or "gfortran").split()[0]):
        reason = "there is no Fortran compiler"
    if reason and os.environ.get("PHASESHIFTS_REQUIRE_EEASISSS"):
        pytest.fail("PHASESHIFTS_REQUIRE_EEASISSS is set, but " + reason, pytrace=False)
    if reason:
        pytest.skip(reason)
    return os.path.abspath(SUPPLEMENT)


@pytest.fixture(scope="session")
def builds(supplement, tmp_path_factory):
    """A function which returns the record of a build. Each one is made once. The argument is a left out correction."""
    made = {}

    def build(without=None):
        if without not in made:
            folder = str(tmp_path_factory.mktemp("build"))
            options = (
                {"without": [without]} if without in programs.corrections.NAMES else {"uncorrected": bool(without)}
            )
            with pytest.MonkeyPatch.context() as patch:
                patch.setenv("PHASESHIFTS_EEASISSS_DIR", folder)
                made[without] = eeasisss.fetch(supplement, yes=True, show=lambda text: None, **options), folder
        return made[without][0]

    build.folder = lambda without=None: (build(without), made[without][1])[1]
    return build


@pytest.fixture
def calculate(builds, monkeypatch):
    """A function like eeasisss.calculate, with densities of nickel and oxygen which need no other program."""
    monkeypatch.setattr(run, "density", selftest.density)

    def function(path, without=None, **options):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "The phase shift programs in")
            return eeasisss.calculate(str(path), _record=builds(without), **options)

    return function
