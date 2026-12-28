"""
Builds of the programs for the tests in this folder.

The tests build the programs themselves, because they compare builds with and without the corrections. They need a
compiler and the official archive: PHASESHIFTS_BVH_ARCHIVE names it, or it comes from the installed programs. Without
them these tests are skipped. With PHASESHIFTS_REQUIRE_PROGRAMS=1 this is an error.
"""

import os
import shutil
import sys
import warnings

import pytest

from phaseshifts import bvh
from phaseshifts.bvh import corrections, programs

sys.path.insert(0, os.path.dirname(__file__))  # for solvers.py


def _archive_of_the_user():
    name = os.environ.get("PHASESHIFTS_BVH_ARCHIVE")
    record = bvh.installed()
    return name or (os.path.join(record["folder"], programs.ARCHIVE_NAME) if record else None)


ARCHIVE = _archive_of_the_user()


@pytest.fixture(autouse=True)
def no_folder_of_the_user(monkeypatch, tmp_path):
    """No test here uses or changes the programs of the user."""
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", str(tmp_path / "no programs"))


@pytest.fixture(scope="session")
def archive():
    """The path of the official archive."""
    reason = None
    if not ARCHIVE or not os.path.isfile(ARCHIVE):
        reason = "the official archive is missing, set PHASESHIFTS_BVH_ARCHIVE or type: phaseshifts fetch-bvh"
    elif not shutil.which((os.environ.get("FC") or "gfortran").split()[0]):
        reason = "there is no Fortran compiler"
    if reason and os.environ.get("PHASESHIFTS_REQUIRE_PROGRAMS"):
        pytest.fail("PHASESHIFTS_REQUIRE_PROGRAMS is set, but " + reason, pytrace=False)
    if reason:
        pytest.skip(reason)
    return os.path.abspath(ARCHIVE)


class Builds:
    """Builds with different corrections. Each one is made once."""

    def __init__(self, folder, archive):
        self.folder, self.archive, self.made = folder, archive, {}

    def _make(self, name, **options):
        if name not in self.made:
            folder = str(self.folder / name.replace(" ", "-"))
            with pytest.MonkeyPatch.context() as patch:
                patch.setenv("PHASESHIFTS_BVH_DIR", folder)
                bvh.fetch(self.archive, yes=True, show=lambda text: None, **options)
            self.made[name] = folder
        return self.made[name]

    def complete(self):
        return self._make("complete")

    def original(self):
        return self._make("original", uncorrected=True)

    def without(self, *names):
        assert set(names) <= set(corrections.NAMES)
        return self._make("without " + " ".join(names), without=list(names))

    def like_version_019(self):
        """Double precision, spheres which ended at a point of the mesh, and electrons which repel themselves."""
        return self._make("old", without=["sphere-radius", "open-shells"], extra=["precision"])

    def extra(self, name):
        return self._make("with " + name, extra=[name])


@pytest.fixture(scope="session")
def builds(archive, tmp_path_factory):
    return Builds(tmp_path_factory.mktemp("builds"), archive)


@pytest.fixture
def installed(builds, monkeypatch):
    """The programs with all corrections are installed."""
    folder = builds.complete()
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
    return folder


@pytest.fixture
def three(builds, monkeypatch):
    """
    Return a function which calls another function with three builds: with all corrections, without one of them, and
    the untouched programs. It returns the three results.
    """

    def compare(name, function):
        results = []
        for folder in (builds.complete(), builds.without(name), builds.original()):
            monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", "The phase shift programs in")
                results.append(function())
        return results

    return compare
