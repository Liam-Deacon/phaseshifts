"""
Settings of the tests.

The tests check the installed package. Without one, or with PHASESHIFTS_TEST_USE_SOURCE=1, they check the source.

The programs of Barbieri and Van Hove are not a part of this package. Tests with the mark ``needs_programs`` calculate
with them, and are skipped if they are not installed. With PHASESHIFTS_REQUIRE_PROGRAMS=1 this is an error.
Tests with the fixture ``programs`` check files and messages around a calculation. Without the programs they use the
recorded results of stand_in.py. Tests with the fixture ``stand_in`` always do.
"""

import os
import shutil
import signal
import sys
from importlib.machinery import PathFinder

import pytest

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))

_installed_paths = [path for path in sys.path if os.path.abspath(path or os.curdir) != PROJECT_ROOT]
if os.environ.get("PHASESHIFTS_TEST_USE_SOURCE") or PathFinder.find_spec("phaseshifts", _installed_paths) is None:
    sys.path.insert(0, PROJECT_ROOT)
else:
    sys.path[:] = _installed_paths


def pytest_configure(config):
    config.addinivalue_line("markers", "needs_programs: calculates with the programs of Barbieri and Van Hove")


def pytest_runtest_setup(item):
    if item.get_closest_marker("needs_programs") is None:
        return
    from phaseshifts import bvh

    if bvh.installed():
        return
    reason = "the programs of Barbieri and Van Hove are not installed, type: phaseshifts fetch-bvh"
    if os.environ.get("PHASESHIFTS_REQUIRE_PROGRAMS"):
        pytest.fail("PHASESHIFTS_REQUIRE_PROGRAMS is set, but " + reason, pytrace=False)
    pytest.skip(reason)


@pytest.fixture
def stand_in(monkeypatch):
    """Replace the programs by recorded results."""
    import stand_in as module

    module.use(monkeypatch)
    return module


@pytest.fixture
def programs(request):
    """The programs, or the recorded results if they are not installed."""
    from phaseshifts import bvh

    return bvh if bvh.installed() else request.getfixturevalue("stand_in")


@pytest.fixture
def compiler(monkeypatch, tmp_path_factory):
    """A test which stops before the compiler is used also runs on a computer which has none."""
    if not shutil.which("gfortran"):
        script = tmp_path_factory.mktemp("compiler") / "version.py"
        script.write_text("print('GNU Fortran, only a name for the tests')")
        monkeypatch.setenv("FC", '"%s" "%s"' % (sys.executable, script))


@pytest.fixture
def stop_later():
    """
    Stop a process after the test, if it still runs then because the test failed.

    A process with start_new_session=True is stopped together with all processes which it started.
    """
    processes = []
    yield lambda process: processes.append(process) or process
    for process in processes:
        if process.poll() is None:
            if os.name != "nt" and os.getpgid(process.pid) == process.pid:
                os.killpg(process.pid, signal.SIGKILL)
            else:
                process.kill()
            process.wait()


@pytest.fixture(autouse=True)
def no_programs_folder_of_the_user(monkeypatch, tmp_path_factory):
    """No test writes programs into the home folder. PHASESHIFTS_BVH_DIR names another folder with programs."""
    for name in ("PHASESHIFTS_BVH_DIR", "PHASESHIFTS_EEASISSS_DIR"):
        if not os.environ.get(name):
            monkeypatch.setenv(name, str(tmp_path_factory.getbasetemp() / "no_programs"))
