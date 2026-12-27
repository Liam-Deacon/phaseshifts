"""Start the compiled programs of ``phaseshifts fetch-bvh`` directly, as with the module phshift2007."""

import os
import shutil
import subprocess

import pytest

from phaseshifts import bvh

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT_DIR = os.path.join(os.path.dirname(HERE), "phaseshifts", "examples", "input_files")
RE_DIR = os.path.join(HERE, "Re0001")


def run_program(name, folder, files, answer=""):
    """Copy the files {name: source} into the folder, and run the program there. Return what it writes."""
    for target, source in files.items():
        shutil.copy(source, str(folder / target))
    result = subprocess.run(
        [os.path.join(bvh.installed()["folder"], name)],
        input=answer.encode(),
        cwd=str(folder),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=60,
    )
    assert result.returncode == 0, "%s failed: %s" % (name, result.stderr.decode())
    return result.stdout


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "program, files, outputs",
    [
        ("phsh0", {"atorb": os.path.join(INPUT_DIR, "atorb_Au.txt")}, ["at_Au.i"]),
        (
            "phsh1",
            {
                "atomic.i": os.path.join(INPUT_DIR, "atomic_Au_bulk.i"),
                "cluster.i": os.path.join(INPUT_DIR, "cluster_Au.i"),
            },
            ["mufftin.d"],
        ),
        ("phsh2rel", {"mufftin.d": os.path.join(RE_DIR, "mufftin_Re_bulk.d")}, ["phasout", "dataph.d", "inpdat"]),
    ],
    ids=["phsh0", "phsh1", "phsh2rel"],
)
def test_phshift2007_binary_runs(tmp_path, program, files, outputs):
    """Each program ends without an error and makes its files."""
    run_program(program, tmp_path, files, "0\n0.0\n" if program == "phsh1" else "")
    for name in outputs:
        assert (tmp_path / name).stat().st_size > 0


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "nform, program, output", [(0, "phsh2cav", "phasout"), (1, "phsh2wil", "leedph.d"), (2, "phsh2rel", "phasout")]
)
def test_phshift2007_full_workflow_re(tmp_path, nform, program, output):
    """From the levels of Re to its phase shifts, with the files which each program writes for the next one."""
    run_program("phsh0", tmp_path, {"atorb": os.path.join(RE_DIR, "atorb_Re")})
    density = (tmp_path / "at_Re.i").read_text()
    (tmp_path / "atomic.i").write_text(density * 2)
    with open(os.path.join(RE_DIR, "cluster_Re_bulk.i")) as handle:
        (tmp_path / "cluster.i").write_text("\n   {}\n".format(nform).join(handle.read().rsplit("\n   2\n", 1)))

    run_program("phsh1", tmp_path, {}, "0\n0.0\n")
    run_program(program, tmp_path, {})

    assert (tmp_path / "mufftin.d").stat().st_size > 0
    assert (tmp_path / output).stat().st_size > 1000
