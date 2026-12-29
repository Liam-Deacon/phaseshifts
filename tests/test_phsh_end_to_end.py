"""Run the command phsh for Cu on Ni(111) from the CLEED input files to the phase shift files."""

import math
import os
import re
import subprocess
import sys

import pytest

BULK = """\
c: Ni(111)
a1:       1.2450  -2.1564   0.0000
a2:       1.2450   2.1564   0.0000
a3:       0.0000   0.0000  -6.0990
m1:  1. 0.
m2:  0. 1.
vr:   -8.00
vi:     4.00
pb: Ni_BVH  0.0000    +0.0000   0.0000  dr3 0.025 0.025 0.025
pb: Ni_BVH  1.2450    -0.7188  -2.0330  dr3 0.025 0.025 0.025
pb: Ni_BVH  1.2450    +0.7188  -4.0660  dr3 0.025 0.025 0.025
ei: 70.
ef: 498.1
es: 4.
lm: 9
"""

OVERLAYER = """\
a1:       1.2450   2.1564   0.0000
a2:       1.2450  -2.1564   0.0000
m1:  1. 0.
m2:  0. 1.
po: Cu_BVH  0.0000   0.0000  6.0900 dr3  0.032  0.032  0.032
po: Ni_BVH  1.2450  -0.7188  4.0600 dr3  0.025  0.025  0.025
po: Ni_BVH  1.2450   0.7188  2.0300 dr3  0.025  0.025  0.025
"""

# Phases for l = 0 to 8 at some energies in eV. The densities of Ni and Cu for them are from our own independent program
# for the Hartree-Fock equations with relativity, not from phsh0. The potential and the phases are from phsh1 and
# phsh2rel with all corrections. The tests in the folder bvh compare these two with exact answers.
# In the versions up to 1.0.0 the electrons of 3d8 and 4s1 repelled themselves. The phases differed by up to 0.112 for
# Cu and 0.067 for Ni.
EXPECTED = {
    "Ni_BVH.phs": {
        20: [-0.5873, -0.0559, -0.2245, 0.0128, 0.0006, 0.0000, 0.0000, 0.0000, 0.0000],
        220: [0.6840, -1.2394, -0.2120, 1.2191, 0.5347, 0.2601, 0.1177, 0.0436, 0.0128],
        600: [-0.3531, 1.1013, -0.4598, -1.5461, 0.9664, 0.6128, 0.4023, 0.2712, 0.1810],
    },
    "Cu_BVH.phs": {
        20: [-0.7844, -0.2128, -0.4219, 0.0024, -0.0001, 0.0000, 0.0000, 0.0000, 0.0000],
        220: [0.6885, -1.2560, -0.2863, 1.0492, 0.4103, 0.1578, 0.0374, 0.0004, -0.0036],
        600: [-0.3181, 1.1189, -0.4862, 1.5170, 0.8739, 0.5219, 0.3257, 0.2004, 0.1219],
    },
}


def read_phases(path):
    """Return {energy in eV: phases} of a CLEED phase shift file."""
    lines = path.read_text().splitlines()[1:]
    return dict(
        (int(round(float(energy) * 27.21)), [float(number) for number in re.findall(r"-?\d+\.\d+", phases)])
        for energy, phases in zip(lines[::2], lines[1::2])
    )


@pytest.mark.needs_programs
@pytest.mark.parametrize("command", [["phaseshifts", "phsh"], ["phaseshifts.phsh"]])
def test_phsh_command_gives_the_right_phases(tmp_path, command):
    (tmp_path / "ni.bul").write_text(BULK)
    (tmp_path / "ni_cu.inp").write_text(OVERLAYER)
    tmp_dir = tmp_path / "tmp"
    tmp_dir.mkdir()
    child_env = dict((name, value) for name, value in os.environ.items() if name != "CLEED_PHASE")
    arguments = ["--backend", "bvh", "-b", "ni.bul", "-s", "ni_cu.inp", "-t", str(tmp_dir), "-f", "cleed", "-g"]

    process = subprocess.Popen(
        [sys.executable, "-m"] + command + arguments,
        cwd=str(tmp_path),
        env=child_env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    try:
        output = process.communicate(timeout=120)[0]
    finally:
        if process.poll() is None:
            process.kill()
    assert process.returncode == 0, output.decode("utf-8", "replace")

    for filename, expected in EXPECTED.items():
        phases = read_phases(tmp_path / filename)
        assert len(phases) == 117
        for energy, expected_phases in expected.items():
            assert len(phases[energy]) == 11
            for phase, expected_phase in zip(phases[energy], expected_phases):
                difference = (phase - expected_phase + math.pi / 2) % math.pi - math.pi / 2
                assert abs(difference) < 2e-3, (filename, energy)


@pytest.mark.needs_programs
def test_an_old_density_of_the_bulk_is_named_in_the_files_of_the_slab(tmp_path):
    """The slab has only Cu, but its potential uses the zero of the bulk. The result had no note about the old Ni."""
    (tmp_path / "ni.bul").write_text(BULK)
    (tmp_path / "cu.inp").write_text("".join(line for line in OVERLAYER.splitlines(True) if "po: Ni" not in line))
    child_env = dict((name, value) for name, value in os.environ.items() if name != "CLEED_PHASE")
    command = [
        sys.executable,
        "-m",
        "phaseshifts.phsh",
        "--backend",
        "bvh",
        "-b",
        "ni.bul",
        "-s",
        "cu.inp",
        "-t",
        "tmp",
        "-f",
        "cleed",
    ]
    (tmp_path / "tmp").mkdir()
    headers, errors = [], []
    for _ in range(2):
        result = subprocess.run(command, cwd=str(tmp_path), env=child_env, capture_output=True, check=True)
        errors.append(result.stderr.decode())
        headers.append((tmp_path / "Cu_BVH.phs").read_text().splitlines()[0])
        old = tmp_path / "tmp" / "at_Ni.i"
        old.write_text(old.read_text().replace("(phsh0 with open-shells)", "(phsh0 1.0.0)"))
    assert "open-shells" not in headers[0] + errors[0]
    assert headers[1].endswith(" (open-shells not certain: at_Ni.i)")
    assert errors[1].count("does not say if it has the correction open-shells") == 1 and "at_Ni.i' does" in errors[1]
