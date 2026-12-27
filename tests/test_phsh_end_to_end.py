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

# Phases for l = 0 to 8 at some energies in eV. They were calculated with the
# original programs phsh0, phsh1 and phsh2 from the same atomic and cluster files.
# phsh2 had one correction: it kept the sign of the potential, which is above the
# muffin-tin zero at the edge of Cu. Without it the phases of Cu differ by 0.010.
# phsh1 had four changes: it normalised the densities, which are lines in comments
# there, it had all shells of neighbours and not only 30, its routine SUMAX had the
# correct weights at the ends of the integrals, and gfortran made all real numbers
# double precision. It got the bulk muffin-tin zero of the library, -1.4596 Ry,
# because its own sum is not complete. tests/test_muffin_tin_zero.py checks this value.
# phsh2 ends the sphere at the last point of its mesh, 0.4 % behind the radius of Ni and Cu. This is 0.0024 rad here.
EXPECTED = {
    "Ni_BVH.phs": {
        20: [-0.52024, 0.00054, -0.17814, 0.01509, 0.00080, 0.00003, 0.00000, 0.00000, 0.00000],
        220: [0.70906, -1.21200, -0.17869, 1.25511, 0.55929, 0.27994, 0.13403, 0.05258, 0.01620],
        600: [-0.33503, 1.12031, -0.43846, -1.52353, 0.98648, 0.63115, 0.41722, 0.28484, 0.19270],
    },
    "Cu_BVH.phs": {
        20: [-0.67232, -0.13193, -0.33407, 0.00664, 0.00026, 0.00001, 0.00000, 0.00000, 0.00000],
        220: [0.71825, -1.22354, -0.24821, 1.09279, 0.44646, 0.19405, 0.06980, 0.01918, 0.00400],
        600: [-0.29752, 1.13999, -0.46352, 1.54128, 0.89683, 0.54606, 0.34719, 0.22283, 0.14260],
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
def test_phsh_command_matches_original_programs(tmp_path, command):
    (tmp_path / "ni.bul").write_text(BULK)
    (tmp_path / "ni_cu.inp").write_text(OVERLAYER)
    tmp_dir = tmp_path / "tmp"
    tmp_dir.mkdir()
    child_env = dict((name, value) for name, value in os.environ.items() if name != "CLEED_PHASE")
    arguments = ["-b", "ni.bul", "-s", "ni_cu.inp", "-t", str(tmp_dir), "-f", "cleed", "-g"]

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
                assert abs(difference) < 3e-3, (filename, energy)
