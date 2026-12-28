"""
Run EEASiSSS of 2021.

The first program reads the crystal and the densities and writes the potentials for the second one. The second one
calculates the phase shifts. Both run in their own processes in a new temporary folder, without a command shell. Python
reads the files of the second program, which have all digits, and makes the tables.
"""

import os
import re
import shutil
import tempfile
import warnings
from collections import namedtuple
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from .. import bvh
from ..atorb import Atorb
from ..bvh import run as _shared
from ..bvh.errors import ProgramError
from ..conphas import Conphas, _Site, _viper
from . import programs
from .crystal import SMALLEST_L, Crystal, at_radii, density_file, density_on_mesh, potential, radii, symbol

RYDBERG_EV = 13.60569172  # the value in the program

_Result = namedtuple("_Result", "atoms incident inner_potential v0_params radii step accuracy program corrections log")


class Result(_Result):
    """
    The phase shifts of a crystal.

    atoms : a list of :class:`phaseshifts.bvh.PhaseShifts`, one for each type. Their ``energies`` are in eV above the
        potential between the spheres, so they are ``incident - inner_potential``.
    incident : the energies of the electrons above the Fermi level in eV, as in the input file.
    inner_potential : the potential between the spheres in eV for each energy. It is negative.
    v0_params : the four numbers of ViPErLEED for it: max(c0, c1 + c2 / sqrt(E + c3)).
    radii : the radius of the sphere of each type in Bohr radii.
    step : the largest difference in eV between the potentials of the free atoms at these radii. The program shifts the
        potentials in the spheres by this difference, so it is a part of the model which the crystal does not have.
    accuracy : the program calculates each phase in two ways. This is the largest difference in rad. Only the first way
        gives the results. The second one is less exact for heavy elements.
    program : the name and the version of the program.
    corrections : empty, or a text like "uncorrected" if the program was built without some of the corrections.
    log : the text of both programs.
    """

    __slots__ = ()


def calculate(input_file, output_file=None, log_file=None, processes=None, _record=None, _densities=None):
    """
    Calculate the phase shifts of a crystal or of a slab with EEASiSSS of 2021.

    Parameters
    ----------
    input_file : str
        The input file ``inputX`` in the form of the version of 2021. :func:`write_input` writes one.
    output_file : str or None
        The phases in the form of the file ``PHASESHIFTS`` of ViPErLEED.
    log_file : str or None
        The log of the program.
    processes : int or None
        The number of processes for the energies. None takes up to four.

    Returns
    -------
    Result
    """
    record = _record or programs.require()
    with open(input_file, encoding="utf-8", errors="replace") as handle:
        text = handle.read()
    _shared._check_outputs([input_file], [output_file, log_file])
    try:
        crystal = Crystal.read(text)
        crystal.distances()  # finds two atoms at one place before anything is calculated
    except ProgramError as error:
        raise _shared._input_error(error, input_file) from error
    mark = _shared._mark(record, programs)
    densities = {
        charge: (_densities or density)(charge) for charge in sorted(set(atom.charge for atom in crystal.atoms))
    }
    limits, potentials = None, [potential(densities[atom.charge], atom.charge) for atom in crystal.atoms]
    if "radii" in record["corrections"]:
        try:
            size = radii(crystal, potentials)
        except ProgramError as error:
            raise _shared._input_error(error, input_file) from error
        limits = [(radius, radius, 1.0) for radius in size]  # nothing is left to choose for the program
    result = _calculate(record, crystal, densities, potentials, limits, processes or min(4, os.cpu_count() or 1), mark)
    if output_file is not None:
        _shared._write(output_file, _phaseshifts_file(result))
    if log_file is not None:
        _shared._write(log_file, result.log)
    return result


def density(charge):
    """
    Return 4 pi r^2 rho of a free atom on the mesh of the program, from the atomic program of E. L. Shirley.

    The atom is relativistic with the local density approximation, as in the examples of the author of EEASiSSS.
    """
    folder = tempfile.mkdtemp(prefix="phaseshifts-")
    try:
        path = os.path.join(folder, "density")
        source = os.path.join(folder, "atorb")
        Atorb.gen_input(
            symbol(charge), filename=source, output=path, ngrid=4000, rel=True, method="1.0", mixing_SCF=0.2
        )
        bvh.hartfock(source)
        with open(path, encoding="latin-1") as handle:
            rows = handle.read().replace("D", "E").split("\n")
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    first, last, count = float(rows[3][:15]), float(rows[3][15:30]), int(rows[3][30:35])
    mesh = first * (last / first) ** (np.arange(1, count + 1) / count)
    return density_on_mesh(mesh, np.array(rows[4 : 4 + count], float), charge)


def _calculate(record, crystal, densities, potentials, limits, processes, mark):
    count = 1 + int(round((crystal.energies[1] - crystal.energies[0]) / crystal.energies[2]))
    processes = min(processes, count)
    folder = tempfile.mkdtemp(prefix="phaseshifts-")
    try:
        for charge, values in densities.items():
            _shared._write(os.path.join(folder, "chgden" + symbol(charge)), density_file(values, charge))
        _shared._write(os.path.join(folder, "inputX"), crystal.text(limits, processes))
        options = ["-i", "inputX", "-l", "logX", "-o", "./", "-a", "./"]
        _shared._start(record, "eeasisss", folder, arguments=options, kind=programs)
        log = _shared._read(os.path.join(folder, "logX"))
        if not os.path.isfile(os.path.join(folder, "uinp2")):  # the exit status is 0 after its own messages
            last = [line.strip() for line in log.split("\n") if line.strip()][-1:]
            raise ProgramError("eeasisss has no result: %s" % "".join(last), 1, log.split("\n")[-20:])

        def second(number):
            place = os.path.join(folder, "thread%i" % number)
            os.mkdir(place)
            _shared._write(os.path.join(place, "threadno"), "%i\n" % number)
            _shared._start(record, "eeas", place, kind=programs)

        with ThreadPoolExecutor(processes) as pool:
            list(pool.map(second, range(1, processes + 1)))
        shape = (4, len(crystal.atoms), max(crystal.lmax, SMALLEST_L) + 1)
        values = []
        for number in range(1, count + 1):
            path = os.path.join(folder, "ulog%i" % number)
            log += _shared._read(path) if os.path.isfile(path) else ""
            path = os.path.join(folder, "udat%i" % number)
            values.append(np.fromfile(path) if os.path.isfile(path) else np.empty(0))
            if len(values[-1]) != 1 + np.prod(shape) or not np.isfinite(values[-1]).all():
                raise ProgramError("eeas has no result for the energy number %i" % number, 1, log.split("\n")[-20:])
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    return _result(crystal, np.array(values), shape, log, mark, limits, potentials)


def _result(crystal, values, shape, log, mark, limits, potentials):
    incident = crystal.energies[0] + crystal.energies[2] * np.arange(len(values))
    zero = values[:, 0] * RYDBERG_EV
    # both spins, and both once more in the second way of the program
    parts = values[:, 1:].reshape((len(values),) + shape)[..., : crystal.lmax + 1]
    up, down, up_again, down_again = parts.transpose(1, 0, 2, 3)
    down, down_again = [np.concatenate([a[..., :1], b[..., 1:]], -1) for a, b in ((up, down), (up_again, down_again))]
    accuracy = max(abs(_branch(a - b)).max() for a, b in ((up, up_again), (down, down_again)))
    down = up + _branch(down - up)
    l = np.arange(crystal.lmax + 1)
    mean = ((l + 1) * up + l * down) / (2 * l + 1)
    smooth = np.unwrap(2 * mean, axis=0) / 2
    up, down = up + smooth - mean, down + smooth - mean
    size = [limit[0] for limit in limits] if limits else _radii_in(log)
    step = float(np.ptp(at_radii(size, potentials))) * RYDBERG_EV
    program = programs.VERSION + (", " + mark if mark else "")
    atoms, messages = [], []
    for number, atom in enumerate(crystal.atoms):
        name = crystal.name(atom)
        messages += _shared._resonances(name, incident, (up - down)[:, number])
        phases = [part[:, number].copy() for part in (smooth, up, down)]
        atoms.append(_shared.PhaseShifts(name, incident - zero, *phases, mark))
    if step > 0.01:
        messages.append(
            "The potentials of the atoms at the radii (%s) differ by %.2f eV. All spheres should have the same one."
            % (", ".join("%s %.3f" % (atom.name, radius) for atom, radius in zip(atoms, size)), step)
        )
    if accuracy > 0.05:  # up to 0.023 for the elements 1 to 92, and the first way is right there
        messages.append("The two ways of the program to calculate a phase differ by %.3f rad." % accuracy)
    head = (
        "%s, built by phaseshifts.\nThis is not the version of 2006 in ViPErLEED, which gives other numbers.\n"
        % program
    )
    head += "Order of the atoms: %s\n" % order(atoms)
    head += (
        "Radii in Bohr radii: %s\nStep between the potentials of the atoms at the radii: %.1e eV\n"
        "Largest difference of the two ways of the program: %.1e rad\n"
    ) % (
        ", ".join("%s %.4f" % (atom.name, radius) for atom, radius in zip(atoms, size)),
        step,
        accuracy,
    )
    for message in messages:
        head += "WARNING: %s\n" % message
        warnings.warn(message, stacklevel=4)
    return Result(
        atoms,
        incident,
        zero,
        inner_potential(incident, zero),
        np.array(size),
        step,
        accuracy,
        program,
        mark,
        head + "\n" + log,
    )


def order(atoms):
    """Return a text with the number, the element and the name of each block of the results."""
    return ", ".join("%i: %s (%s)" % (k, atom.name.split("_")[0], atom.name) for k, atom in enumerate(atoms, 1))


def _branch(difference):
    """Return a difference of phases, which are only known up to a multiple of pi, between -pi/2 and pi/2."""
    return difference - np.pi * np.round(difference / np.pi)


def _radii_in(log):
    """Return the radii which the program has chosen, from the last table in its log."""
    tables = re.findall(r"(?m)^rmt\(B\)\n((?:[ \d.]+\n)+)", log)
    return [float(word) for word in tables[-1].split()]


def inner_potential(energies, values):
    """
    Return c0 to c3 of max(c0, c1 + c2 / sqrt(E + c3)) next to the values in eV, as ViPErLEED needs them.

    The program looks for these numbers in a random way, and needs ten energies.
    """
    energies, values = np.asarray(energies, float), np.asarray(values, float)
    if len(energies) < 5:
        return float(values.min()), float(values.mean()), 0.0, 1.0
    best = np.inf, None
    for start in np.unique(np.linspace(0, len(energies) - 4, 40).astype(int)):  # the constant part ends here
        floor = values[:start].mean() if start else values.min()
        for shift in np.linspace(0.5, 60, 120):
            x = 1 / np.sqrt(energies + shift)
            slope, offset = np.polyfit(x[start:], values[start:], 1)
            error = np.square(np.maximum(floor, offset + slope * x) - values).sum()
            if error < best[0]:
                best = error, (float(floor), float(offset), float(slope), float(shift))
    return best[1]


def _phaseshifts_file(result):
    """Return the text of the file PHASESHIFTS of ViPErLEED. Behind the numbers the first line has free text."""
    lines = _viper(
        result.v0_params,
        result.atoms[0].energies / (2 * RYDBERG_EV),
        [_Site(atom.name, atom.phases.tolist()) for atom in result.atoms],
    )
    lines[0] = lines[0].replace(" phaseshifts ", " %s, phaseshifts " % result.program)
    lines[0] = " ".join([lines[0].rstrip()] + [atom.name for atom in result.atoms])
    return "\n".join(lines) + "\n"


def write_phases(result, folder, formatting, inputs=()):
    """Write one file ``NAME.phs`` for CLEED, or ``NAME.cur`` for plots, for each type. Return the names."""
    ending = ".cur" if formatting == "curve" else ".phs"
    paths = [os.path.join(folder, atom.name + ending) for atom in result.atoms]
    _shared._check_outputs(inputs, paths)
    texts, place = [], tempfile.mkdtemp(prefix="phaseshifts-")
    try:
        for atom in result.atoms:
            rows = ["RELATIVISTIC PHASE SHIFTS FOR " + atom.name]
            rows.append("%10.4f %9.4f %i %i" % (atom.energies[0], 0, len(atom.energies), atom.phases.shape[1] - 1))
            rows += ["".join(" %.6f" % x for x in np.append(e, row)) for e, row in zip(atom.energies, atom.phases)]
            table, output = [os.path.join(place, atom.name + ending) for ending in (".ph", ".out")]
            _shared._write(table, "\n".join(rows) + "\n")
            Conphas(table, output, formatting=formatting, lmax=atom.phases.shape[1] - 1).calculate()
            texts.append(_shared._read(output).replace("(calculated by", "(%s, by" % result.program, 1))
        _shared._write_all(zip(paths, texts))
    finally:
        shutil.rmtree(place, ignore_errors=True)
    return paths
