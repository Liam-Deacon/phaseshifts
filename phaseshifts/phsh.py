#! /usr/bin/env python3
# -*- coding: utf-8 -*-

# pylint: disable=consider-using-f-string

from __future__ import (
    absolute_import,
    division,
    print_function,
    unicode_literals,
    with_statement,
)

##############################################################################
# Author: Liam Deacon                                                        #
#                                                                            #
# Contact: liam.deacon@diamond.ac.uk                                         #
#                                                                            #
# Copyright: Copyright (C) 2013-2014 Liam Deacon                             #
#                                                                            #
# License: MIT License                                                       #
#                                                                            #
# Permission is hereby granted, free of charge, to any person obtaining a    #
# copy of this software and associated documentation files (the "Software"), #
# to deal in the Software without restriction, including without limitation  #
# the rights to use, copy, modify, merge, publish, distribute, sublicense,   #
# and/or sell copies of the Software, and to permit persons to whom the      #
# Software is furnished to do so, subject to the following conditions:       #
#                                                                            #
# The above copyright notice and this permission notice shall be included in #
# all copies or substantial portions of the Software.                        #
#                                                                            #
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR #
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,   #
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL    #
# THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER #
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING    #
# FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER        #
# DEALINGS IN THE SOFTWARE.                                                  #
#                                                                            #
##############################################################################

__doc__ = """
phsh.py - quickly generate phase shifts

Orchestrates the full phase shift calculation workflow for LEED (Low-Energy Electron Diffraction)
and related surface science applications, following the Barbieri/Van Hove methodology.

This module provides a command-line interface and Python API for generating phase shift files
suitable for input into LEED-IV programs such as SATLEED and CLEED. It automates the process of:

- Atomic charge density calculation (Dirac-Fock/Hartree-Fock)
- Muffin-tin potential generation
- Phase shift calculation (relativistic/non-relativistic)
- Removal of phase discontinuities (pi-jumps)
- Output formatting for LEED analysis

Scientific Context
------------------
Phase shifts are central to electron scattering theory and LEED surface structure analysis. The workflow
implemented here follows the Barbieri/Van Hove package, ensuring that all physical and computational steps
are performed in the correct sequence, with appropriate file formats and conventions.

References
----------
- A. Barbieri and M. A. Van Hove, private communication. The programs and their guide are at
  https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html
- See also: https://phaseshifts.readthedocs.io/en/latest/bvh_package.html

Examples
--------
.. code:: bash

   phsh.py -s *.inp -b *.bul -f CLEED -S phase_dir

"""

# pylint: disable=wrong-import-position
import argparse
import copy
import datetime
import errno
from io import open
import math
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import warnings
from argparse import ArgumentParser, RawDescriptionHelpFormatter

import phaseshifts
import phaseshifts.backends as _backend_registry
import phaseshifts.settings
from phaseshifts import atorb, bvh, conphas, model
from phaseshifts.bvh import ProgramsNotInstalled, phsh_cav, phsh_rel, phsh_wil
from phaseshifts.bvh.run import check_crystal, density_marks, density_warning
from phaseshifts.conphas import HARTREE, Conphas
from phaseshifts.leed import CLEEDInputValidator, Converter, CSearch
from phaseshifts.utils import (
    FileUtils,
    WorkFolder,
    check_different,
    check_writable,
    find_file,
    same_file,
    work_folder,
    write_text,
)

BMTZ_SUFFIX = ".bmtz"
MUFFTIN_SUFFIX = "_mufftin.d"
VIPERLEED_FILE = "PHASESHIFTS"

PROGRAMS_NEEDED = """\
The phase shift programs of A. Barbieri and M. A. Van Hove are not installed. They are not a part of this package.
To read their terms, fetch and compile them, type:
  phaseshifts fetch-bvh"""

# pylint: enable=wrong-import-position


def _require_programs():
    """Return the record of the programs. Raise ProgramsNotInstalled if a calculation is not possible."""
    record = bvh.installed()
    if not record:
        raise ProgramsNotInstalled(PROGRAMS_NEEDED)
    return record


def required_length(nmin, nmax):
    """custom action to check range"""

    class RequiredLength(argparse.Action):
        def __call__(self, parser, args, values, option_string=None):
            if not nmin <= len(values) <= nmax:
                msg = 'argument "{arg}" requires between {nmin} and {nmax} arguments'.format(
                    arg=self.dest, nmin=nmin, nmax=nmax
                )
                raise argparse.ArgumentTypeError(msg)
            setattr(args, self.dest, values)

    return RequiredLength


MAX_ENERGIES = 250  # size of the arrays in phsh_rel
MAX_L = 12  # highest l in the output of phsh_rel, it is 11 for phsh_cav and 8 for phsh_wil


class Wrapper(object):
    """Class for automating the Barbieri/Van Hove phase shift calculation workflow.

    This class provides methods to generate phase shift files from atomic and cluster input data,
    handling all intermediate steps: atomic charge density, muffin-tin potential, phase shift calculation,
    phase-jump removal, and output formatting. The files are for CLEED and similar programs.

    Notes
    -----
    Automating the workflow ensures reproducibility and correct sequencing of physical and computational steps,
    as required for LEED surface structure analysis.

    References
    ----------
    - A. Barbieri and M. A. Van Hove, private communication. The programs and their guide are at
      https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html
    - See also: https://phaseshifts.readthedocs.io/en/latest/bvh_package.html

    """

    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

    @staticmethod
    def _resolve_output_format(kwargs):
        fmt = kwargs.get("format")
        return fmt.lower() if fmt else None

    @staticmethod
    def _resolve_lmax(kwargs, default_lmax=10):
        return kwargs.get("lmax", default_lmax)

    @staticmethod
    def _read_models(inputs, verbose=False):
        """Return the models of the bulk file and of the slab file."""
        models = []
        for input_file, bulk in zip(inputs, (True, False)):
            if CLEEDInputValidator.is_cleed_file(input_file):
                other = {"slab_file": inputs[1]} if bulk else {"bulk_file": inputs[0]}
                models.append(Converter.import_CLEED(input_file, verbose=verbose, bulk=bulk, **other))
            else:
                models.append(model.MTZ_model(model.Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[]))
                models[-1].load_from_file(input_file)
        return models

    @staticmethod
    def _load_models(bulk_file, slab_file, tmp_dir, destination=".", verbose=False, out_format=None):
        """
        Load the two input files, and write the cluster files for those of CLEED.

        All names of the calculation are checked before the first file is written.

        Returns
        -------
        tuple(model.MTZ_model, str, model.MTZ_model, str)
            The model and the name of the cluster file for the bulk and for the slab.
        """
        inputs = [find_file(name) for name in (bulk_file, slab_file)]
        models = Wrapper._read_models(inputs, verbose)
        cluster_files = []
        for input_file, ending in zip(inputs, ("_bulk.i", "_slab.i")):
            name = os.path.join(tmp_dir, os.path.splitext(os.path.basename(input_file))[0] + ending)
            cluster_files.append(name if CLEEDInputValidator.is_cleed_file(input_file) else input_file)

        for mtz_model in models:
            mtz_model.label_types()
        new_files = [name for name, input_file in zip(cluster_files, inputs) if name != input_file]
        outputs = new_files + Wrapper._output_files(cluster_files, models, tmp_dir, destination, out_format)
        Wrapper._check_outputs(inputs + new_files, outputs, Wrapper._density_files(models, tmp_dir))

        for mtz_model, cluster_file in zip(models, cluster_files):
            if cluster_file in new_files:
                mtz_model.gen_input(filename=cluster_file)
            model.check_cluster_file(cluster_file)
        record = _require_programs()  # after all errors of the input files
        for cluster_file in cluster_files:
            check_crystal(record, cluster_file)
        return models[0], cluster_files[0], models[1], cluster_files[1]

    @staticmethod
    def _check_outputs(inputs, outputs, densities=()):
        """
        Raise a ValueError if a file which will be written is an input file, and an OSError if it cannot be written.

        Two names of one file are a ValueError too. A density which is there already is not written.
        """
        for name in outputs + [name for name in densities if not os.path.isfile(name)]:
            check_writable(name)
        check_different(outputs + list(densities), copies=True)
        for input_file in inputs:
            if any(same_file(name, input_file) for name in outputs + list(densities) if name is not input_file):
                raise ValueError(
                    "The calculation would write into the input file '%s'. Use another name for it or another folder "
                    "for the temporary files" % input_file
                )

    @staticmethod
    def _density_files(models, tmp_dir):
        """Return the names of the densities of the atoms."""
        elements = {getattr(atom.element, "symbol", str(atom.element)) for mtz in models for atom in mtz.atoms}
        return [os.path.join(tmp_dir, "at_%s.i" % element) for element in sorted(elements)]

    @staticmethod
    def _output_files(cluster_files, models, tmp_dir, destination, out_format=None):
        """Return the names of all files which a calculation writes after the cluster files and the densities."""
        names = []
        for cluster_file, suffix, ending in zip(cluster_files, ("_bulk.i", "_slab.i"), (BMTZ_SUFFIX, ".mtz")):
            name = os.path.splitext(os.path.basename(cluster_file))[0]
            endings = [suffix, ending, ending + ".bak", MUFFTIN_SUFFIX, "_info.txt"]
            if suffix == "_slab.i":
                endings += ["_phasout.i", "_dataph.d", "_inpdat.txt", "_zph.o"]
            names += [name + ending for ending in endings]
        tags = sorted({atom.tag for atom in models[1].atoms})
        names += [name % tag for tag in tags for name in ("%s.ph", "dataph_%s.d")]
        results = [tag + (".cur" if out_format == "curve" else ".phs") for tag in tags]
        if out_format in ("viper", "viperleed"):
            results.append(VIPERLEED_FILE)
        return [os.path.join(tmp_dir, name) for name in names + results] + [
            os.path.join(destination, name) for name in results
        ]

    @staticmethod
    def _build_atomic_dict(bulk_mtz, slab_mtz, tmp_dir):
        atomic_dict = {}
        bulk_elements = [getattr(atom.element, "symbol", str(atom.element)) for atom in bulk_mtz.atoms]
        slab_elements = [getattr(atom.element, "symbol", str(atom.element)) for atom in slab_mtz.atoms]
        for elem in set(bulk_elements + slab_elements):
            at_file = atorb.find_density(elem, tmp_dir)
            if at_file is None:
                print("\nCalculating atomic charge density for %s..." % elem)
                atomic_dict[elem] = atorb.Atorb.calculate_Q_density(element=elem, output_dir=tmp_dir)
            else:
                atomic_dict[elem] = at_file
        return atomic_dict

    @staticmethod
    def _collect_atomic_files(mtz, atomic_dict):
        return [atomic_dict[getattr(atom.element, "symbol", str(atom.element))] for atom in mtz.unique_atoms]

    @staticmethod
    def _build_atomic_input(mtz, at_files, tmp_dir, model_name, suffix):
        return mtz.gen_atomic(
            input_files=at_files,
            output_file=os.path.join(tmp_dir, model_name + suffix + ".i"),
        )

    @staticmethod
    def _calculate_bulk_mtz(bulk_mtz, bulk_file, bulk_atomic_file, tmp_dir, bulk_model_name, verbose):
        print("\nCalculating bulk muffin-tin potential...")
        if verbose:
            print("\tcluster file: '%s'" % bulk_file)
            print("\tatomic file: '%s'" % bulk_atomic_file)
            print("\tslab calculation: '%s'" % str(False))
            print("\toutput file: '%s'" % os.path.join(tmp_dir, bulk_model_name + BMTZ_SUFFIX))
            print("\tmufftin file: '%s'" % os.path.join(tmp_dir, bulk_model_name + MUFFTIN_SUFFIX))

        bulk_mtz.calculate_MTZ(
            cluster_file=bulk_file,
            atomic_file=bulk_atomic_file,
            slab=False,
            output_file=os.path.join(tmp_dir, bulk_model_name + BMTZ_SUFFIX),
            mufftin_file=os.path.join(tmp_dir, bulk_model_name + MUFFTIN_SUFFIX),
        )
        print("Bulk MTZ = %f" % bulk_mtz.mtz)

    @staticmethod
    def _calculate_slab_mtz(slab_mtz, slab_file, slab_atomic_file, tmp_dir, slab_model_name, bulk_mtz, verbose):
        mufftin_filepath = os.path.join(tmp_dir, slab_model_name + MUFFTIN_SUFFIX)
        print("\nCalculating slab muffin-tin potential...")
        if verbose:
            print("\tcluster file: '%s'" % slab_file)
            print("\tatomic file: '%s'" % slab_atomic_file)
            print("\tslab calculation: %s" % str(True))
            print("\toutput file: '%s'" % os.path.join(tmp_dir, slab_model_name + BMTZ_SUFFIX))
            print("\tmufftin file: '%s'" % os.path.join(tmp_dir, mufftin_filepath))
            print("\tmtz value: %s" % str(bulk_mtz.mtz))

        slab_mtz.calculate_MTZ(
            cluster_file=slab_file,
            output_file=os.path.join(tmp_dir, slab_model_name + ".mtz"),
            atomic_file=slab_atomic_file,
            mufftin_file=mufftin_filepath,
            mtz_string=bulk_mtz.mtz,  # this number also has the missing corrections of the bulk
            slab=True,
        )
        return mufftin_filepath

    @staticmethod
    def _build_lmax_dict(slab_mtz, default_lmax):
        lmax_dict = {}
        for atom in slab_mtz.unique_atoms:  # the phase shifts are those of the slab
            try:
                lmax_dict[atom.tag] = atom.lmax
            except AttributeError:
                print(atom.tag, "default lmax used:", default_lmax)
                lmax_dict[atom.tag] = default_lmax
        return lmax_dict

    @staticmethod
    def _check_energy_range(energy_range):
        """
        Raise a ValueError for a range which phsh_rel cannot calculate.

        It uses -0.5 to 1 eV for a step of zero, it needs energies above zero, and it has space for MAX_ENERGIES
        energies. The energies in the phase files have four decimals in Hartree, so they are equal for a step below
        0.003 eV.
        """
        start, stop, step = [round(float(value), 4) for value in energy_range]  # as in the muffin-tin file
        if not (0 < start <= stop < float("inf") and 0.003 <= step < float("inf")):  # also not true for NaN
            raise ValueError(
                "The energy range {:g} to {:g} eV in steps of {:g} eV is not possible. The start must be at least "
                "0.0001 eV, the step at least 0.003 eV, and the stop must not be below the start".format(*energy_range)
            )
        n_energies = int((stop - start) / step + 0.5) + 1
        if n_energies > MAX_ENERGIES:
            raise ValueError(
                "The energy range {:g} to {:g} eV in steps of {:g} eV has {} energies, "
                "the maximum is {}. Use a larger step or a smaller range".format(
                    start, stop, step, n_energies, MAX_ENERGIES
                )
            )

    @staticmethod
    def _apply_energy_range(mufftin_filepath, energy_range):
        Wrapper._check_energy_range(energy_range)
        try:
            with open(mufftin_filepath, mode="r", encoding="utf-8") as f:
                lines = [line for line in f]

            index = 1
            while index < len(lines):  # each atom type has its own line with the energy range
                ei, de, ef, lsm, vc = [
                    t(s) for t, s in zip((float, float, float, int, float), lines[index].replace("D", "E").split()[:5])
                ]
                ei, ef, de = [t(s) for t, s in zip((float, float, float), energy_range)]
                lines[index] = str("%12.4f%12.4f%12.4f    %3i    %12.4f\n" % (ei, de, ef, lsm, vc)).replace("e", "D")
                n_points = int(lines[index + 1].split()[2])  # potential with five numbers per line
                index += 3 + (n_points + 4) // 5

            write_text(mufftin_filepath, "".join(lines), encoding="utf-8")
            return True
        except Exception:
            sys.stderr.write(
                "Unable to change phase shift energy range - using Barbieri/Van Hove "
                "default of 20-300eV in 5eV steps\n"
            )
            sys.stderr.flush()
            return False

    @staticmethod
    def _remove_pi_jumps(phasout_files, phaseshifts, out_format, lmax_dict):
        phsh_files = []
        for i, phaseshift in enumerate(phaseshifts):
            filename = os.path.splitext(phasout_files[i])[0]
            if out_format == "curve":
                filename += ".cur"
            else:
                filename += ".phs"
            phsh_files.append(filename)
            print("\nRemoving jumps of pi in '%s':\n" % os.path.basename(filename))
            phsh = Conphas(
                input_files=[phasout_files[i]],
                output_file=filename,
                formatting=out_format,
                lmax=lmax_dict[phaseshift],
            )
            phsh.calculate()
        if out_format in ("viper", "viperleed"):
            phsh_files.append(os.path.join(os.path.dirname(phsh_files[0]), VIPERLEED_FILE))
            print("\n%s has the atom types in this order: %s" % (VIPERLEED_FILE, ", ".join(phaseshifts)))
            print("ViPErLEED expects the order of the elements in the file POSCAR.")
            lmax = max(lmax_dict[phaseshift] for phaseshift in phaseshifts)
            Conphas(phasout_files, phsh_files[-1], formatting=out_format, lmax=lmax).calculate()
        return phsh_files

    @staticmethod
    def _split_williams_phasout(phasout_filepath, phasout_files):
        """
        Write the output of phsh_wil to one file for each atom type, in the format of phsh_cav.

        phsh_wil writes the energy in Hartree in its own line and then the phases for each atom type.
        """
        with open(phasout_filepath) as f:
            title, *lines = f.read().splitlines()
        mark = "".join(" " + remark for remark in conphas._remarks(title))
        energies = []
        phases = []
        for line in lines:
            numbers = [float(line[i : i + 7]) for i in range(0, len(line.rstrip()), 7)]
            if len(numbers) == 1:
                energies.append(numbers[0] * HARTREE)
                phases.append([])
            else:
                phases[-1].extend(numbers)
        n_phases = len(phases[0]) // len(phasout_files)
        for i, filename in enumerate(phasout_files):
            with open(filename, "w") as f:
                f.write("NON-RELATIVISTIC PHASE SHIFTS%s\n" % mark)
                f.write("%10.4f%9.4f%5i%5i\n" % (energies[0], energies[1] - energies[0], len(energies), n_phases))
                for energy, row in zip(energies, phases):
                    numbers = [energy] + row[i * n_phases : (i + 1) * n_phases]
                    f.write("".join(" %.4f" % number for number in numbers) + "\n")

    @staticmethod
    def _check_phasout(phasout_filepath, mufftin_filepath):
        """The programs leave an empty phase file if they cannot use the muffin-tin file."""
        if os.path.getsize(phasout_filepath) == 0:
            raise RuntimeError("No phase shifts were calculated for the muffin-tin file '%s'" % mufftin_filepath)

    @staticmethod
    def _generate_phase_shifts(
        slab_mtz,
        mufftin_filepath,
        phasout_filepath,
        dataph_filepath,
        filepath,
        out_format,
        phasout_files,
        phaseshifts,
        lmax_dict,
        kwargs,
    ):
        phsh_files = []
        try:
            if slab_mtz.nform == 0 or str(slab_mtz.nform).lower().startswith("cav"):
                phsh_cav(mufftin_filepath, phasout_filepath, dataph_filepath, filepath + "_zph.o")
                Wrapper._check_phasout(phasout_filepath, mufftin_filepath)
                phasout_files = Conphas.split_phasout(filename=phasout_filepath, output_filenames=phasout_files)
                phsh_files.extend(Wrapper._remove_pi_jumps(phasout_files, phaseshifts, out_format, lmax_dict))

            if slab_mtz.nform == 1 or str(slab_mtz.nform).lower().startswith("wil"):
                phsh_wil(mufftin_filepath, phasout_filepath, dataph_filepath, filepath + "_zph.o")
                Wrapper._check_phasout(phasout_filepath, mufftin_filepath)
                Wrapper._split_williams_phasout(phasout_filepath, phasout_files)
                phsh_files.extend(Wrapper._remove_pi_jumps(phasout_files, phaseshifts, out_format, lmax_dict))

            if slab_mtz.nform == 2 or str(slab_mtz.nform).lower().startswith("rel"):
                if "range" in kwargs:
                    Wrapper._apply_energy_range(mufftin_filepath, kwargs["range"])

                phsh_rel(mufftin_filepath, phasout_filepath, dataph_filepath, filepath + "_inpdat.txt")
                model.MTZ_model.give_warnings(filepath + "_inpdat.txt")
                Wrapper._check_phasout(phasout_filepath, mufftin_filepath)
                phasout_files = Conphas.split_phasout(filename=phasout_filepath, output_filenames=phasout_files)
                phsh_files.extend(Wrapper._remove_pi_jumps(phasout_files, phaseshifts, out_format, lmax_dict))

        except AttributeError:
            raise AttributeError("MTZ_model has no NFORM (0-2) specified!")

        return phsh_files

    @staticmethod
    def _resolve_copy_destination(out_format, kwargs):
        destination = "."
        if "store" in kwargs and out_format != "cleed":
            destination = kwargs["store"]
        elif "CLEED_PHASE" in os.environ and out_format == "cleed":
            destination = "$CLEED_PHASE"
        destination = os.path.abspath(os.path.expanduser(os.path.expandvars(destination)))
        # as in FileUtils.copy_files
        return os.path.dirname(destination) if os.path.isfile(destination) else destination

    @staticmethod
    def _copy_output_files(phsh_files, out_format, kwargs):
        dst = Wrapper._resolve_copy_destination(out_format, kwargs)
        if Wrapper._copy_files(phsh_files, dst, verbose=True):  # also keeps the folder with the files
            raise _backend_registry.BackendError("The phase shifts could not be copied to '%s'" % dst)
        return dst

    @staticmethod
    def autogen_from_input(bulk_file, slab_file, tmp_dir=None, model_name=None, **kwargs):
        """
        Generate phase shifts from slab/cluster and bulk input files, following the Barbieri/Van Hove workflow.

        This method automates the full sequence described in:

        - A. Barbieri and M. A. Van Hove, private communication. The programs and their guide are at
          https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html
        - See also: https://phaseshifts.readthedocs.io/en/latest/bvh_package.html

        Steps:

        1. Atomic charge density calculation (Dirac-Fock/Hartree-Fock)
        2. Muffin-tin potential generation
        3. Phase shift calculation (relativistic/non-relativistic)
        4. Removal of phase discontinuities (pi-jumps)
        5. Output formatting for LEED analysis

        Parameters
        ----------
        bulk_file : str
            Path to the bulk MTZ or CLEED input file.
        slab_file : str
            Path to the slab/cluster MTZ or CLEED input file.
        tmp_dir : str, optional
            Folder for the intermediate files. They stay there, and densities ``at_*.i`` in it are used again. Two
            runs cannot use it at the same time. Without it each run has a new folder, which is deleted at the end.
        model_name : str, optional
            Name of the model.
        store : bool or str, optional
            Whether to keep generated files and where to store them.
        format : str, optional
            Output format for phase shift files ('cleed', 'curve', etc.).
        range : tuple(float, float, float), optional
            Energy range for phase shift calculation (start, stop, step in eV).

        Returns
        -------
        output_files : list of str
            List of generated phase shift output filenames, in the folder `tmp_dir`. Without this folder they are the
            names of the copies.

        Notes
        -----
        This workflow implements the full Barbieri/Van Hove methodology for LEED phase shift generation,
        ensuring all physical and computational steps are performed in the correct order. For further details,
        see the references above and the page https://phaseshifts.readthedocs.io/en/latest/bvh_package.html

        """
        _ = model_name
        with work_folder(tmp_dir) as folder:
            phsh_files, destination = Wrapper._calculate(bulk_file, slab_file, folder, **kwargs)
        return phsh_files if tmp_dir else [os.path.join(destination, os.path.basename(name)) for name in phsh_files]

    @staticmethod
    def _calculate(bulk_file, slab_file, tmp_dir, **kwargs):
        """Do the work of autogen_from_input. Return the names of the files and the folder of their copies."""
        verbose = kwargs.get("verbose", False)
        out_format = Wrapper._resolve_output_format(kwargs)
        lmax = Wrapper._resolve_lmax(kwargs)
        bulk_mtz, bulk_file, slab_mtz, slab_file = Wrapper._load_models(
            bulk_file, slab_file, tmp_dir, Wrapper._resolve_copy_destination(out_format, kwargs), verbose, out_format
        )

        atomic_dict = Wrapper._build_atomic_dict(bulk_mtz, slab_mtz, tmp_dir)
        bulk_at_files = Wrapper._collect_atomic_files(bulk_mtz, atomic_dict)
        slab_at_files = Wrapper._collect_atomic_files(slab_mtz, atomic_dict)

        bulk_model_name = os.path.basename(os.path.splitext(bulk_file)[0])
        slab_model_name = os.path.basename(os.path.splitext(slab_file)[0])
        bulk_atomic_file = Wrapper._build_atomic_input(bulk_mtz, bulk_at_files, tmp_dir, bulk_model_name, "_bulk")
        slab_atomic_file = Wrapper._build_atomic_input(slab_mtz, slab_at_files, tmp_dir, slab_model_name, "_slab")

        if verbose:
            print("\nModel")
            print("bulk atoms: %s" % [s for s in bulk_mtz.atoms])
            print("slab atoms: %s" % [s for s in slab_mtz.atoms])

        Wrapper._calculate_bulk_mtz(bulk_mtz, bulk_file, bulk_atomic_file, tmp_dir, bulk_model_name, verbose)
        mufftin_filepath = Wrapper._calculate_slab_mtz(
            slab_mtz, slab_file, slab_atomic_file, tmp_dir, slab_model_name, bulk_mtz, verbose
        )

        print("\nGenerating phase shifts from '%s'..." % os.path.basename(mufftin_filepath))
        filepath = os.path.join(tmp_dir, slab_model_name)
        phasout_filepath = filepath + "_phasout.i"
        dataph_filepath = filepath + "_dataph.d"
        phaseshifts = [atom.tag for atom in slab_mtz.unique_atoms]
        phasout_files = [os.path.join(tmp_dir, atom.tag + ".ph") for atom in slab_mtz.unique_atoms]

        lmax_dict = Wrapper._build_lmax_dict(slab_mtz, lmax)
        phsh_files = Wrapper._generate_phase_shifts(
            slab_mtz,
            mufftin_filepath,
            phasout_filepath,
            dataph_filepath,
            filepath,
            out_format,
            phasout_files,
            phaseshifts,
            lmax_dict,
            kwargs,
        )

        return phsh_files, Wrapper._copy_output_files(phsh_files, out_format, kwargs)

    @staticmethod
    def _copy_files(files, dst, verbose=False):
        """Copy list of files into destination directory. Return the files which could not be copied."""
        return FileUtils.copy_files(files, dst, verbose=verbose)


class CLIError(Exception):
    """Generic exception to raise and log different fatal errors."""

    def __init__(self, msg):
        super(CLIError).__init__(type(self))
        self.msg = "E: %s" % msg

    def __str__(self):
        return self.msg

    def __unicode__(self):
        return self.msg


def _phase_shift_range(energy_range, optical_potential, default):
    """
    Return the energies of the phase shifts for the energies of a LEED calculation in a structured input.

    CLEED looks for the phases at the energy E - Vr, where Vr is the real part of the optical potential. Its input
    routines change a positive Vr to a negative one, so the energy is always higher by the absolute value. cleedpy uses
    8 eV if the file has no optical potential.

    The phase files have the energies in Hartree with four decimals, which moves them by up to 0.0014 eV. So both ends
    are compared as they are written, with 27.21 eV in this package and 27.2114 eV in CLEED for one Hartree. The range
    starts at the first energy of the file if possible, or else one step before it. If this needs too many energies, it
    starts at the last energy which is not written as a number above the lowest one of CLEED. There are at least two
    energies, because CLEED interpolates.
    """
    start, stop, step = [
        float(energy_range.get(name, value)) for name, value in zip(("initial", "final", "step"), default)
    ]
    step = round(step, 4)  # as in the muffin-tin file
    if not (0 < step < float("inf") and 0 < start <= stop < float("inf")):
        return [start, stop, step]

    shift = abs((optical_potential or [8.0])[0])
    lowest, highest = (start + shift) / 27.2114, (stop + shift) / HARTREE
    # whole numbers of 0.0001 eV, because the muffin-tin file has four decimals. They are the last start which is not
    # written as a number above the lowest energy, and the first end which is not written as a number below the highest
    start_limit = math.ceil((lowest + 1e-4) * HARTREE * 1e4)
    while round(start_limit / 1e4 / HARTREE, 4) > lowest:
        start_limit -= 1
    stop_limit = math.floor((highest - 1e-4) * HARTREE * 1e4)
    while round(stop_limit / 1e4 / HARTREE, 4) < highest:
        stop_limit += 1
    for first in [int(round(energy * 1e4)) for energy in (start, start - step, start_limit / 1e4)]:
        steps = max(1, -((first - stop_limit) // int(round(step * 1e4))))
        if 0 < first <= start_limit and steps < MAX_ENERGIES:
            return [first / 1e4, first / 1e4 + step * steps, step]
    return [start, start + step * (max(1, math.ceil((stop + shift - start) / step)) + 1), step]  # too many energies


class _InputFiles(object):
    """
    The original content of the input files, which no calculation may destroy.

    The names of the outputs are checked before a calculation. This is for names which that check does not know.
    """

    def __init__(self):
        self.contents = {}
        self.folder = None  # the WorkFolder of the run

    def add(self, *names):
        """Read the files. The calculation gives the error for a name without a file."""
        for name in filter(None, names):
            try:
                path = os.path.abspath(find_file(name))
                with open(path, "rb") as handle:
                    self.contents.setdefault(path, handle.read())
            except (IOError, OSError):
                continue

    @staticmethod
    def _save(path, content):
        """Write the content into a new file and return its name. A file which exists is never changed."""
        for name in [path] + ["%s.original%s" % (path, number or "") for number in range(100)]:
            try:
                number = os.open(name, os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0), 0o600)
            except (IOError, OSError) as err:
                if err.errno == errno.EEXIST:
                    continue
                break  # for example no permission to write in this folder, or the name is too long
            with os.fdopen(number, "wb") as handle:
                handle.write(content)
            return name
        number, name = tempfile.mkstemp(prefix="phsh_original_")
        with os.fdopen(number, "wb") as handle:
            handle.write(content)
        return name

    def save_changed(self):
        """
        Save the original content of each changed file, and return a list with an error for each.

        The changed file stays as it is, because the user can have edited it during the calculation.
        """
        errors = []
        for path, content in self.contents.items():
            try:
                with open(path, "rb") as handle:
                    if handle.read() == content:
                        continue
            except (IOError, OSError):
                pass  # it was deleted
            try:
                result = "Its original content is in '%s'" % self._save(path, content)
            except (IOError, OSError) as err:
                result = "Its original content could not be saved (%s)" % err
            errors.append(
                "The input file '%s' changed during the calculation. %s. If you did not edit it, use another name for "
                "it or another folder for the temporary files" % (path, result)
            )
        return errors


def _generate_atomic_orbitals(bulk_file, slab_file, tmp_dir=None, verbose=False):
    """Generate atomic charge density files for elements in bulk and slab inputs."""
    if not bulk_file or not slab_file:
        raise CLIError("--atorbs-only requires both bulk and slab inputs.")

    bulk_file, slab_file = find_file(bulk_file), find_file(slab_file)

    tmp_dir = tmp_dir or tempfile.mkdtemp(prefix="phsh_")
    os.makedirs(tmp_dir, exist_ok=True)

    bulk_mtz, slab_mtz = Wrapper._read_models([bulk_file, slab_file], verbose)

    Wrapper._check_outputs([bulk_file, slab_file], [], Wrapper._density_files([bulk_mtz, slab_mtz], tmp_dir))
    elements = [getattr(atom.element, "symbol", str(atom.element)) for atom in bulk_mtz.atoms + slab_mtz.atoms]

    atomic_dict = {}
    missing = [elem for elem in sorted(set(elements)) if atorb.find_density(elem, tmp_dir) is None]
    if missing and not bvh.installed():
        names = [atorb.Atorb._input_file(elem, ["", tmp_dir]) for elem in missing]
        raise ProgramsNotInstalled(
            "The input files for the atoms are ready: {}. The densities are not calculated.\n{}".format(
                ", ".join(filter(None, names)), PROGRAMS_NEEDED
            )
        )
    for elem in sorted(set(elements)):
        at_file = atorb.find_density(elem, tmp_dir)
        if at_file is None:
            if verbose:
                sys.stdout.write("\nCalculating atomic charge density for %s...\n" % elem)
            atomic_dict[elem] = atorb.Atorb.calculate_Q_density(element=elem, output_dir=tmp_dir)
        else:
            atomic_dict[elem] = at_file
            with open(at_file, encoding="latin-1") as handle:
                form, title = handle.readline(), handle.readline()
            for mark in density_marks(title if form.startswith("RELA") else None):
                warnings.warn(density_warning(mark, elem, at_file), stacklevel=2)

    return atomic_dict


def _is_slab(path):
    """Say if this is a slab file (-i in version 0.1.8). A structured input always has the key unit_cell."""
    if os.path.splitext(path)[1].lower() not in (".inp", ".pmin", ".i"):
        return False
    try:
        with open(path, encoding="utf-8", errors="replace") as handle:
            return "unit_cell" not in handle.read()
    except OSError:
        return True  # the message about the missing file is the same for both


def main(argv=None):
    """Run the command-line interface for phase shift generation.

    Parses user arguments, sets up the workflow, and executes the full Barbieri/Van Hove phase shift
    calculation sequence. Supports options for input files, output formatting, energy range, and
    intermediate file management.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: sys.argv).

    Returns
    -------
    int
        Exit code (0 for success).

    Notes
    -----
    This CLI enables reproducible, automated phase shift generation for LEED analysis, following
    best practices in surface science computation.

    References
    ----------
    - A. Barbieri and M. A. Van Hove, private communication. The programs and their guide are at
      https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html
    - See also: https://phaseshifts.readthedocs.io/en/latest/bvh_package.html

    """
    inputs, result = _InputFiles(), 1
    try:
        result = _run(argv, inputs)
    finally:  # also after an exception, which goes on then
        errors = inputs.save_changed()
        for error in errors:
            sys.stderr.write("{}: '{}'\n".format(os.path.basename(sys.argv[0]), error))
        if inputs.folder is not None:
            inputs.folder.close(failed=bool(result or errors))
    return 2 if errors else result


def _run(argv, inputs):
    """Do the work of main(). It adds the input files to `inputs` before the first file is written."""
    if argv is None:
        argv = sys.argv
    else:
        sys.argv.extend(argv)

    # display help if no arguments
    if len(argv) == 1:
        argv.append("--help")

    program_name = os.path.basename(sys.argv[0])
    program_version = "v%s" % phaseshifts.__version__
    program_version_message = "%%(prog)s %s" % program_version
    indent = len(program_name) * " "
    # Use this module's docstring or a static string for shortdesc
    program_shortdesc = (
        (__doc__ or "phsh.py - quickly generate phase shifts").split("\n")[1]
        if (__doc__ and len((__doc__ or "").split("\n")) > 1)
        else "phsh.py - quickly generate phase shifts"
    )
    program_license = """%s

      Created by Liam Deacon. Copyright 2013-%s Liam Deacon.
      Licensed under the MIT license (see LICENSE file for details)

      The calculations use the programs of A. Barbieri and M. A. Van Hove.
      They are not a part of this package. To install them, type:
        phaseshifts fetch-bvh

      Please send your feedback, including bug notifications
      and fixes, to: %s

    usage:-
    """ % (
        program_shortdesc,
        datetime.date.today().year,
        phaseshifts.__contact__,
    )

    try:
        # Setup argument parser
        parser = ArgumentParser(
            prog=program_name, description=program_license, formatter_class=RawDescriptionHelpFormatter
        )
        parser.add_argument(
            "-b",
            "--bulk",
            dest="bulk",
            metavar="<bulk_file>",
            help="path to MTZ bulk or CLEED *.bul input file",
        )
        parser.add_argument(
            "-i",
            "--input",
            dest="input",
            metavar="<input.json|input.yml>",
            help="structured input (cleedpy-style) describing bulk and slab in JSON or YAML",
        )
        parser.add_argument(
            "-s",
            "--slab",
            dest="slab",
            metavar="<slab_file>",
            help="path to MTZ slab or CLEED *.inp input file (required unless --input is used)",
            required=False,
        )
        parser.add_argument(
            "-t",
            "--tmpdir",
            dest="tmpdir",
            metavar="<temp_dir>",
            help=(
                "folder for the intermediate files. They stay there, and densities (at_*.i) in it are used again. "
                "[default: a new folder for each run, which is deleted at the end]"
            ),
        )
        parser.add_argument(
            "-l",
            "--lmax",
            dest="lmax",
            metavar="<lmax>",
            type=int,
            help="Maximum angular momentum quantum number [default: 10, or the one of the --input file]",
        )
        parser.add_argument(
            "-f",
            "--format",
            dest="format",
            metavar="<format>",
            help=(
                "Use specific phase shift format i.e. 'cleed', 'curve', 'viper', or 'viperleed' "
                "[default: CLEED, but viperleed for the backend eeasisss]"
            ),
        )
        parser.add_argument(
            "--backend",
            dest="backend",
            metavar="<backend>",
            default="bvh",
            help=(
                "Phase shift backend to use: 'bvh' (default), the programs of Barbieri and Van Hove, or 'eeasisss'. "
                "EEASiSSS has two versions, see --backend-mode. 'viperleed' is 'eeasisss' with this mode."
            ),
        )
        parser.add_argument(
            "--backend-params",
            dest="backend_params",
            metavar="<parameters>",
            help="Parameters file of the backend. For viperleed this is the ViPErLEED file PARAMETERS, and for "
            "EEASiSSS of 2021 its input file inputX, which also has the crystal, the energies and lmax.",
        )
        parser.add_argument(
            "--backend-mode",
            dest="backend_mode",
            choices=("auto", "native", "viperleed"),
            help="Version of EEASiSSS: 'native' is the one of 2021 (see 'phaseshifts fetch-eeasisss'), 'viperleed' the "
            "one of 2006 through an installed ViPErLEED, and 'auto' is ViPErLEED if it is installed and there is a "
            "slab file, otherwise 'native'. The two versions give different numbers. [default: auto]",
        )
        parser.add_argument(
            "--backend-workdir",
            dest="backend_workdir",
            metavar="<dir>",
            help="Backend working directory (eeasisss/viperleed uses it for the files of ViPErLEED).",
        )
        parser.add_argument(
            "-r",
            "--range",
            dest="range",
            nargs="+",
            action=required_length(2, 3),
            type=float,
            metavar="<energy>",
            default=(20.0, 600.0, 5.0),
            help="Energy range in eV with the format: "
            "'<start> <stop> [<step>]'. The <step> "
            "value is optional. Valid for relativistic "
            "calculations only. CLEED needs at least two energies, "
            "because it interpolates between them. [default: %(default)s]",
        )
        parser.add_argument(
            "-g",
            "--generate-only",
            dest="generate",
            action="store_true",
            default=False,
            help="Exit after generating "
            "phaseshifts; do not launch subprocess using "
            "PHASESHIFTS_LEED environment variable. "
            "[default: %(default)s]",
        )
        parser.add_argument(
            "-a",
            "--atorbs-only",
            dest="atorbs_only",
            action="store_true",
            default=False,
            help="Only generate atomic orbitals of elements "
            "found in the input files using Eric Shirley's "
            "hartfock routine, then exit. "
            "[default: %(default)s]",
        )
        parser.add_argument(
            "-p",
            "--package",
            dest="package",
            metavar="<package>",
            default="VHT",
            help="Selects package to use for phase shift "
            "calculations. Choices are 'VHT' (van Hove-Tong) "
            "or 'Rundgren' (EEASiSSS). [default: %(default)s]",
        )
        parser.add_argument(
            "-S",
            "--store",
            dest="store",
            metavar="<subdir>",
            default=False,
            help="Folder for the phase shift files, for all formats except 'cleed'. The intermediate files are in the "
            "folder of --tmpdir. [default: the current folder]",
        )
        parser.add_argument(
            "-v",
            "--verbose",
            dest="verbose",
            action="count",
            help="Set verbosity level. [default: %(default)s]",
        )
        parser.add_argument("-V", "--version", action="version", version=program_version_message)

        # Process arguments
        args, unknown = parser.parse_known_args()
        if args.input and not args.slab and _is_slab(args.input):
            sys.stderr.write("phsh: -i was the option for the slab file in version 0.1.8, use -s now\n")
            args.input, args.slab = None, args.input
        inputs.add(args.input, args.bulk, args.slab, args.backend_params)

        verbose = 0
        try:
            verbose = args.verbose
        except AttributeError:
            pass

        if verbose and len(unknown) > 0:
            for arg in unknown:
                sys.stderr.write("phsh - warning: Unknown option '%s'\n" % arg)
            sys.stderr.flush()

        chosen_format, args.format = args.format, args.format or "CLEED"
        default_backend = parser.get_default("backend")
        backend_name = str(getattr(args, "backend", None) or default_backend).lower()
        package_name = str(getattr(args, "package", "") or "").lower()
        if package_name and backend_name == str(default_backend).lower():
            if package_name in ("vht", "bvh", "van hove", "barbieri"):
                backend_name = "bvh"
            elif package_name in ("rundgren", "eeasisss"):
                backend_name = "eeasisss"

        if args.store is False:
            args.store = "."

        def check_structured_input(cluster_files, models):
            """
            Raise a ValueError if a later file has the name of the structured input.

            The names have the tags which the calculation reads from the cluster files. These are not always the tags
            of the models. An atom 'Ni top' has the tag 'Ni' after it is read.
            """
            folder = tempfile.mkdtemp()
            models_read = []
            try:
                name = os.path.join(folder, "cluster.i")
                for mtz_model, bulk in zip(copy.deepcopy(models), (True, False)):
                    mtz_model.gen_input(filename=name, bulk=bulk)
                    mtz_model = model.MTZ_model(model.Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
                    mtz_model.load_from_file(name)
                    mtz_model.label_types()
                    models_read.append(mtz_model)
            finally:
                shutil.rmtree(folder)
            # not the folder of the cluster files, a system name can have a folder ("sub/ni")
            outputs = []
            if not args.atorbs_only:
                destination = Wrapper._resolve_copy_destination(args.format.lower(), {"store": args.store})
                outputs = Wrapper._output_files(
                    cluster_files, models_read, args.tmpdir, destination, args.format.lower()
                )
            Wrapper._check_outputs([args.input], outputs, Wrapper._density_files(models_read, args.tmpdir))

        if backend_name not in ("eeasisss", "viperleed"):  # they make their own folder
            args.tmpdir = inputs.folder = WorkFolder(args.tmpdir)

        # Structured input support: auto-generate bulk and slab inputs from geometry
        if getattr(args, "input", None):
            if args.bulk or args.slab:
                sys.stderr.write("phsh: --input provided; ignoring --bulk/--slab arguments\n")
                sys.stderr.flush()
            try:
                bulk_file, slab_file, metadata = Converter.cleedpy_to_inputs(
                    args.input, tmp_dir=args.tmpdir, check=check_structured_input
                )
            except ImportError as exc:
                raise CLIError(str(exc))
            args.bulk = bulk_file
            args.slab = slab_file
            if metadata.get("maximum_angular_momentum") and args.lmax is None:
                args.lmax = int(metadata["maximum_angular_momentum"])
            if metadata.get("energy_range") and args.range == parser.get_default("range"):
                args.range = _phase_shift_range(metadata["energy_range"], metadata.get("optical_potential"), args.range)
                print("Energy range from '{}': {} eV".format(args.input, args.range))

        # the input file of EEASiSSS of 2021 has the crystal, so there is no slab file
        needs_slab = backend_name == "bvh" or args.atorbs_only or not args.backend_params
        if not args.input and args.slab is None and needs_slab:
            raise CLIError("slab input is required unless using --input.")

        if args.lmax is None:
            args.lmax = 10
        if args.lmax < 1 or args.lmax > 18:
            raise ValueError("lmax is not between 1 and 18")

        if len(args.range) < 3:  # add default step to list
            args.range = list(args.range) + [5]

    except KeyboardInterrupt:
        # handle keyboard interrupt
        return 0
    except Exception as err:
        sys.stderr.write("{}: '{}'\n".format(program_name, err))
        sys.stderr.write("{} for help use --help\n".format(indent))
        return 2

    def _fatal(err):
        # these texts end with a command to copy
        if (
            isinstance(err, ProgramsNotInstalled)
            or "\n  phaseshifts fetch-" in str(err)
            or "\n  pip install" in str(err)
        ):
            sys.stderr.write("{}: {}\n".format(program_name, err))
            return 2
        sys.stderr.write("{}: '{}'\n".format(program_name, err))
        sys.stderr.write("{} for help use --help\n".format(indent))
        return 2

    try:
        backend = _backend_registry.get_backend(backend_name)
    except _backend_registry.BackendError as err:
        return _fatal(err)

    backend_name = getattr(backend, "name", backend_name)
    if args.backend_mode:
        if not hasattr(backend, "mode"):
            return _fatal(CLIError("--backend-mode is only for the backend eeasisss."))
        backend.mode = args.backend_mode

    if backend_name == "bvh":
        if args.lmax > MAX_L:
            return _fatal(ValueError("lmax is not between 1 and {}, the highest l of this backend".format(MAX_L)))
        try:
            Wrapper._check_energy_range(args.range)
        except ValueError as err:
            return _fatal(err)

    if backend_name in ("eeasisss", "viperleed"):
        args.format = chosen_format or "viperleed"
    if backend_name in ("eeasisss", "viperleed") and getattr(args, "input", None):
        return _fatal(CLIError("--input is not supported with the eeasisss backend."))

    if (
        args.bulk is None
        and not args.input
        and backend_name
        not in (
            "eeasisss",
            "viperleed",
        )
    ):
        args.bulk = str(os.path.splitext(args.slab)[0] + ".bul")
        inputs.add(args.bulk)

    if args.atorbs_only:
        try:
            atomic_dict = _generate_atomic_orbitals(args.bulk, args.slab, tmp_dir=args.tmpdir, verbose=verbose)
        except Exception as err:  # pylint: disable=broad-exception-caught
            return _fatal(err)
        if inputs.folder is not None and inputs.folder.private:  # the densities are the result, so they stay
            inputs.folder.private = False
            print("The densities are in the folder '%s'" % inputs.folder)
        if verbose:
            sys.stdout.write("\nGenerated atomic orbitals:\n")
            for at_file in sorted(atomic_dict.values()):
                sys.stdout.write("\t{}\n".format(at_file))
        return 0

    # create phase shifts (warning: black magic within - needs testing)
    if verbose:
        sys.stdout.write("Phase shift auto-generation parameters\n")
        sys.stdout.write("\tbulk input file: {}\n".format(args.bulk))
        sys.stdout.write("\tslab input file: {}\n".format(args.slab))
        sys.stdout.write("\tformat: {}\n".format(args.format))
        sys.stdout.write("\tbackend: {}\n".format(args.backend))
        sys.stdout.write("\tlmax: {}\n".format(args.lmax))
        sys.stdout.write("\trange: {} eV\n".format(args.range))

    backend_workdir = args.backend_workdir or args.tmpdir or args.store
    output_file = None
    if backend_name in ("eeasisss", "viperleed"):  # in the folder of --store, otherwise in the working directory
        folder = args.store
        if args.format.lower() == "cleed":  # these files have their own folder, as with the other programs
            folder = Wrapper._resolve_copy_destination("cleed", {})
        output_file = "PHASESHIFTS" if folder == "." else os.path.abspath(os.path.join(folder, "PHASESHIFTS"))

    try:
        phsh_files = backend.autogen_from_input(
            args.bulk,
            args.slab,
            tmp_dir=args.tmpdir,
            lmax=int(args.lmax),
            format=args.format,
            store=args.store,
            range=args.range,
            verbose=verbose,
            backend_params=args.backend_params,
            backend_workdir=backend_workdir,
            output_file=output_file,
        )
    except (_backend_registry.BackendError, ProgramsNotInstalled, OSError) as err:
        return _fatal(err)

    # chain loop commands to next program
    if "PHASESHIFTS_LEED" in os.environ and not args.generate:
        # copy files into subdirectory
        last_iteration = CSearch(os.path.splitext(args.slab)[0]).getIteration(-1) if args.slab else None
        if last_iteration is not None:
            it = str(last_iteration).split("par:", 1)[0].replace(" ", "").replace("#", "").rjust(3, "0")
            slab_name = os.path.splitext(os.path.basename(args.slab))[0]
            parent = os.path.dirname(args.slab)
            name, ext = os.path.splitext(os.path.basename(args.slab))
            dest = os.path.join(parent, "phsh_" + slab_name, name + "_" + it + ext)
            Wrapper._copy_files(phsh_files, dest, verbose)

        # create subprocess
        leed_cmd = [os.environ.get("PHASESHIFTS_LEED") or "cleed"]
        # check if using native Windows Python with cygwin
        if platform.system() == "Windows" and leed_cmd[0].startswith("/cygdrive"):
            leed_cmd[0] = '"%s"' % (leed_cmd[0].split("/")[2] + ":" + os.path.sep.join(leed_cmd[0].split("/")[3:]))

        leed_cmd.extend(argv)

        if verbose:
            print("phsh - starting subprocess: '{}'...".format(" ".join(leed_cmd)))

        # execute subprocess
        subprocess.check_call(leed_cmd)


if __name__ == "__main__":
    if phaseshifts.settings.DEBUG:
        sys.argv.append("-v")

    if phaseshifts.settings.TESTRUN:
        import doctest

        doctest.testmod()

    if phaseshifts.settings.PROFILE:
        import cProfile
        import pstats

        profile_filename = "wrapper_profile.txt"
        cProfile.run("main()", profile_filename)
        statsfile = open("profile_stats.txt", "wb")
        p = pstats.Stats(profile_filename, stream=statsfile)
        stats = p.strip_dirs().sort_stats("cumulative")
        stats.print_stats()
        statsfile.close()
        sys.exit(0)

    sys.exit(main())
