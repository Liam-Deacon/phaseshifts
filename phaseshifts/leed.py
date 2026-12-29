#!/usr/bin/env python

##############################################################################
# Author: Liam Deacon                                                        #
#                                                                            #
# Contact: liam.deacon@diamond.ac.uk                                         #
#                                                                            #
# Copyright: Copyright (C) 2014 Liam Deacon                                  #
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
"""
Provides CLEED validator and Converter classes.

The CLEEDInputValidator() class provides a method for checking
the input files for errors, whereas the Converter.import_CLEED()
method allows importing CLEED input files as a MTZ_model class

"""

import contextlib
import json
import os
import sys
import math
import tempfile
import re
import warnings

from phaseshifts import model
from phaseshifts._compat import warn_renamed
from phaseshifts.elements import ELEMENTS
from phaseshifts.utils import find_file, same_file

try:  # optional validation
    import jsonschema  # type: ignore
except ImportError:
    jsonschema = None


class CLEEDInputValidator:
    """Checks of input files for CLEED."""

    @staticmethod
    def is_cleed_file(filename):
        """
        Decide from the name if a file is an input file of CLEED.

        There is a message for other endings, but not for '.i'.

        Parameters
        ----------
        filename : str
            The path of the file. Wildcards and variables are possible, the first file counts.

        Returns
        -------
        bool
            True if the file exists and its name ends in .bul, .bmin, .bsr, .inp, .pmin or .par. A search of CLEED
            writes the files .bsr and .par for each calculation.

        Raises
        ------
        OSError
            If there is no such file or folder.
        """
        # expand filename string and match to first file found
        filename = find_file(filename)

        # check filename exists
        if not os.path.isfile(filename):
            return False

        # check extension is valid
        ext = os.path.splitext(filename)[1]
        if ext not in [".bmin", ".bul", ".bsr", ".inp", ".pmin", ".par"]:
            if ext != ".i":
                sys.stderr.write("Warning: %s is not a valid CLEED extension\n" % filename)
                sys.stderr.flush()
            return False
        else:
            return True

    def validate(self, filename, aoi=False):
        r"""
        Check the vectors, positions and radii in a CLEED input file. The file is not changed.

        Parameters
        ----------
        filename : str
            Path to input file. Should be \*.bul , \*.ctr, \*.inp or \*.bmin.
        aoi : bool
            Not used.

        Raises
        ------
        ValueError
            If a line has not all of its numbers.
        OSError
            If the file does not exist, or if it is not known what kind of file it is.
        """
        filename = find_file(filename)

        basename, ext = os.path.splitext(filename)
        if isinstance(ext, int):
            basename, ext = os.path.splitext(basename)

        BULK_INPUT_FILE_EXTENSIONS = {".bul", ".bmin", ".bsr"}
        CONTROL_INPUT_FILE_EXTENSIONS = {".ctr"}
        SURFACE_INPUT_FILE_EXTENSIONS = {".inp", ".pmin", ".par"}
        MAKEIV_INPUT_FILE_EXTENSIONS = {".mkiv"}

        if ext in BULK_INPUT_FILE_EXTENSIONS:  # bulk input file
            filetype = "bulk"
        elif ext in SURFACE_INPUT_FILE_EXTENSIONS:  # surface input file
            filetype = "surface"
        elif ext in CONTROL_INPUT_FILE_EXTENSIONS:  # control file
            filetype = "control"
        elif ext in MAKEIV_INPUT_FILE_EXTENSIONS:  # mkiv file
            filetype = "make_iv"
        else:  # try to determine filetype from file data
            with open(filename) as f:
                # get input lines, stripping left whitespace and comments
                lines = "".join([line.lstrip() for line in f if not line.lstrip().startswith("#")])
                # check for control parameters
                if "ef=" in lines and "ti=" in lines and "id=" in lines and "wt=" in lines:
                    # probably control file
                    filetype = "control"
                elif "pb:" in lines and (
                    "ei:" in lines
                    or "ef:" in lines
                    or "es:" in lines
                    or "ep:" in lines
                    or "vi:" in lines
                    or "vr:" in lines
                    or "lm:" in lines
                    or "m1:" in lines
                    or "m2:" in lines
                ):  # probably bulk file
                    filetype = "bulk"
                elif "po:" in lines and (
                    "a1:" in lines or "a2:" in lines or "m1:" in lines or "m2:" in lines
                ):  # surface file?
                    filetype = "surface"
                elif "po:" in lines and not ("a1:" in lines or "a2:" in lines or "m1:" in lines or "m2:" in lines):
                    filetype = "parameter"
                else:
                    raise OSError("unknown CLEED format for file '%s'" % filename)

        # the numbers of a line are behind its key, and behind the name of an atom
        places = {"a1": (0, 3), "a2": (0, 3), "a3": (0, 3), "po": (1, 4), "pb": (1, 4), "rm": (1, 2)}
        with open(filename) as f:
            for number, line in enumerate(f, 1):
                key, _, rest = line.strip().partition(":")
                first, last = places.get(key, (0, 0))
                values = rest.split()[first:last]
                try:
                    if len([float(value) for value in values]) < last - first:
                        raise ValueError("a number is missing")
                except ValueError as error:
                    raise ValueError(
                        "'%s' in line %i of '%s' is not valid: %s" % (line.strip(), number, filename, error)
                    ) from error
                if key == "po" and filetype not in ["surface", "parameter"]:
                    sys.stderr.write("warning: line %i of a %s file is not used\n" % (number, filetype))


_CLEEDPY_SCHEMA = {
    "type": "object",
    "properties": {
        "system_name": {"type": "string"},
        "unit_cell": {
            "type": "object",
            "required": ["a1", "a2", "a3"],
            "properties": {
                "a1": {
                    "type": "array",
                    "items": {"type": "number"},
                    "minItems": 3,
                    "maxItems": 3,
                },
                "a2": {
                    "type": "array",
                    "items": {"type": "number"},
                    "minItems": 3,
                    "maxItems": 3,
                },
                "a3": {
                    "type": "array",
                    "items": {"type": "number"},
                    "minItems": 3,
                    "maxItems": 3,
                },
            },
        },
        "superstructure_matrix": {
            "type": "object",
            "properties": {
                "m1": {
                    "type": "array",
                    "items": {"type": "number"},
                    "minItems": 2,
                    "maxItems": 2,
                },
                "m2": {
                    "type": "array",
                    "items": {"type": "number"},
                    "minItems": 2,
                    "maxItems": 2,
                },
            },
        },
        "overlayers": {
            "type": "array",
            "items": {
                "type": "object",
                "required": ["phase_file", "position"],
                "properties": {
                    "phase_file": {"type": "string"},
                    "position": {
                        "type": "array",
                        "items": {"type": "number"},
                        "minItems": 3,
                        "maxItems": 3,
                    },
                },
            },
        },
        "bulk_layers": {
            "type": "array",
            "items": {
                "type": "object",
                "required": ["phase_file", "position"],
                "properties": {
                    "phase_file": {"type": "string"},
                    "position": {
                        "type": "array",
                        "items": {"type": "number"},
                        "minItems": 3,
                        "maxItems": 3,
                    },
                },
            },
        },
        "minimum_radius": {
            "type": "object",
            "additionalProperties": {"type": "number"},
        },
        "optical_potential": {"type": "array", "items": {"type": "number"}},
        "energy_range": {
            "type": "object",
            "properties": {
                "initial": {"type": "number"},
                "final": {"type": "number"},
                "step": {"type": "number"},
            },
        },
        "maximum_angular_momentum": {"type": "integer"},
    },
    "required": ["unit_cell", "bulk_layers", "overlayers"],
}


class Converter:
    """Read input files of CLEED and cleedpy, and make the models for the muffin-tin program."""

    @staticmethod
    def import_CLEED(filename, **kwargs):  # noqa: C901 - one branch for each kind of line in the file
        """
        Read an input file of CLEED and return the model for the muffin-tin program.

        It assumes the following:
          * the basis vectors :math:`a_1`, :math:`a_2`, & :math:`a_3` are
            the Cartesian :math:`x`, :math:`y`, :math:`z` coordinates
          * a bulk file needs :math:`a_3`. For an overlayer file the maximum
            :math:`z` distance between atoms plus 10 Angstroms is used, so that
            the repeated slabs do not influence each other.
          * :code:`po:` lines in a bulk file, and :code:`pb:` and :code:`a3:`
            lines in an overlayer file are ignored, as in CLEED.
          * the superstructure cell of an overlayer file comes from the bulk
            file, as in CLEED, that is from :code:`a1:`, :code:`a2:` and
            :code:`m1:`, :code:`m2:` (or :code:`b1:`, :code:`b2:`). The lines
            of the overlayer file are only used if there is no bulk file. A
            different matrix in the overlayer file is an error.
          * all lengths of the model are in Angstroms
          * additional info from the phase shift filename is provided by
            splitting the '_' chars:

            1. First string segment is element or symbol, e.g. Ni
            2. Second string segment is the oxidation (valence), e.g. +2.
               It has the usual sign. Leave it out for the backend ``bvh``: a
               charge gives wrong phase shifts and a warning there. The backend
               ``core`` calculates the ion, see :ref:`charged_atoms`.

            The valences of all atoms in a unit cell must have the sum zero.
            There is a warning if this is not the case (0.00005 for each atom
            is allowed for rounded numbers), because the phase shifts of a
            charged slab depend on the empty space between the slabs.

            All atoms with the same name share one phase shift file, which is
            calculated for the first of them. Atoms with different neighbours
            need different names.

          * lines starting with :code:`lmax:` provide the lmax dictionary for
            individual phase shifts. Additionally, the valency can be given in
            lines starting with :code:`ox:` or :code:`val:`. Both bulk and
            surface input files will be searched for these. The names can
            have a folder and :code:`.phs`, as in the lines of the atoms. A
            charge is for all atoms with its name in both files. Two
            different charges for one name, or a charge for a name without
            an atom, are errors.
          * the covalent radius is used as the muffin-tin radius of all atoms.
            The radius in lines with :code:`rm:` is not used, and there is a
            warning. A line with :code:`phs:` can give another radius, see below.
          * if no lmax values are found for the specific phase shift, then the
            global value will be used instead.
          * if no valence values are found for the specific phase shift, then
            the guessed oxidation value from the phase shift filename is used
            instead. However, if the oxidation state cannot be parsed using
            the filename then a default oxidation state of zero is used.

        Additional information can, however, be provided using 'phs:' at the
        start of a line within the input file and may have the following
        formats:

          1. "**phs:** c *<float>* nh *<int>* nform *<int>* exchange *<float>*"
          2. "**phs:** *<phase_shift>* valence *<float>* radius *<float>*"

        The identifiers ``exchange``, ``nform``, ``valence`` and ``radius`` may
        be abbreviated to ``exc``, ``nf``, ``val`` and ``rad``, respectively.
        ``c`` is the repeat length of the slab in Angstroms and is only possible
        in an overlayer file. The muffin-tin zero is the mean of the potential at
        :code:`64 nh^3` points, the default is 10. ``nform`` is 0 (phsh_cav), 1 (phsh_wil) or 2
        (phsh_rel), and the number in the overlayer file is used. ``c``, ``nh`` and ``nform`` are
        for the backend ``bvh``. With the default backend ``core``, ``c`` and a ``nform`` of
        0 or 1 are errors, and ``nh`` is not used. Without ``exchange`` the backend ``core``
        takes 2/3, and ``bvh`` takes 0.72. ``radius`` is
        the muffin-tin radius in Angstroms. The lines are valid for their own
        file only, so the bulk and the overlayer file can both need them. Only
        ``valence`` is for the atoms of both files, as in the lines :code:`ox:`.

        Information given in this manner overrides any other input.

        Parameters
        ----------
        filename : str
            Path to input file. Wildcards and variables are possible, the first file counts.
        **kwargs : dict, optional
            These options:

            bulk : bool
                True for a bulk file with the atoms in 'pb:' lines, False for an overlayer file with the atoms in 'po:'
                lines. Otherwise the file extension decides.
            bulk_file : str
                CLEED bulk file which belongs to an overlayer file. The default is the file with the same name and the
                extension '.bul', if it exists.
            slab_file : str
                Overlayer file which belongs to a bulk file. The default is the file with the same name and the
                extension '.inp', if it exists.
            verbose : bool
                True prints the lines of the bulk atoms.

        Returns
        -------
        phaseshifts.model.MTZ_model
            The unit cell with the atoms and the settings of the file. All lengths are in Angstroms.

        Raises
        ------
        OSError
            If the file does not exist or cannot be read.
        ValueError
            If a line of the file is not valid.
        NameError
            If the name of a phase shift file does not start with an element.
        """
        try:
            verbose = kwargs["verbose"]
        except KeyError:
            verbose = False

        if not isinstance(filename, str):
            # careful: passing file object not string
            raise OSError("'%s' is not a string" % filename)

        filename = find_file(filename)

        if os.path.isdir(filename):
            # check directory for unique .bul or .bmin files
            raise OSError("'%s' is a directory, not a file" % filename)

        elif os.path.isfile(filename):
            # determine type of file
            name, ext = os.path.splitext(filename)
            is_bulk = kwargs.get("bulk")
            if is_bulk is None:
                is_bulk = ext in (".bul", ".bmin", ".bsr")
            other_input = name + (".inp" if is_bulk else ".bul")
            other_file = kwargs.get("slab_file" if is_bulk else "bulk_file")
            if other_file and CLEEDInputValidator.is_cleed_file(other_file):
                other_input = find_file(other_file)

            try:
                if is_bulk and other_file and other_input != find_file(other_file):
                    raise OSError("the slab is not a file of CLEED")
                other_lines = Converter._read_lines(other_input)

            except OSError:
                other_lines = []

        else:
            raise OSError("cannot open '%s'" % filename)

        lines = Converter._read_lines(filename)

        # initialise model
        atoms = []
        radii_dict = {}
        lmax_dict = {}
        unitcell = model.Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        z_dist = 4.0  # calculate 'c' for slab from atom coordinates
        z_min = sys.float_info.max
        z_max = -sys.float_info.max
        title = "/".join([line.split(":")[1].lstrip() for line in lines if line.startswith("c:")])

        # Hartree-Fock exchange term alpha
        alpha = None
        for line in [line for line in lines if line.startswith(("alpha:", "exchange:", "exc:"))][:1]:
            try:
                alpha = float(line.split(":")[1].split("#")[0].split()[0])
            except (ValueError, IndexError) as err:
                raise ValueError("'%s' in '%s' has no number for the exchange term" % (line.strip(), filename)) from err

        # unit cell
        # CLEED ignores a3 in an overlayer file
        vectors, matrix = Converter._read_cell(
            [line for line in lines if is_bulk or not line.startswith("a3:")], filename
        )
        a3 = vectors.get("a3", [0.0, 0.0, 0.0])
        if is_bulk:
            if "a1" not in vectors or "a2" not in vectors:
                raise ValueError("The bulk file '%s' has no basis vectors a1 and a2" % filename)
            a1, a2 = vectors["a1"], vectors["a2"]
        else:  # the atoms of an overlayer file fill the superstructure cell
            a1, a2 = Converter._superstructure_cell(vectors, matrix, filename, other_lines, other_input)

        zmin = sys.float_info.max
        a = zmax = sys.float_info.min
        for vector in [a1, a2, a3]:
            # compare magnitude of xy components
            len_a = math.sqrt(math.pow(vector[0], 2) + math.pow(vector[1], 2))
            if len_a > a:
                a = len_a

            # find min and max z
            if vector[2] < zmin:
                zmin = vector[2]

            if vector[2] > zmax:
                zmax = vector[2]

        # try to get minimum radii for mufftin input
        all_lines = other_lines + lines  # a value in the file itself replaces the one in the other file
        try:
            minimum_radii = [
                " ".join(line.split(":", 1)[1].split()[:4]) for line in all_lines if line.startswith("rm:")
            ]

            for radius in minimum_radii:  # only a check, these radii are not used (there is a warning below)
                tag, value = (t(s) for t, s in zip((str, float), radius.split()[:2]))

        except ValueError as err:
            raise ValueError("'rm: %s' is not valid, it needs a phase shift and a radius" % radius) from err

        # try to get lmax values for each phaseshift type
        try:
            lmax_values = [
                " ".join(line.split(":", 1)[1].split()[:4]) for line in all_lines if line.startswith("lmax:")
            ]

            for lmax_str in lmax_values:
                tag, value = (t(s) for t, s in zip((str, int), lmax_str.split()[:2]))
                if not 1 <= value <= 18:
                    raise ValueError
                lmax_dict[Converter._phase_name(tag)] = value

        except ValueError as err:
            raise ValueError(
                "'lmax: %s' is not valid, it needs a phase shift and a number from 1 to 18" % lmax_str
            ) from err

        files = [
            (filename, lines, "pb:" if is_bulk else "po:"),
            (other_input, other_lines, "po:" if is_bulk else "pb:"),
        ]
        charges = Converter._read_charges(files)

        # try to get the overlayer atoms, CLEED ignores them in a bulk file
        overlayer_atoms = [
            " ".join(line.split(":", 1)[1].split()[:4]) for line in lines if line.startswith("po:") and not is_bulk
        ]

        # extract details for each overlayer atom
        for overlayer_atom in overlayer_atoms:
            try:
                id_str, x, y, z = (t(s) for t, s in zip((str, float, float, float), overlayer_atom.split()))

            except ValueError as err:
                raise ValueError(
                    "'po: %s' is not valid, it needs a phase shift and three coordinates" % overlayer_atom
                ) from err

            # extract further information from id string
            id_str = os.path.basename(os.path.expanduser(os.path.expandvars(id_str)))  # ensure path not included
            element = Converter._phase_name(id_str).split("_")[0]  # assume element name / symbol
            element = "".join([ch for ch in element if ch.isalpha()])

            if element not in ELEMENTS:
                raise NameError("Unknown element '%s' from phase shift name" "'%s'" % (element, id_str))

            # try to determine oxidation state from string
            oxidation = charges.get(Converter._phase_name(id_str), Converter._valence_from_tag(id_str))

            rm = None
            with contextlib.suppress(KeyError):
                rm = radii_dict[id_str]

            lmax = lmax_dict.get(Converter._phase_name(id_str)) or Converter._lmax_from_tag(id_str)

            if rm and lmax:
                atom = model.Atom(
                    element,
                    [x, y, z],
                    tag=id_str,
                    valence=oxidation,
                    radius=rm,
                    lmax=lmax,
                )
            elif rm and not lmax:
                atom = model.Atom(element, [x, y, z], tag=id_str, valence=oxidation, radius=rm)
            elif not rm and lmax:
                atom = model.Atom(element, [x, y, z], tag=id_str, valence=oxidation, lmax=lmax)
            else:
                atom = model.Atom(element, [x, y, z], tag=id_str, valence=oxidation)

            # update z limits
            if z < z_min:
                z_min = z
            if z > z_max:
                z_max = z

            # add atom to list
            atoms.append(atom)

        # try to get the bulk atoms, CLEED ignores them in an overlayer file
        bulk_atoms = [
            " ".join(line.split(":", 1)[1].split()[:4]) for line in lines if line.startswith("pb:") and is_bulk
        ]
        if verbose:
            print("CLEED model")
            print("\tbulk atoms: %s" % [s for s in bulk_atoms])

        # extract details for each bulk atom
        for bulk_atom in bulk_atoms:
            # split line data
            try:
                id_str, x, y, z = (t(s) for t, s in zip((str, float, float, float), bulk_atom.split()))
                # extract further information from id string
                id_str = os.path.basename(os.path.expanduser(os.path.expandvars(id_str)))  # ensure path not included
                element = Converter._phase_name(id_str).split("_")[0]  # assume element name / symbol
                element = "".join([ch for ch in element if ch.isalpha()])

                if element not in ELEMENTS:
                    raise NameError("Unknown element '%s' from phase shift name" "'%s'" % (element, id_str))

            except ValueError as err:
                raise ValueError(
                    "'pb: %s' is not valid, it needs a phase shift and three coordinates" % bulk_atom
                ) from err

            # try to determine oxidation state from string
            oxidation = charges.get(Converter._phase_name(id_str), Converter._valence_from_tag(id_str))

            rm = None
            if id_str in radii_dict:
                rm = radii_dict[id_str]

            lmax = lmax_dict.get(Converter._phase_name(id_str))

            if rm and lmax:
                atom = model.Atom(
                    element,
                    [x, y, z],
                    tag=id_str,
                    valence=oxidation,
                    radius=rm,
                    lmax=lmax,
                )
            elif rm and not lmax:
                atom = model.Atom(element, [x, y, z], tag=id_str, valence=oxidation, radius=rm)
            elif not rm and lmax:
                atom = model.Atom(element, [x, y, z], tag=id_str, valence=oxidation, lmax=lmax)
            else:
                atom = model.Atom(element, [x, y, z], tag=id_str, valence=oxidation)

            # update z limits
            if z < z_min:
                z_min = z
            if z > z_max:
                z_max = z

            # add atom to list
            atoms.append(atom)

        if not atoms:
            raise ValueError("The file '%s' has no '%s' lines with atoms" % (filename, "pb:" if is_bulk else "po:"))

        if is_bulk:
            if a3 == [0.0, 0.0, 0.0]:
                raise ValueError("The bulk file '%s' has no basis vector a3" % filename)
            c = Converter._vector_length(a3)
        else:
            z_dist = z_max - z_min
            c = z_dist + 10.0  # keep 10 Angstroms between the repeated slabs
            a3 = [0.0, 0.0, c]

        # create unitcell
        unitcell = model.Unitcell(a, c, [a1, a2, a3])

        mtz_model = model.MTZ_model(unitcell, atoms)
        mtz_model.name = title

        if alpha is not None:
            mtz_model.set_exchange(alpha)

        # read additional phaseshift statement lines 'phs:'
        for line in [line[4:].split("#")[0] for line in lines if line.lower().startswith("phs:")]:
            words = line.split()
            names = [Converter._phase_name(word) for word in words[:1]]
            phs_atoms = [atom for atom in atoms if Converter._phase_name(atom.tag) in names]
            named = phs_atoms or len(words) % 2  # the other file can have the atoms, then only a valence is possible
            if named:
                words = words[1:]
            try:
                if not words or len(words) % 2:
                    raise ValueError
                for name, value in zip(words[::2], words[1::2]):
                    name = name.lower()
                    if named and name in ("val", "valence"):
                        pass  # the atoms have it from _read_charges
                    elif phs_atoms and name in ("rad", "radius") and 0.0 < float(value) < float("inf"):
                        for atom in phs_atoms:
                            atom.set_mufftin_radius(float(value))
                    elif not named and name == "c" and not is_bulk and 0.0 < abs(float(value)) < float("inf"):
                        mtz_model.set_unitcell(model.Unitcell(a, float(value), [a1, a2, [0.0, 0.0, float(value)]]))
                    elif not named and name == "nh":
                        mtz_model.set_nh(int(value))
                    elif not named and name in ("exc", "exchange") and 0.0 <= float(value) < float("inf"):
                        mtz_model.set_exchange(float(value))
                    elif not named and name in ("nf", "nform") and value.lower() in ("0", "1", "2"):
                        mtz_model.set_nform(int(value))
                    else:
                        raise ValueError
            except ValueError as err:
                raise ValueError(
                    "'phs:%s' in '%s' has an unknown phase shift, name or value" % (line.rstrip(), filename)
                ) from err

        for line in [line for line in all_lines if line.startswith("rm:")]:
            tag, value = line.split(":", 1)[1].split()[:2]
            tags = [atom.tag for atom in atoms if Converter._phase_name(atom.tag) == Converter._phase_name(tag)]
            for radius in {atom.radius for atom in atoms if atom.tag in tags}:
                warnings.warn(
                    "The radius in 'rm: %s %s' is not used, the calculation uses %.2f Angstroms" % (tag, value, radius),
                    stacklevel=2,
                )

        return mtz_model  # converted muffin-tin potential model

    @staticmethod
    def _phase_name(name):
        """Return the name of a phase shift file without the folder and '.phs'. All atoms with it are of one type."""
        name = os.path.basename(os.path.expanduser(os.path.expandvars(str(name))))
        return name[:-4] if name.endswith(".phs") else name

    @staticmethod
    def _add_charge(charges, name, value, source):
        """Note the charge of the atoms with a name. ``charges`` has the charge and its source for each name."""
        name = Converter._phase_name(name)
        known, first = charges.setdefault(name, (value, source))
        if known != value:
            raise ValueError(
                "'%s' has the charge %g in '%s' and %g in '%s'. All atoms with this name have the same phase shifts, "
                "so they need one charge, or different names" % (name, known, first, value, source)
            )

    @staticmethod
    def _read_charges(files):
        """
        Return the charges in the lines 'ox:', 'val:' and 'phs:' of the two files which belong together.

        They are for the atoms of both files, because these share the phase shift files. Each of ``files`` has the
        name, the lines and the start of the lines with its atoms. The result has the charge and the file of a name.
        """
        charges, found = {}, []
        for filename, lines, _ in files:
            for line in lines:
                words = line.split(":", 1)[-1].split("#")[0].split()
                text = " ".join([line.split(":")[0] + ":"] + words)
                if line.startswith(("ox:", "val:")):
                    message, values = "'%s' is not valid, it needs a phase shift and a valency" % text, words[1:2] or [
                        ""
                    ]
                elif line.startswith("phs:"):
                    message = "'%s' in '%s' has an unknown phase shift, name or value" % (text, filename)
                    values = [v for name, v in zip(words[1::2], words[2::2]) if name.lower() in ("val", "valence")]
                else:
                    continue
                for value in values:
                    try:
                        value = float(value)
                    except ValueError:
                        value = float("nan")
                    if not abs(value) < float("inf"):
                        raise ValueError(message)
                    Converter._add_charge(charges, words[0], value, filename)
                    found.append((Converter._phase_name(words[0]), text, filename))
        names = [line.split(":", 1)[1].split() for _, lines, start in files for line in lines if line.startswith(start)]
        names = {Converter._phase_name(words[0]) for words in names if words}
        for name, text, filename in found:
            if name not in names:
                raise ValueError(
                    "'%s' in '%s' has no atom. The names of the atoms are %s"
                    % (text, filename, ", ".join(sorted(names)))
                )
        return {name: value for name, (value, _) in charges.items()}

    @staticmethod
    def _read_lines(filename):
        """
        Return the lines of a CLEED file without the comments, with small letters in the name at the start.

        CLEED also reads capital letters, and it uses only the first two letters of its names without the colon.
        """
        lines = []
        with open(filename) as handle:
            for line in [line.lstrip() for line in handle]:
                name = line[:2].lower()
                if name in ("a1", "a2", "a3", "b1", "b2", "m1", "m2", "pb", "po") and not line[2:3].isalnum():
                    line = name + ":" + line[3:]
                elif ":" in line:
                    line = line[: line.index(":")].lower() + line[line.index(":") :]
                if not line.startswith("#"):
                    lines.append(line)
        return lines

    @staticmethod
    def _read_cell(lines, filename):
        """Return the basis vectors in the lines of a CLEED file and its superstructure matrix (None without one)."""
        vectors = {}
        matrix = {}
        identity = {"m1": [1.0, 0.0], "m2": [0.0, 1.0]}
        for line in lines:
            name = line[:2]
            if name in ("a1", "a2", "a3", "b1", "b2"):
                try:
                    numbers = [float(number) for number in line[2:].replace(":", "").split("#")[0].split()[:3]]
                    if len(numbers) < (3 if name == "a3" else 2):
                        raise ValueError
                except ValueError as err:
                    raise ValueError("'%s' is not a valid basis vector" % line.replace("\n", "")) from err
                vectors[name] = (numbers + [0.0])[:3]  # CLEED does not need z = 0
                if name in ("a1", "a2") and vectors[name][2] != 0.0:
                    raise ValueError("%s in '%s' is not parallel to the surface, z must be 0" % (name, filename))
            elif line[:3] in ("m1:", "m2:"):
                numbers = [float(number) for number in line[3:].split("#")[0].split()[:2]]
                # a line or number which is missing is the one of an earlier line or of the identity, as in CLEED
                matrix = matrix or identity
                matrix[name][: len(numbers)] = numbers
        b1, b2 = [vectors.get(name, [0.0, 0.0, 0.0]) for name in ("b1", "b2")]
        if "a1" in vectors and "a2" in vectors and max(abs(b1[0]), abs(b1[1])) > 1e-4:
            # as in CLEED, b1 and b2 go before m1 and m2
            matrix = {
                name: Converter._coefficients(vector, vectors["a1"], vectors["a2"])
                for name, vector in (("m1", b1), ("m2", b2))
            }
        if not matrix:
            return vectors, None
        # CLEED has the same limit, and it uses the whole numbers
        m1, m2 = [[float(round(number)) for number in matrix[name]] for name in ("m1", "m2")]
        if max(abs(x - y) for x, y in zip(list(matrix["m1"]) + list(matrix["m2"]), m1 + m2)) > 1e-4:
            raise ValueError("The superstructure in '%s' is not commensurate" % filename)
        if m1[0] * m2[1] - m1[1] * m2[0] == 0:
            raise ValueError("The superstructure cell in '%s' has no area" % filename)
        return vectors, (m1, m2)

    @staticmethod
    def _coefficients(vector, a1, a2):
        """Return the numbers (n1, n2) with vector = n1 a1 + n2 a2 in the surface plane."""
        area = a1[0] * a2[1] - a1[1] * a2[0]
        return (
            (vector[0] * a2[1] - vector[1] * a2[0]) / area,
            (a1[0] * vector[1] - a1[1] * vector[0]) / area,
        )

    @staticmethod
    def _superstructure_cell(vectors, matrix, filename, bulk_lines, bulk_file):
        """
        Return the vectors of the superstructure cell for an overlayer file.

        CLEED reads the cell and the matrix only from the bulk file. The overlayer file often has a copy.
        """
        bulk_vectors, bulk_matrix = Converter._read_cell(bulk_lines, bulk_file)
        identity = ([1.0, 0.0], [0.0, 1.0])
        if "a1" not in bulk_vectors or "a2" not in bulk_vectors:  # there is no bulk file
            if "a1" not in vectors or "a2" not in vectors:
                raise ValueError("No basis vectors a1 and a2 for '%s', the bulk file is missing" % filename)
            return Converter._apply_superstructure(vectors["a1"], vectors["a2"], *(matrix or identity))

        cell = Converter._apply_superstructure(bulk_vectors["a1"], bulk_vectors["a2"], *(bulk_matrix or identity))
        if vectors or matrix:
            a1, a2 = [vectors.get(name, bulk_vectors[name]) for name in ("a1", "a2")]
            same_lattice = False
            # without a matrix the vectors can be those of the bulk or already those of the superstructure
            for numbers in [matrix] if matrix else [bulk_matrix or identity, identity]:
                m1, m2 = [Converter._coefficients(v, *cell) for v in Converter._apply_superstructure(a1, a2, *numbers)]
                same_lattice = same_lattice or (
                    max(abs(number - round(number)) for number in m1 + m2) < 0.02
                    and abs(abs(m1[0] * m2[1] - m1[1] * m2[0]) - 1.0) < 0.02
                )
            if not same_lattice:
                message = "The superstructure cell in '%s' is different from the one in the bulk file '%s'" % (
                    filename,
                    bulk_file,
                )
                if matrix and matrix != (bulk_matrix or identity):
                    raise ValueError(message)
                warnings.warn(message + ", the one of the bulk file is used", stacklevel=2)
        return cell

    @staticmethod
    def _load_structured_input(filename, yaml_loader=None):
        """Load structured input (JSON or YAML)."""
        ext = os.path.splitext(filename)[1].lower()
        with open(filename) as f:
            content = f.read()

        if ext == ".json":
            return json.loads(content)

        loader_func = None
        if yaml_loader is not None:
            loader_func = yaml_loader
        else:
            try:
                import yaml  # type: ignore

                loader_func = yaml.safe_load
            except ImportError:
                loader_func = None

        if loader_func:
            return loader_func(content)

        # fallback: try JSON parsing even if extension not json
        try:
            return json.loads(content)
        except ValueError as err:
            raise ImportError("PyYAML is required to read YAML input. Install pyyaml or provide JSON.") from err

    @staticmethod
    def _validate_structured_input(data):
        """Validate cleedpy-style input if jsonschema is available."""
        if jsonschema is None:
            warnings.warn(
                "jsonschema not installed; skipping structured input validation.",
                RuntimeWarning,
                stacklevel=2,
            )
            return
        try:
            jsonschema.validate(instance=data, schema=_CLEEDPY_SCHEMA)
        except jsonschema.exceptions.ValidationError as exc:  # type: ignore[attr-defined]
            raise ValueError(f"Invalid input structure: {exc.message}") from exc

    @staticmethod
    def _resolve_element(tag):
        """Extract element symbol from cleedpy phase_file."""
        if tag is None:
            raise NameError("Phase file tag is missing.")

        basename = os.path.splitext(os.path.basename(str(tag)))[0]
        for part in [p for p in re.split(r"[._-]", basename) if p]:
            letters = []
            for ch in part:
                if ch.isalpha():
                    letters.append(ch)
                else:
                    break
            if not letters:
                continue
            symbol = (letters[0].upper() + "".join(letters[1:]).lower())[:2]
            if symbol in ELEMENTS:
                return symbol

        raise NameError("Unknown element parsed from '%s'" % (tag,))

    @staticmethod
    def _valence_from_tag(tag):
        """Return the valence in the second part of a phase shift name, for example -2 for ``O_2-`` or ``O_-2_COOH``."""
        name = os.path.basename(str(tag))
        number = (name[:-4] if name.endswith(".phs") else name).split("_")[1:2]
        try:
            if number and number[0][:1] in ("-", "+"):
                return float(number[0])
            if number and number[0][-1:] in ("-", "+"):
                return float(number[0][-1:] + number[0].rstrip("-+"))
        except ValueError:  # another name
            pass
        return 0.0

    @staticmethod
    def _lmax_from_tag(tag):
        """Return the highest l in a phase shift name, for example 5 for Ni_+2_lmax5, or None."""
        return model.lmax_from_tag(tag)

    @staticmethod
    def _vector_length(vec):
        return math.sqrt(sum(v**2 for v in vec))

    @staticmethod
    def _apply_superstructure(a1, a2, m1, m2):
        base_a1 = list(a1)
        base_a2 = list(a2)
        new_a1 = [m1[0] * base_a1[i] + m1[1] * base_a2[i] for i in range(3)]
        new_a2 = [m2[0] * base_a1[i] + m2[1] * base_a2[i] for i in range(3)]
        return new_a1, new_a2

    @staticmethod
    def _build_unitcell(data, superstructure):
        a1 = data["unit_cell"]["a1"]
        a2 = data["unit_cell"]["a2"]
        a3 = data["unit_cell"]["a3"]

        matrix = data.get("superstructure_matrix")
        if superstructure and matrix:
            if not all(len(matrix.get(name) or []) == 2 for name in ("m1", "m2")):
                raise ValueError("The superstructure_matrix needs m1 and m2 with two numbers, not {}".format(matrix))
            a1, a2 = Converter._apply_superstructure(a1, a2, matrix["m1"], matrix["m2"])

        a_mag = max(
            Converter._vector_length(a1[:2] + [0]),
            Converter._vector_length(a2[:2] + [0]),
        )
        c_mag = Converter._vector_length(a3)
        return model.Unitcell(a_mag, c_mag, [a1, a2, a3])

    @staticmethod
    def _repeat_layers(layers, data):
        """Return the layers of the (1x1) cell at all places of the superstructure cell."""
        matrix = data.get("superstructure_matrix", {})
        if not (matrix.get("m1") and matrix.get("m2")):
            return layers
        m1, m2 = [[int(round(number)) for number in matrix[name]] for name in ("m1", "m2")]
        area = m1[0] * m2[1] - m1[1] * m2[0]
        if area == 0 or m1 != list(matrix["m1"]) or m2 != list(matrix["m2"]):
            raise ValueError("The superstructure_matrix needs whole numbers and an area, not {}".format(matrix))
        a1, a2 = data["unit_cell"]["a1"], data["unit_cell"]["a2"]
        size = sum(abs(number) for number in m1 + m2)
        repeated = []
        for n1 in range(-size, size + 1):
            for n2 in range(-size, size + 1):
                # n1 a1 + n2 a2 is inside of the cell if both of its coordinates times the area are in this range
                coordinates = [(n1 * m2[1] - n2 * m2[0]) * area, (n2 * m1[0] - n1 * m1[1]) * area]
                if 0 <= min(coordinates) and max(coordinates) < area**2:
                    for layer in layers:
                        position = [x + n1 * v1 + n2 * v2 for x, v1, v2 in zip(layer["position"], a1, a2)]
                        repeated.append(dict(layer, position=position))
        return repeated

    @staticmethod
    def _structured_charges(data):
        """Return the charges in the fields 'valence' of the atoms. Another place or name for them is an error."""
        charges = {}
        layers = [(name, layer) for name in ("bulk_layers", "overlayers") for layer in data.get(name) or []]
        for place, fields in [(None, data)] + layers:
            for field, value in fields.items() if isinstance(fields, dict) else ():
                name = re.sub(r"[^a-z]", "", str(field).lower())
                if field == "valence" and place:
                    if isinstance(value, bool) or not isinstance(value, (int, float)) or not abs(value) < float("inf"):
                        raise ValueError("The valence of '%s' is not a number: %r" % (fields.get("phase_file"), value))
                    Converter._add_charge(charges, fields.get("phase_file"), value, place)
                elif re.match(r"(val(ence|ency)?|ox(idation)?(state|number)?|charge)s?$", name):
                    raise ValueError(
                        "The field '%s' has no effect here. The charge of an atom is the field 'valence' of its entry "
                        "in bulk_layers or overlayers" % field
                    )
        return {name: value for name, (value, _) in charges.items()}

    @staticmethod
    def _build_atoms(layers, minimum_radius, lmax_global, charges):
        atoms = []
        for layer in layers:
            element = Converter._resolve_element(layer.get("phase_file"))
            radius = minimum_radius.get(element, None)
            position = layer.get("position") or [0.0, 0.0, 0.0]
            tag = layer.get("phase_file")
            valence = charges.get(Converter._phase_name(tag), Converter._valence_from_tag(tag))
            atom = model.Atom(element, coordinates=position, tag=tag, valence=valence)
            # the atomic radii are too large for neighbours in a solid, the files of CLEED use the covalent radii too
            atom.set_mufftin_radius(atom.element.covrad if radius is None else radius)
            lmax = Converter._lmax_from_tag(tag) or lmax_global
            if lmax:
                atom.lmax = int(lmax)
            atoms.append(atom)
        return atoms

    @staticmethod
    def import_cleedpy_input(filename, superstructure=True, yaml_loader=None, **kwargs):
        """
        Read an input file of cleedpy (YAML or JSON) and return the models of the bulk and of the slab.

        Parameters
        ----------
        filename : str
            Path of the file.
        superstructure : bool, optional
            If True, apply the superstructure_matrix (m1/m2) to the in-plane
            basis vectors to construct the surface cell. The bulk layers are
            repeated in this cell, the bulk model has always the (1x1) cell.
            Defaults to True.
        yaml_loader : callable, optional
            A function which gets the text of the file and returns the data. By default this is ``yaml.safe_load``.
        **kwargs : dict, optional
            Not used.

        Returns
        -------
        tuple(model.MTZ_model, model.MTZ_model, dict)
            The model of the bulk, the model of the slab, and these entries of the file: ``system_name``,
            ``optical_potential``, ``energy_range`` and ``maximum_angular_momentum``. A missing entry is None.

        Raises
        ------
        ValueError
            If the file does not have the right structure or has a wrong value.
        ImportError
            If the file is not JSON and PyYAML is not installed.

        Notes
        -----
        The slabs have a distance of 10 Angstroms, so that they do not influence each other.

        The charge of an atom is in the name of its phase_file, for example
        O_2-, or in the field ``valence`` of its entry, for example -2. The
        field is for all atoms with this phase_file. Leave it out for the
        backend ``bvh``: a charge gives wrong phase shifts and a warning there.
        The backend ``core`` calculates the ion, see :ref:`charged_atoms`.
        """
        data = Converter._load_structured_input(filename, yaml_loader=yaml_loader)
        if not isinstance(data, dict):
            raise ValueError("Structured input must be a mapping/object.")
        charges = Converter._structured_charges(data)
        Converter._validate_structured_input(data)
        unitcell = Converter._build_unitcell(data, False)
        surface_cell = Converter._build_unitcell(data, superstructure)
        bulk_layers = data.get("bulk_layers", [])
        surface_layers = Converter._repeat_layers(bulk_layers, data) if superstructure else bulk_layers

        minimum_radius = {str(k).title(): float(v) for k, v in data.get("minimum_radius", {}).items()}
        lmax_global = data.get("maximum_angular_momentum")
        if lmax_global is not None and not 1 <= lmax_global <= 18:
            raise ValueError("The maximum_angular_momentum must be between 1 and 18, not %s" % lmax_global)

        bulk_atoms = Converter._build_atoms(bulk_layers, minimum_radius, lmax_global, charges)
        slab_atoms = Converter._build_atoms(
            data.get("overlayers", []) + surface_layers,
            minimum_radius,
            lmax_global,
            charges,
        )

        # keep 10 Angstroms between the repeated slabs, a3 is only the distance of the repeated bulk cells
        heights = [atom.coordinates[2] for atom in slab_atoms]
        slab_c = max(heights) - min(heights) + 10.0
        slab_cell = model.Unitcell(surface_cell.a, slab_c, surface_cell.basis[:2] + [[0.0, 0.0, slab_c]])

        bulk_model = model.MTZ_model(unitcell, bulk_atoms)
        slab_model = model.MTZ_model(slab_cell, slab_atoms)

        metadata = {
            "system_name": data.get("system_name"),
            "optical_potential": data.get("optical_potential"),
            "energy_range": data.get("energy_range"),
            "maximum_angular_momentum": lmax_global,
        }

        return bulk_model, slab_model, metadata

    @staticmethod
    def cleedpy_to_inputs(filename, tmp_dir=None, yaml_loader=None, check=None, **kwargs):
        """
        Write the two input files for the muffin-tin program from an input file of cleedpy.

        Parameters
        ----------
        filename : str
            Path of the file (YAML or JSON).
        tmp_dir : str, optional
            The folder for the new files. By default this is a new temporary folder.
        yaml_loader : callable, optional
            See :meth:`import_cleedpy_input`.
        check : callable, optional
            It gets the list of the two names and the list of the two models before a file is written. It can raise an
            exception.
        **kwargs : dict, optional
            Other arguments of :meth:`import_cleedpy_input`.

        Returns
        -------
        tuple(str, str, dict)
            The paths of the files for the bulk and for the slab, and the entries as from :meth:`import_cleedpy_input`.

        Raises
        ------
        ValueError
            If the input is wrong, or if one of the new files would replace it.
        """
        bulk_model, slab_model, metadata = Converter.import_cleedpy_input(filename, yaml_loader=yaml_loader, **kwargs)

        if tmp_dir is None:
            tmp_dir = tempfile.mkdtemp(prefix="phaseshifts_")
        os.makedirs(tmp_dir, exist_ok=True)
        system_name = metadata.get("system_name") or os.path.splitext(os.path.basename(filename))[0]
        bulk_file = os.path.join(tmp_dir, "%s_bulk.i" % system_name)
        slab_file = os.path.join(tmp_dir, "%s_slab.i" % system_name)

        for output_file in (bulk_file, slab_file):
            if same_file(output_file, filename):
                raise ValueError(
                    "The files for '%s' would replace this input file. Use another name for it or another folder for "
                    "the temporary files" % filename
                )

        if check:
            check([bulk_file, slab_file], [bulk_model, slab_model])

        header = "Generated from cleedpy YAML: %s" % os.path.basename(filename)
        bulk_model.gen_input(filename=bulk_file, header=header, bulk=True)
        slab_model.gen_input(filename=slab_file, header=header, bulk=False)

        return bulk_file, slab_file, metadata


class CSearch:
    """
    The log file of a search with the program csearch of CLEED.

    Parameters
    ----------
    model_name : str
        The path of the log file without its ending '.log'.
    leed_command : str, optional
        Not used.
    """

    def __init__(self, model_name, leed_command=None):
        self.setModel(model_name)
        self._getResults()

    def setModel(self, name):
        """
        Set the name of the model.

        Parameters
        ----------
        name : str
            The path of the log file without its ending '.log'.
        """
        self.model = str(name)

    def getIteration(self, iteration):
        """
        Return a line with the parameters of the search.

        Parameters
        ----------
        iteration : int
            The number of the line, from 0. Only lines which start with '#' and have the word 'par' count.

        Returns
        -------
        str or None
            The line with its end, or None if there is no such line or no log file.
        """
        try:
            with open(self.model + ".log") as f:
                return [line for line in f if line.startswith("#") and "par" in line][int(iteration)]
        except (IndexError, ValueError, OSError):
            return None

    def getRFactor(self, iteration):
        """
        Do nothing. The R factor is not read yet.

        Parameters
        ----------
        iteration : int
            Not used.
        """
        pass

    def getTimeStamp(self, iteration):
        """
        Do nothing. The time is not read yet.

        Parameters
        ----------
        iteration : int
            Not used.
        """
        pass

    def _getResults(self):
        pass


class CLEED_validator(CLEEDInputValidator):  # pylint: disable=invalid-name
    """Old name of CLEEDInputValidator (version 0.1.8)."""

    def __init__(self):
        warn_renamed("phaseshifts.leed.CLEED_validator", "phaseshifts.leed.CLEEDInputValidator")

    @staticmethod
    def is_CLEED_file(filename):  # pylint: disable=invalid-name
        """
        Call :meth:`CLEEDInputValidator.is_cleed_file`, this is the old name.

        Parameters
        ----------
        filename : str
            The path of the file.

        Returns
        -------
        bool
            True if it is an input file of CLEED.
        """
        warn_renamed("phaseshifts.leed.CLEED_validator.is_CLEED_file", "CLEEDInputValidator.is_cleed_file")
        return CLEEDInputValidator.is_cleed_file(filename)
