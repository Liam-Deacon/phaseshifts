#!/usr/bin/env python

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
"""Models of crystals and slabs, and their input files for the programs of Barbieri and Van Hove."""

import io
import os
import re
import shutil
import tempfile
import warnings
from copy import copy, deepcopy
from functools import partial
from itertools import product
from math import ceil, floor

import numpy as np

import phaseshifts.atorb as atorb
import phaseshifts.elements as elements
from phaseshifts import bvh as libphsh  # the name libphsh is from the versions before 1.0
from phaseshifts.bvh.run import _check_outputs
from phaseshifts.utils import find_file, replace_files, same_file, write_text


def _unused_tag(tag, used_tags):
    """Return `tag`, or the same tag with another number when it is in `used_tags`."""
    while tag in used_tags:
        number = "".join([ch for ch in tag if ch.isdigit()])
        number = int(number) + 1 if number else 1
        tag = "".join([ch for ch in tag if ch.isalpha() or ch in ["_", "-", "+"]]) + "_" + str(number)
    return tag


class Atom:
    """
    An atom of a model.

    Two atoms are equal if they have the same element, tag, radius and valence. Such atoms are of one type and share
    their phase shifts. The coordinates do not count.

    Parameters
    ----------
    element : str or int
        This is either the elemental symbol, name or atomic number.
    coordinates : list[float, float, float] or ndarray
        The position x, y, z in Angstroms (default: the origin).
    **kwargs : dict, optional
        These options. Any other name becomes an attribute.

        tag : str
            The name of the atom type, if atoms of one element are of different types. By default this is the symbol of
            the element. The model class can add a number.
        radius : float
            The muffin-tin radius of the atom in Angstroms. By default this is the atomic radius of the element, or its
            covalent radius if there is a `valence`, also if it is 0.
        valence : float
            The default is 0, a neutral atom. Use it for the original programs: with a charge they give wrong phase
            shifts, and there is a warning. The backend ``core`` calculates the ion, see :ref:`charged_atoms`. The
            charge has the usual sign of ions, for example 2 for Ni and -2 for O, and the cluster file has the opposite
            sign.
        lmax : int
            The highest l of the phase shifts of this atom type.
    """

    def __init__(self, element, coordinates=[0.0, 0.0, 0.0], **kwargs):  # noqa: B006 - set_coordinates copies the list
        self.element = elements.ELEMENTS[element]
        self.set_coordinates(coordinates)
        self.name = self.element.name.title()
        self.symbol = self.element.symbol
        self.tag = self.element.symbol.title()
        self.Z = self.element.protons
        self.radius = self.element.atmrad
        self.valence = 0
        if "valence" in kwargs and "radius" not in kwargs:
            self.radius = self.element.covrad  # assume covrad for non-zero valency
        self.__dict__.update(kwargs)

    def _type(self):
        """Return the values which are the same for all atoms of one type."""
        return self.name, self.tag, self.radius, self.valence

    def __eq__(self, other):
        """Return True for two atoms of one type, with the same name, tag, radius and valence."""
        return isinstance(other, Atom) and self._type() == other._type()

    def __ne__(self, other):  # Python has this one itself, but not with the name of the argument
        """Return False for two atoms of one type."""
        return not self == other

    def __repr__(self):
        """Return the name, tag, radius and valence."""
        return str("Atom(%s, tag='%s', radius=%s, " "valence=%s)") % (
            self.name,
            self.tag,
            self.radius,
            self.valence,
        )

    def __hash__(self):
        """Return the same number for all atoms with one name and tag, and so for all atoms of one type."""
        return hash((self.name, self.tag))

    def set_coordinates(self, coordinates):
        """
        Set the position of the atom.

        Parameters
        ----------
        coordinates : list[float, float, float] or ndarray
            The position x, y, z in Angstroms. The atom has its own copy.
        """
        self.coordinates = copy(coordinates)
        self._coordinates = [r / 0.529 for r in coordinates]

    def set_valence(self, valency):
        """
        Set the charge of the ion.

        With the original programs every charge except 0 gives wrong phase shifts, see :ref:`charged_atoms`.

        Parameters
        ----------
        valency : float
            The charge with the usual sign, for example 2 for Ni and -2 for O.
        """
        self.valence = float(valency)

    def set_mufftin_radius(self, radius):
        """
        Set the muffin-tin radius of the atom.

        Parameters
        ----------
        radius : float
            The radius in Angstroms. A value which is not a number changes nothing.
        """
        try:
            self.radius = float(radius)
            self._radius = self.radius / 0.529  # in Bohr radii
        except (TypeError, ValueError):
            return


class Unitcell:
    """
    The unit cell of a model.

    The programs only use the basis vectors, and `a` as the unit of length in their input file. The angles are for the
    user. A cell is only equal to itself, see :class:`Model`.

    Parameters
    ----------
    a : float
        The magnitude of the in-plane lattice vector in Angstroms.
    c : float
        The magnitude of the out-of-plane lattice vector in Angstroms. For cubic systems this
        will be equal to a.
    matrix_3x3 : list or ndarray
        The x, y and z components of the three basis vectors in Angstroms, one vector in each row.
    **kwargs : dict, optional
        The angles `alpha`, `beta` and `gamma` in degrees (default: 90). Any other name becomes an attribute.
    """

    def __init__(self, a, c, matrix_3x3, **kwargs):
        # Convert Angstrom input to Bohr radii
        self.set_a(a)
        self.set_c(c)

        # Set basis vectors
        self.set_vectors(matrix_3x3)

        # Set xstal system
        self.alpha = 90.0
        self.beta = 90.0
        self.gamma = 90.0

        # Update additional information
        self.__dict__.update(kwargs)

    def __neq__(self, other):
        """Return True for another object. This is an old name which Python does not use."""
        return self != other

    def __repr__(self):
        """Return the lengths, angles and basis vectors."""
        return "Unitcell(a=%s, c=%s, alpha=%s, beta=%s, gamma=%s, basis=%s)" % (
            self.a,
            self.c,
            self.alpha,
            self.beta,
            self.gamma,
            self.basis,
        )

    def set_vectors(self, m3x3):
        """
        Set the basis vectors.

        Parameters
        ----------
        m3x3 : list or ndarray
            The x, y and z components of the three vectors in Angstroms, one vector in each row. The cell has its own
            copy.
        """
        self.basis = deepcopy(m3x3)

    def set_a(self, a):
        """
        Set the magnitude of the in-plane lattice vector a.

        Parameters
        ----------
        a : float
            The magnitude of the in-plane lattice vector in Angstroms.

        Notes
        -----
        The attribute 'a' is in Angstroms. The attribute '_a' is the same length in Bohr radii (1 Bohr = 0.529 Å), as in
        the input file of the muffin-tin program.
        """
        self.a = float(a)
        self._a = self.a / 0.529  # (1 Bohr = 0.529Å)

    def set_c(self, c):
        """
        Set the magnitude of the out-of-plane lattice vector c.

        Parameters
        ----------
        c : float
            The magnitude of the out-of-plane lattice vector in Angstroms.

        Notes
        -----
        The attribute 'c' is in Angstroms. The attribute '_c' is the same length in Bohr radii (1 Bohr = 0.529 Å).
        """
        self.c = float(c)
        self._c = self.c / 0.529  # (1 Bohr = 0.529Å)

    def set_alpha(self, alpha):
        """
        Set the angle alpha.

        Parameters
        ----------
        alpha : float
            The angle in degrees. It is changed to a value from 0 to 360.
        """
        self.alpha = float(alpha) % 360.0

    def set_beta(self, beta):
        """
        Set the angle beta.

        Parameters
        ----------
        beta : float
            The angle in degrees. It is changed to a value from 0 to 360.
        """
        self.beta = float(beta) % 360.0

    def set_gamma(self, gamma):
        """
        Set the angle gamma.

        Parameters
        ----------
        gamma : float
            The angle in degrees. It is changed to a value from 0 to 360.
        """
        self.gamma = float(gamma) % 360.0


class CoordinatesError(Exception):
    """
    Coordinate exception to raise and log duplicate coordinates.

    Parameters
    ----------
    msg : str
        The message for the user.
    """

    def __init__(self, msg):
        super().__init__(msg)
        self.msg = "CoordinatesError: %s" % msg

    def __str__(self):
        """Return the message with the name of the exception."""
        return self.msg

    __unicode__ = __str__  # an old name from Python 2


class Model:
    """
    A unit cell with atoms.

    A model is only equal to itself. Two models with the same atoms and the same cell are two keys of a dictionary.

    Parameters
    ----------
    unitcell : Unitcell
        An instance of the Unitcell class.
    atoms : list of Atom
        The atoms in the unit cell. Other objects in the list are left out.
    **kwargs : dict, optional
        Other attributes for the object.
    """

    def __init__(self, unitcell, atoms, **kwargs):
        self.atoms = []
        self.set_atoms(atoms)
        self.set_unitcell(unitcell)
        self.__dict__.update(kwargs)

    # Models and cells are equal if they are the same object. In all older versions two of them were never equal, so
    # each was its own key of a dictionary. If the values counted then the results of two models in a dictionary could
    # replace each other, also for models which differ in nh or in the exchange, and a model which changes would lose
    # its entry.

    def __neq__(self, other):
        """Return True for another object. This is an old name which Python does not use."""
        return self != other

    def __repr__(self):
        """Return the atoms and the unit cell."""
        return "Model(atoms=%s, unitcell=%s)" % (self.atoms, self.unitcell)

    def _nineq_atoms(self):
        """Return the number of atom types, and for each name of an element a dictionary with its atoms and numbers."""
        nineq_atoms = 0
        element_dict = {}
        atom_dict = {}
        # loop through atom list, testing each element for duplicates
        # get list of elements
        elements = set([atom.name for atom in self.atoms])
        for element in elements:
            atoms = [atom for atom in self.atoms if atom.name == element]
            n_atoms = len(set(atoms))
            nineq_atoms += n_atoms
            atom_dict = {
                "nineq_atoms": n_atoms,
                "n_atoms": len(atoms),
                "atom_list": atoms,
            }
            element_dict[element] = atom_dict
        return nineq_atoms, element_dict

    def add_atom(self, element, position, **kwargs):
        """
        Add an atom to the model.

        Parameters
        ----------
        element : str or int
            Either an element name, symbol or atomic number.
        position : list(float) or ndarray
            The position x, y, z of the atom in Angstroms.
        **kwargs : dict, optional
            The options of :class:`Atom`.
        """
        self.atoms.append(Atom(element, position, **kwargs))

    def check_coordinates(self):
        """
        Check that no two atoms of the model have the same coordinates.

        Only equal numbers count. For distances see :func:`check_cluster_file`.

        Raises
        ------
        CoordinatesError
            If two atoms have the same coordinates.
        """
        positions = [str(atom.coordinates) for atom in self.atoms]
        info = ""
        for position in {position for position in positions if positions.count(position) > 1}:
            for i, atom in enumerate([atom for atom in self.atoms if str(atom.coordinates) == position]):
                info += "%s, coordinates=%s, index=%i\n" % (
                    str(atom),
                    atom.coordinates,
                    i,
                )
        if len(set(positions)) < len(self.atoms):
            raise CoordinatesError("Not every atom position in model is unique!\n%s\n" % info)

    @property
    def name(self):
        """The name of the model."""
        return getattr(self, "_name", "")

    @name.setter
    def name(self, name):
        """Set the name of the model."""
        self._name = str(name) if not isinstance(name, str) else name

    @property
    def elements(self):
        """The set of the elements in the model."""
        return {atom.element for atom in self.atoms}

    @property
    def atoms(self):
        """The list of the atoms in the model."""
        if not hasattr(self, "_atoms"):
            self._atoms = []
        return self._atoms

    @atoms.setter
    def atoms(self, atoms):
        """Set the atoms. Objects in the list which are not of the class Atom are left out."""
        if isinstance(atoms, list):
            self._atoms = [atom for atom in atoms if isinstance(atom, Atom)]
        else:
            raise TypeError

    @property
    def unique_atoms(self):
        """
        One atom of each type in the order of the model.

        The Fortran programs identify the types by their position, so all files need the same order.
        """
        types = set()
        return [atom for atom in self.atoms if not (atom in types or types.add(atom))]

    def label_types(self):
        """Give each atom type its own tag, because the files of the types are identified by it."""
        atom_types = self.unique_atoms
        tags = [atom_type.tag for atom_type in atom_types]
        for index, atom_type in enumerate(atom_types):
            if tags[index] in tags[:index]:
                tags[index] = _unused_tag(tags[index], tags)
                for atom in [other for other in self.atoms if other == atom_type]:
                    atom.tag = tags[index]

    def set_atoms(self, atoms):
        """
        Set the atoms of the model.

        Parameters
        ----------
        atoms : list of Atom
            The atoms in the unit cell. Other objects in the list are left out.

        Raises
        ------
        TypeError
            If it is not a list.
        """
        self.atoms = atoms

    def set_unitcell(self, unitcell):
        """
        Set the unit cell of the model.

        Parameters
        ----------
        unitcell : Unitcell
            An instance of the Unitcell class.

        Raises
        ------
        TypeError
            If it is not a Unitcell.
        """
        if isinstance(unitcell, Unitcell):
            self.unitcell = unitcell
        else:
            raise TypeError


def _fit_into_file(basis, sites, scale):
    """
    Return the unit of length, the basis vectors and the sites for a cluster file.

    The file has eight columns with four decimals for a number in this unit, so the numbers must be between -9.9999 and
    99.9999. If they are not, the vectors point to positive coordinates and the atoms are moved into one unit cell. This
    is the same crystal. The rounding is a small strain. It is large for oblique vectors, for example those of the
    surface (29 1 1), where a layer has a height of 0.1 Angstroms and a vector has a length of 37 Angstroms. The unit is
    smaller then.
    """
    cell, places = np.array(basis, dtype=float), np.array(sites, dtype=float).reshape(-1, 3)

    def fits(unit):
        numbers = np.vstack([cell, places]) / unit
        return numbers.min() > -9.99995 and numbers.max() < 99.99995

    def strain(unit):
        rounding = np.round(cell / unit, 4) * unit - cell
        return np.linalg.norm(np.dot(np.linalg.inv(cell), rounding), 2)

    possible = abs(np.linalg.det(cell)) > 1e-6  # else check_cluster_file has a message
    if possible and not (fits(scale) and strain(scale) < 1e-3):
        cell[cell.max(axis=1) < -cell.min(axis=1)] *= -1
        places -= np.dot(np.floor(np.dot(places, np.linalg.inv(cell)) + 1e-3), cell)
        while strain(scale) > 1e-3 and fits(scale / 2):
            scale /= 2.0
    if not fits(scale) or (possible and strain(scale) > 5e-3):
        raise ValueError(
            "The basis vectors %s are too long or too oblique for the input file of the muffin-tin program. Use short "
            "vectors, for example a2 and a3 without multiples of a1" % (cell.tolist(),)
        )
    return scale, cell.tolist(), places.tolist()


def lmax_from_tag(tag):
    """
    Return the highest l in the name of an atom type.

    Parameters
    ----------
    tag : str
        The name, for example Ni_+2_lmax5.

    Returns
    -------
    int or None
        The number behind '_lmax', for example 5, or None if there is none.

    Raises
    ------
    ValueError
        If the number is not between 1 and 18.
    """
    number = re.search(r"_lmax(\d+)", os.path.basename(str(tag)).lower())
    if number and not 1 <= int(number.group(1)) <= 18:
        raise ValueError("The highest l in the name '%s' is not between 1 and 18" % tag)
    return int(number.group(1)) if number else None


def _numbers_comment(atom):
    """Return the comment behind the numbers of an atom type in the cluster file."""
    valence = libphsh.crystal.ADDED_ELECTRONS + " (-valence)" if atom.valence else "valence"
    return "# number of these atoms, Z, %s, radius in Bohr radii\n" % valence


def _format_charge(charge):
    """Return the nuclear charge with seven characters for a cluster file, also if it is 100 or more."""
    return ("%7.4f" if charge < 99.99995 else "%7.3f") % charge


def _check_numbers(atoms, nh, exchange):
    """Raise a ValueError for numbers which are not possible. Fortran calculates with them without a message."""
    if not 0.0 <= exchange < float("inf"):  # also not true for NaN
        raise ValueError("The exchange term alpha must be a number from 0, not %s" % exchange)
    if nh < 0 or (nh == 0 and len(set(atoms)) > 1):
        raise ValueError(
            "The muffin-tin zero needs nh above 0, not %i. Only with one type of atoms nh can be 0 (spherical average)"
            % nh
        )
    for atom in atoms:
        if not np.all(np.isfinite([float(atom.valence)] + [float(number) for number in atom.coordinates])):
            raise ValueError(
                "The valence and the coordinates of '%s' must be finite numbers, not %s and %s"
                % (atom.tag, atom.valence, list(atom.coordinates))
            )
        if not 0.0 < float("%.4f" % (atom.radius / 0.529)) < float("inf"):  # as in the file
            raise ValueError("The muffin-tin radius of '%s' must be above zero, not %s" % (atom.tag, atom.radius))


def check_cluster_file(filename):
    """
    Check the distances of the atoms in an input file for the muffin-tin potential, with all periodic images.

    The shortest bonds between other atoms than hydrogen are about 1.1 Angstroms long (N2 and CO). Bonds of hydrogen are
    longer than 0.7 Angstroms. Shorter distances mean that the unit cell or the coordinates are wrong.
    There is a warning if the muffin-tin spheres overlap or if the cell is not neutral, because the potential is not
    defined for these cases.

    Parameters
    ----------
    filename : str
        The path of the file, as from :meth:`MTZ_model.gen_input`.

    Raises
    ------
    CoordinatesError
        If two atoms are closer than 1 Angstrom, or closer than 0.5 Angstroms and one of them is hydrogen. Also if the
        unit cell has no volume.
    ValueError
        If a number is not possible, for example a radius of zero.
    """
    cluster = MTZ_model(Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    cluster._load_input_file(filename)
    _check_model(cluster, filename)


def _check_model(cluster, filename):
    """Do the work of check_cluster_file() for a model. `filename` is its name in the messages."""
    _check_numbers(cluster.atoms, cluster.nh, cluster.exchange)
    cell = np.array(cluster.unitcell.basis)
    if abs(np.linalg.det(cell)) < 1e-6:
        raise CoordinatesError("The unit cell in '%s' has no volume" % filename)
    charge = sum(atom.valence for atom in cluster.atoms)
    if abs(charge) > 5e-5 * len(cluster.atoms) + 1e-9:  # not for valences which are rounded to four decimals
        warnings.warn(
            "The charge of the unit cell in '%s' is %+.4f, but the unit cell must be neutral. The phase shifts of a "
            "charged slab depend on the empty space between the slabs" % (filename, charge),
            stacklevel=3,
        )
    inverse = np.linalg.inv(cell)
    overlaps = {}

    for i, atom in enumerate(cluster.atoms):
        for j, other in enumerate(cluster.atoms[i:], i):
            limit = 0.5 if 1 in (atom.Z, other.Z) else 1.0
            radii = atom.radius + other.radius
            distance = _shortest_distance(atom, other, cell, inverse, max(limit, radii))
            if distance < limit:
                raise CoordinatesError(
                    "The atoms %i (%s) and %i (%s) in '%s' are only %.2f Angstroms apart, or their periodic images. "
                    "Check the unit cell and the coordinates" % (i + 1, atom.tag, j + 1, other.tag, filename, distance)
                )
            if radii - distance > 0.02:  # not for touching spheres with rounded numbers
                tags = " and ".join(sorted([atom.tag, other.tag]))
                overlaps[tags] = max(radii - distance, overlaps.get(tags, 0.0))

    if overlaps:
        warnings.warn(
            "The muffin-tin spheres in '%s' overlap: %s"
            % (filename, ", ".join("%s by %.2f Angstroms" % overlap for overlap in sorted(overlaps.items()))),
            stacklevel=3,
        )


def _shortest_distance(atom, other, cell, inverse, limit):
    """Return the shortest distance between two atoms or their images, or 'limit' if it is not shorter."""
    difference = np.array(other.coordinates) - np.array(atom.coordinates)
    # these numbers of cells can bring the atoms closer than the limit
    reach = limit * np.sqrt((inverse**2).sum(axis=0))
    centre = -np.dot(difference, inverse)
    moves = [range(int(ceil(c - r)), int(floor(c + r)) + 1) for c, r in zip(centre, reach)]
    distances = [
        np.linalg.norm(difference + np.dot(move, cell)) for move in product(*moves) if atom is not other or any(move)
    ]
    return min(distances + [limit])


class MTZ_model(Model):
    """
    A crystal or a slab for the muffin-tin program of Barbieri and Van Hove.

    Parameters
    ----------
    unitcell : Unitcell
        An instance of the Unitcell class.
    atoms : list of Atom
        The atoms in the unit cell. Other objects in the list are left out.
    **kwargs : dict, optional
        These options. Any other name becomes an attribute.

        nh : int
            The muffin-tin zero is the mean of the potential at about 64 nh^3 points,
            which fill the unit cell evenly (default: 10). The points between
            the muffin-tin spheres count. The error was below 0.001 Ry for nh = 10
            in all tested crystals, and the info file has an estimate.
        exchange : float
            The factor alpha of the exchange (default: 0.72).
        nform : int
            The program for the phase shifts: 0 is phsh2cav, 1 is phsh2wil and 2 is phsh2rel. The last one is
            relativistic and the usual one for CLEED. For names such as 'rel' use :meth:`set_nform`.
    """

    def __init__(self, unitcell, atoms, **kwargs):
        self.atoms = []
        self.set_atoms(atoms)
        self.set_unitcell(unitcell)
        self.set_exchange(0.72)
        self.exchange_given = "exchange" in kwargs  # False for the default
        self.set_nh(10)
        self.mtz = None
        self.__dict__.update(kwargs)

    def set_nh(self, nh):
        """
        Set the number for the mesh of the muffin-tin zero.

        Parameters
        ----------
        nh : int
            The mean is from about 64 nh^3 points.
        """
        self.nh = int(nh)  # check this is not float

    def set_exchange(self, alpha):
        """
        Set the factor alpha of the exchange.

        Parameters
        ----------
        alpha : float
            The factor. A value which is not a number changes nothing.
        """
        try:
            self.exchange = float(alpha)
            self.exchange_given = True
        except (TypeError, ValueError):
            return

    def set_nform(self, nform):
        """
        Set the program for the phase shifts.

        Parameters
        ----------
        nform : int or str
            One of these. Another value changes nothing.

            - 0 or "cav" is the program phsh2cav of the Cavendish Laboratory.
            - 1 or "wil" is the program phsh2wil of A. R. Williams.
            - 2 or "rel" is the relativistic program phsh2rel.
        """
        try:
            if isinstance(nform, int):
                if nform >= 0 and nform <= 2:
                    self.nform = nform
            elif isinstance(nform, str):
                if nform == "cav":
                    self.nform = 0
                elif nform == "wil":
                    self.nform = 1
                elif nform == "rel":
                    self.nform = 2
                elif nform in ["0", "1", "2"]:
                    self.nform = int(nform)
        except Exception as exc:
            raise TypeError(str(exc)) from exc

    def set_slab_c(self, c):
        """
        Set the attribute `c`. It does not change the input file, which has the vectors of the unit cell.

        To change the distance of the slabs, set a unit cell with another third vector.

        Parameters
        ----------
        c : float
            The height in Angstroms. A value which is not a number changes nothing.
        """
        try:
            self.c = float(c)
            self._c = self.c / 0.529
        except (TypeError, ValueError):
            return

    def _load_input_file(self, filename):
        """Load a cluster file and update the attributes. All lengths are in Angstroms then."""
        filename = find_file(filename)

        try:
            with open(filename) as f:
                self.header = f.readline()
                a = float(f.readline().split("#")[0].split()[0]) * 0.529
                a1 = [t(s) for (t, s) in zip((float, float, float), f.readline().split("#")[0].split()[:3])]
                a2 = [t(s) for (t, s) in zip((float, float, float), f.readline().split("#")[0].split()[:3])]
                a3 = [t(s) for (t, s) in zip((float, float, float), f.readline().split("#")[0].split()[:3])]
                basis = [[a * number for number in vector] for vector in (a1, a2, a3)]  # the file has units of a
                self.set_unitcell(Unitcell(a, np.linalg.norm(basis[2]), basis))
                self.nineq_atoms = int(f.readline().split("#")[0].split()[0])

                self.atoms = []
                tags = []
                line = f.readline().split("#")[0]
                while line.split()[0].isalpha():
                    # each block is one atom type, also with the same tag as another block
                    tags.append(_unused_tag(line.split()[1], tags))
                    n, Z, val, rad = [
                        t(s)
                        for (t, s) in zip(
                            (int, float, float, float),
                            f.readline().split("#")[0].split()[:4],
                        )
                    ]

                    # some examples have names such as GOLDxxx, and the programs only use the number of protons
                    element = line.split()[0].capitalize()
                    element = element if element in elements.ELEMENTS else int(Z)

                    for _ in range(n):
                        position = [a * float(number) for number in f.readline().split("#")[0].split()[:3]]

                        atom = Atom(
                            element,
                            coordinates=position,
                            tag=tags[-1],
                            valence=0.0 - val,  # the program counts added electrons
                            radius=0.529 * rad,  # the file has Bohr radii
                            Z=int(Z),
                        )

                        self.atoms.append(atom)
                    line = f.readline().split("#")[0]

                # print(line)
                self.set_nform(line.split()[0])
                self.set_exchange(f.readline().split("#")[0].split()[0])
                self.set_nh(f.readline().split("#")[0].split()[0])

        except OSError as err:
            raise OSError("cannot read '%s'" % filename) from err

        except ValueError as err:
            raise ValueError("malformatted input in '%s'" % filename) from err

        for atom in self.atoms:  # the file has no other place for this number
            if lmax_from_tag(atom.tag):
                atom.lmax = lmax_from_tag(atom.tag)

    def load_from_file(self, filename):
        """
        Load an input file and replace the unit cell, the atoms and the settings of this model.

        It can be a file of CLEED or a cluster file for the muffin-tin program. All lengths are in Angstroms, also the
        vectors of the cell and the positions of the atoms. The atoms get the usual sign of the valence, which is the
        opposite of the sign in a cluster file. There is a warning for a cluster file which is not from
        :meth:`gen_input`.

        Parameters
        ----------
        filename : str
            The path of the file. Wildcards and variables are possible, the first file counts.

        Raises
        ------
        OSError
            If the file cannot be read.
        ValueError
            If a line of the file is not valid.
        """
        from phaseshifts.leed import Converter, CLEEDInputValidator

        filename = find_file(filename)
        if CLEEDInputValidator.is_cleed_file(filename):
            cleed_model = Converter.import_CLEED(filename)
            self.__dict__.update(cleed_model.__dict__)
            return
        self._load_input_file(filename)
        with open(filename, encoding="latin-1") as f:
            for message in libphsh.crystal.sign_warning(f.read(), [atom.valence for atom in self.atoms]):
                warnings.warn(message, stacklevel=2)

    def create_atorbs(self, **kwargs):
        """
        Write the input files of the atoms and calculate their densities.

        The files are in the folder 'Atorb' in the output folder: 'atorb_<symbol>.i' is the input and 'at_<symbol>.i'
        the density. A file which is there already is used again.

        Parameters
        ----------
        **kwargs : dict, optional
            One of these options:

            output_dir : str
                The output folder (default: the current folder).
            library_dir : str
                The output folder if there is no `output_dir`, for example one with densities from earlier calculations.

        Returns
        -------
        dict
            'atorb_files' is the list of the input files and 'at_files' the list of the densities.

        Raises
        ------
        phaseshifts.bvh.ProgramsNotInstalled
            If a density is missing and the programs are not installed.
        """
        # check output path
        if "output_dir" in kwargs:
            output_dir = kwargs["output_dir"]
        else:
            if "library_dir" in kwargs:
                output_dir = kwargs["library_dir"]
            else:
                output_dir = os.path.abspath(".")

        atorb_files = []
        at_files = []

        # generate input files for atomic orbitals and charge densities
        for element in set([str(atom.element.symbol) for atom in self.atoms]):
            os.makedirs(os.path.join(output_dir, "Atorb"), exist_ok=True)
            atorb_file = os.path.join(output_dir, "Atorb", "atorb_%s.i" % element)
            if not os.path.isfile(atorb_file):  # create new atorb input file
                atorb_file = atorb.Atorb.gen_input(element, filename=atorb_file)

            at_file = os.path.join(output_dir, "Atorb", "at_" + element + ".i")
            if not os.path.isfile(at_file):
                at_file = atorb.Atorb.calculate_Q_density(
                    input=atorb_file, output_dir=os.path.join(output_dir, "Atorb")
                )

            # update lists
            atorb_files.append(atorb_file)
            at_files.append(at_file)

        return {"atorb_files": atorb_files, "at_files": at_files}

    def gen_atomic(self, **kwargs):
        """
        Write the densities of all atom types into one file, one behind the other.

        Parameters
        ----------
        **kwargs : dict, optional
            These options:

            input_dir : str
                The folder with the files at_<symbol>.i (default: the current folder).
            input_files : list of str
                The files with the densities, one for each atom type in the order of the cluster file. By default they
                are the files at_<symbol>.i of the atoms in the model.
            output_file : str
                The path of the new file (default: 'atomic.i').

        Returns
        -------
        str
            The absolute path of the new file.

        Raises
        ------
        OSError
            If the input folder or one of the files does not exist.
        ValueError
            If the output file is one of the input files.
        """
        # input
        if "input_dir" in kwargs:
            input_dir = os.path.abspath(find_file(kwargs["input_dir"]))
        else:
            input_dir = os.path.abspath(".")

        if os.path.isfile(input_dir):
            input_dir = os.path.dirname(input_dir)

        if not os.path.isdir(input_dir):
            raise OSError("'%s' is not a valid input directory - " "does not exist!" % input_dir)

        # output filename
        if "output_file" in kwargs:
            output_file = os.path.abspath(kwargs["output_file"])
        else:
            output_file = os.path.abspath("atomic.i")

        # get list of input
        if "input_files" in kwargs:
            files = kwargs["input_files"]
        else:  # assume using atoms from model
            files = [os.path.join(input_dir, "at_" + atom.element.symbol + ".i") for atom in self.unique_atoms]

        # read all densities before the first line is written
        densities = []
        for input_file in files:
            if input_file is None or not os.path.isfile(str(input_file)):
                raise OSError("Radial charge density file " "'%s' does not exist!" % input_file)
            if same_file(str(input_file), output_file):
                raise ValueError("The output file '%s' is also an input file" % output_file)
            with open(input_file) as infile:
                densities.append(infile.read())

        write_text(output_file, "".join(densities))
        self._densities = {output_file: [str(name) for name in files]}  # for the messages about them
        return output_file

    def _sources(self, atomic_file):
        """Return the files from which gen_atomic made this one, or nothing if one of them is different now."""
        files = getattr(self, "_densities", {}).get(atomic_file, [])
        try:
            texts = []
            for name in [atomic_file] + files:
                with open(name) as handle:
                    texts.append(handle.read())
        except (OSError, ValueError):
            return []
        return files if texts[0] == "".join(texts[1:]) else []

    def get_MTZ(self, filename):
        """
        Read the muffin-tin zero from a file into the attribute `mtz`.

        Parameters
        ----------
        filename : str
            The path of a file with the number in Rydberg in its first line, as from :meth:`calculate_MTZ`.

        Raises
        ------
        OSError
            If the file cannot be read.
        ValueError
            If the line is not a number.
        """
        try:
            with open(filename) as f:
                self.mtz = float([line for line in f][0])  # read first line
        except OSError as err:
            raise OSError("cannot read '%s'" % filename) from err

    def calculate_MTZ(self, mtz_string="", **kwargs):
        """
        Calculate the muffin-tin potentials and the muffin-tin zero for a cluster file.

        The attribute `mtz` gets the muffin-tin zero in Rydberg. With the output file NAME.i there are also
        NAME_mufftin.d with the potentials and NAME_info.txt with the details. An old output file gets the ending
        '.bak'.

        Parameters
        ----------
        mtz_string : str or float
            The muffin-tin zero of the bulk in Rydberg, for a slab. Best is the number ``mtz`` of the model of the bulk.
        **kwargs : dict, optional
            These options:

            cluster_file : str
                The path of the cluster file for the bulk or for the slab (default: 'cluster.i').
            atomic_file : str
                The path of the file with the densities, see :meth:`gen_atomic`. By default the densities are calculated
                in the folder of the cluster file.
            slab : bool
                True for a slab. The default is a bulk calculation.
            output_file : str
                The path of the file for the muffin-tin zero (default: 'mtz.i' with the option `slab`, else 'bmtz.i').

        Returns
        -------
        str
            The path of the output file.

        Raises
        ------
        OSError
            If an input file does not exist or a file cannot be written.
        phaseshifts.bvh.ProgramError
            If the calculation has no result.
        phaseshifts.bvh.ProgramsNotInstalled
            If the programs are not installed.
        """
        # check to see if cluster input exists
        if "cluster_file" in kwargs:
            cluster_file = os.path.abspath(find_file(kwargs["cluster_file"]))
        else:
            cluster_file = os.path.abspath("cluster.i")

        if not os.path.isfile(cluster_file):
            raise OSError("MTZ cluster file '%s' does not exist!" % cluster_file)

        if not os.access(os.path.dirname(cluster_file), os.W_OK) and "atomic_file" not in kwargs:
            raise OSError("Do not have write access to '%s'" % os.path.dirname(cluster_file))

        # determine type of calculation - bulk or slab
        if "slab" in kwargs:
            slab = bool(kwargs["slab"])
            fid = "mtz"
        else:
            slab = False
            fid = "bmtz"
            mtz_string = ""

        output_file = os.path.abspath(kwargs["output_file"]) if "output_file" in kwargs else "%s.i" % fid
        base = os.path.splitext(output_file)[0]
        mufftin_file, info_file, copy_file = base + "_mufftin.d", base + "_info.txt", output_file + ".bak"

        atomic_file = os.path.abspath(kwargs.get("atomic_file") or base + "_atomic.i")
        if "atomic_file" in kwargs and not os.path.isfile(atomic_file):
            raise OSError("Appended radial charge densities file '%s' does not exist!" % atomic_file)

        folder = os.path.dirname(cluster_file)
        inputs, outputs = [cluster_file], [mufftin_file, output_file, info_file]
        if "atomic_file" in kwargs:
            inputs.append(atomic_file)
        else:
            names = ["%s_%s.i" % (start, atom.element.symbol) for atom in self.atoms for start in ("at", "atorb")]
            inputs += [os.path.join(folder, "Atorb", name) for name in names]
        os.makedirs(os.path.dirname(output_file) or os.curdir, exist_ok=True)
        _check_outputs(inputs, outputs + [copy_file] + ([] if "atomic_file" in kwargs else [atomic_file]))
        if "atomic_file" not in kwargs:  # generate on the fly
            self.create_atorbs(output_dir=folder)
            self.gen_atomic(input_dir=os.path.join(folder, "Atorb"), output_file=atomic_file)

        # call cavpot routine. The new files and the copy of the old result take their places together
        place = tempfile.mkdtemp(prefix="phaseshifts-")
        try:
            new_files = [os.path.join(place, name) for name in ("mufftin.d", "mtz.i", "info.txt")]
            files = self._sources(atomic_file)
            names = {"_densities": files} if files else {}
            mtz = libphsh.cavpot(mtz_string, int(slab), atomic_file, cluster_file, *new_files, **names)
            copies = [(new, name) for new, name in zip(new_files, outputs) if os.path.isfile(new)]
            if os.path.isfile(output_file):  # the first one, because in a read-only folder each file is written at once
                copies.insert(0, (output_file, copy_file))
            replace_files([(name, partial(shutil.copyfile, source)) for source, name in copies])
            self.mtz = mtz
        finally:
            shutil.rmtree(place, ignore_errors=True)

        # check to see if new file has been written
        if not os.path.isfile(output_file):
            raise OSError("Failed to write muffin-tin potential file '%s'" % output_file)

        return output_file

    @staticmethod
    def give_warnings(info_file):
        """
        Give the warnings of a Fortran program to the user.

        Parameters
        ----------
        info_file : str
            The file with the details from the program. Nothing happens if it does not exist.

        Raises
        ------
        ValueError
            If the file has the message of an error.
        """
        if not os.path.isfile(info_file):
            return
        with open(info_file, encoding="latin-1") as f:
            messages = [" ".join(line.split()) for line in f if line.startswith((" WARNING: ", " ERROR: "))]
        for message in messages:
            if message.startswith("ERROR: "):
                raise ValueError(message[7:])
            warnings.warn(message[9:], stacklevel=2)

    def gen_input(self, **kwargs):
        """
        Write the cluster file for the muffin-tin program.

        Parameters
        ----------
        **kwargs : dict, optional
            These options:

            filename : str
                The path of the new file. The default is 'cluster.i', or 'cluster_bulk.i' and 'cluster_slab.i' with
                `bulk`.
            header : str
                The first line of the file.
            bulk : bool
                Only for the name of the file: whether this is the bulk or the slab.
            pos_check : bool
                If true, atoms with the same coordinates are an error.
            nform : int or str
                The program for the phase shifts, see :meth:`set_nform` (default: 2).
            exchange : float
                The factor alpha of the exchange (default: 0.72).
            nh : int
                The number for the mesh of the muffin-tin zero, see :meth:`set_nh` (default: 10).
            nineq_atoms : int
                The number of atom types in the file. By default they are counted.

        Raises
        ------
        CoordinatesError
            If atoms have the same coordinates and `pos_check` is true.
        ValueError
            If a number is not possible, for example a radius of zero, or if the unit cell does not fit into the file.

        Notes
        -----
        The atoms of the model are not changed. Atom types with the same tag
        get different tags in the file. Call label_types before, if the model
        needs these tags too.
        """
        # work with copies, the atoms can belong to the caller or to another model
        atoms, self.atoms = self.atoms, deepcopy(self.atoms)
        try:
            self.label_types()
            self._write_input(**kwargs)
        finally:
            self.atoms = atoms

    def _write_input(self, **kwargs):
        """Write the file for gen_input. This changes the atoms of the model."""
        # get file header - should be single line (force if not)
        if "header" in kwargs:
            header = kwargs["header"].replace("\n", " ").replace("\r", "")
        else:
            header = "MTZ cluster input file"

        if "bulk" in kwargs:
            if kwargs["bulk"]:
                fid = "_bulk"
            else:
                fid = "_slab"
        else:
            fid = ""

        if "nform" in kwargs:
            self.set_nform(kwargs["nform"])
        elif not hasattr(self, "nform"):
            self.nform = 2  # rel

        if "exchange" in kwargs:
            self.set_exchange(kwargs["exchange"])
        elif not isinstance(self.exchange, float):
            self.set_exchange(0.72)

        if "nh" in kwargs:
            self.set_nh(kwargs["nh"])
        elif not isinstance(self.nh, int):
            self.set_nh(10)

        # get filename or make educated guess
        if "filename" in kwargs:
            filename = kwargs["filename"]
        else:
            filename = "cluster%s.i" % fid

        # determine if coordinate duplicates
        if kwargs.get("pos_check"):
            self.check_coordinates()

        _check_numbers(self.atoms, self.nh, self.exchange)

        # auto-generate file
        a, basis, sites = _fit_into_file(
            self.unitcell.basis, [atom.coordinates for atom in self.atoms], float(self.unitcell._a) * 0.529
        )
        for atom, site in zip(self.atoms, sites):
            atom.set_coordinates(site)
        with io.StringIO() as f:
            f.write(header + "\n")
            f.write(str(" %7.4f" % (a / 0.529)).ljust(33) + "# a lattice parameter distance in Bohr radii\n")
            f.write(
                str(
                    " %7.4f %7.4f %7.4f"
                    % (
                        basis[0][0] / a,
                        basis[0][1] / a,
                        basis[0][2] / a,
                    )
                ).ljust(33)
                + "# vectors of the unit cell in units of a\n"
            )
            f.write(
                str(
                    " %7.4f %7.4f %7.4f"
                    % (
                        basis[1][0] / a,
                        basis[1][1] / a,
                        basis[1][2] / a,
                    )
                ).ljust(33)
                + "\n"
            )
            f.write(
                str(
                    " %7.4f %7.4f %7.4f"
                    % (
                        basis[2][0] / a,
                        basis[2][1] / a,
                        basis[2][2] / a,
                    )
                ).ljust(33)
                + "# the last one gives the height of the cell\n"
            )

            nineq_atoms = kwargs.get("nineq_atoms")
            nineq_atoms = len(set(self.atoms)) if nineq_atoms is None else int(nineq_atoms)
            f.write(str("%4i" % nineq_atoms).ljust(33) + "# groups of equivalent atoms\n")

            for atom in self.unique_atoms:
                equal_atoms = [other for other in self.atoms if other == atom]
                f.write("{0} {1}".format(atom.element.name.capitalize(), atom.tag).ljust(33) + "# element, name tag\n")
                f.write(
                    str(
                        "%4i %s %7.4f %7.4f"
                        % (
                            len(equal_atoms),
                            _format_charge(atom.Z),
                            0.0 - atom.valence,
                            atom.radius / 0.529,
                        )
                    ).ljust(33)
                    + _numbers_comment(atom)
                )
                for equal_atom in equal_atoms:
                    f.write(
                        str(
                            " %7.4f %7.4f %7.4f"
                            % (
                                equal_atom.coordinates[0] / a,
                                equal_atom.coordinates[1] / a,
                                equal_atom.coordinates[2] / a,
                            )
                        ).ljust(33)
                        + "# position in units of a\n"
                    )

            f.write(str("%4i" % self.nform).ljust(33) + "# nform: 2 rel, 1 wil, 0 cav\n")
            f.write(str(" %7.4f" % self.exchange).ljust(33) + "# alpha of the exchange\n")
            f.write(str("%4i" % self.nh).ljust(33) + "# nh of the muffin-tin zero\n")
            write_text(filename, f.getvalue())

    def get_elements(self):
        """
        Return the names of the elements in the model.

        Returns
        -------
        set of str
            The names, for example 'Nickel'.
        """
        return set([atom.name for atom in self.atoms])
