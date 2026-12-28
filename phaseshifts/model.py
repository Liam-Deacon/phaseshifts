#!/usr/bin/env python
# encoding: utf-8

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
"""
**model.py**

Provides convenience functions for generating input and calculating
atomic charge densities for use with the Barbieri/Van Hove phase
shift calculation package.

"""

from __future__ import print_function
from __future__ import division

import errno
import io
import os
import re
import shutil
import tempfile
import warnings
from copy import deepcopy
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


class Atom(object):
    """
    Atom class for input into cluster model for muffin-tin potential
    calculations.
    """

    def __init__(self, element, coordinates=[0.0, 0.0, 0.0], **kwargs):
        """
        Constructor for Atom class.

        Parameters
        ----------

        element : str or int
            This is either the elemental symbol, name or atomic number.
        coordinates : list[float, float, float] or ndarray
            The position x, y, z in Angstroms.
        tag : str, optional
            Add a name tag to this element (useful if dealing with multiple
            atoms of the same element in a given model). Default is the
            symbol for that element - numeric ids may be appended in the model
            class.
        radius : float, optional
            The muffin-tin radius of the atom in Angstroms (default is to
            lookup 'atmrad' in the element dictionary).
        valence : int, optional
            The charge of the ion with the usual sign, for example 2 for Ni and -2 for O. The atom has so many
            electrons less than the neutral atom, which is the default. The cluster file has the opposite sign.
        occupancy : float, optional
            The fractional occupancy of the atom in the given site.

        """
        self.element = elements.ELEMENTS[element]
        self.coordinates = None  # dummy
        self.set_coordinates(coordinates)
        self.name = self.element.name.title()
        self.tag = self.element.symbol.title()
        self.Z = self.element.protons
        self.radius = self.element.atmrad
        self.valence = 0
        if "valence" in kwargs:
            if "radius" not in kwargs:
                # assume covrad for non-zero valency
                self.radius = self.element.covrad
        self.__dict__.update(kwargs)

    # checks whether two atoms are of the same type, i.e. have the same name, tag, radius and valence as in the hash
    def __eq__(self, other):
        return isinstance(other, Atom) and repr(self) == repr(other)

    # needed for Python 2
    def __ne__(self, other):
        return not self.__eq__(other)

    # reprinting of Atom object
    def __repr__(self):
        return str("Atom(%s, tag='%s', radius=%s, " "valence=%s)") % (
            self.name,
            self.tag,
            self.radius,
            self.valence,
        )

    # redefine hash method for checking uniqueness of class instance
    def __hash__(self):
        return hash(self.__repr__())

    # set the position of the atom in Angstroms
    def set_coordinates(self, coordinates):
        self.coordinates = coordinates
        self._coordinates = [r / 0.529 for r in coordinates]

    # set valence of atom
    def set_valence(self, valency):
        """Set the charge of the ion with the usual sign, for example 2 for Ni and -2 for O."""
        self.valence = float(valency)

    # set muffin-tin radius of atom
    def set_mufftin_radius(self, radius):
        """
        Sets the muffin-tin radius of the atom in Angstroms.
        """
        try:
            self.radius = float(radius)
            self._radius = self.radius / 0.529  # in Bohr radii
        except (TypeError, ValueError):
            return


class Unitcell(object):
    """
    Unitcell class
    """

    def __init__(self, a, c, matrix_3x3, **kwargs):
        """
        Constructor for the Unitcell class

        Parameters
        ----------
        a : float
            The in-plane lattice vector in Angstroms
        c : float
            The out-of-plane lattice vector in Angstroms. For cubic systems this
            will be equal to a.
        matrix_3x3: ndarray
            A 3x3 matrix describing the x,y,z construction of a,b,c basis vectors
            of the unitcell in Angstroms.
        alpha : float, optional
            Angle alpha in degrees.
        beta : float, optional
            Angle beta in degrees.
        gamma : float, optional
            Angle gamma in degrees.

        """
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

    # checks if two class instances are equal w.r.t. name, radius & valence
    def __eq__(self, other):
        if isinstance(other, Atom):
            return (
                self.a == other.a
                and self.c == other.c
                and self.alpha == other.alpha
                and self.beta == other.beta
                and self.gamma == other.gamma
            )
        else:
            return False

    # checks if two class instances are not equal w.r.t. name, radius & valence
    def __neq__(self, other):
        return not self.__eq__(other)

    # reprinting of class object
    def __repr__(self):
        return str("Unitcell(a=%s, c=%s, alpha=%s, beta=%s, gamma=%s, basis=%s)") % (
            self.a,
            self.c,
            self.alpha,
            self.beta,
            self.gamma,
            self.basis,
        )

    # redefine hash method for checking uniqueness of class instance
    def __hash__(self):
        return hash(self.__repr__())

    # set basis vectors from (3x3) matrix in Angstroms
    def set_vectors(self, m3x3):
        self.basis = m3x3

    # set a lattice parameter
    def set_a(self, a):
        """
        Set the magnitude of the in-plane lattice vector a in Angstroms.

        Parameters
        ----------
        a: float
            The magnitude of the in-plane lattice vector in Angstroms

        Notes
        -----
        To retrieve a in terms of Angstroms use 'unitcell.a', whereas the
        internal parameter 'unitcell._a' converts a into Bohr radii
        (1 Bohr = 0.529Å), which is used for the muffin-tin potential
        calculations in libphsh (CAVPOT subroutine).

        """
        self.a = float(a)
        self._a = self.a / 0.529  # (1 Bohr = 0.529Å)

    # set c lattice parameter
    def set_c(self, c):
        """
        Set the magnitude of the out-of-plane lattice vector c in Angstroms.

        Parameters
        ----------
        c : float
            The magnitude of the out-of-plane lattice vector in Angstroms

        Notes
        -----
        To retrieve c in terms of Angstroms use 'unitcell.c', whereas the
        internal parameter 'unitcell._c' converts c into Bohr radii
        (1 Bohr = 0.529Å), which is used for the muffin-tin potential
        calculations in libphsh (CAVPOT subroutine).

        """
        self.c = float(c)
        self._c = self.c / 0.529  # (1 Bohr = 0.529Å)

    # set angle alpha in degrees
    def set_alpha(self, alpha):
        self.alpha = float(alpha) % 360.0

    # set angle beta in degrees
    def set_beta(self, beta):
        self.beta = float(beta) % 360.0

    # set angle gamma in degrees
    def set_gamma(self, gamma):
        self.gamma = float(gamma) % 360.0


class CoordinatesError(Exception):
    """Coordinate exception to raise and log duplicate coordinates."""

    def __init__(self, msg):
        super(CoordinatesError).__init__(type(self))
        self.msg = "CoordinatesError: %s" % msg

    def __str__(self):
        return self.msg

    def __unicode__(self):
        return self.msg


class Model(object):
    """
    Generic model class.
    """

    def __init__(self, unitcell, atoms, **kwargs):
        """
        Constructor for Model class.

        Parameters
        ----------
        unitcell : Unitcell
            An instance of the Unitcell class.
        atoms : list
            Array of Atom class instances which constitute the model.

        """
        self.atoms = []
        self.set_atoms(atoms)
        self.set_unitcell(unitcell)
        self.__dict__.update(kwargs)

    # checks if two models are equal
    def __eq__(self, other):
        if isinstance(other, Atom):
            return self.atoms == other.atoms and self.unitcell == other.unitcell
        else:
            return False

    # checks if two models are not equal
    def __neq__(self, other):
        return not self.__eq__(other)

    # reprinting of Atom object
    def __repr__(self):
        return str("Model(atoms=%s, unitcell=%s)") % (self.atoms, self.unitcell)

    # redefine hash method for checking uniqueness of class instance
    def __hash__(self):
        return hash(self.__repr__())

    # estimate number of inequivalent atoms
    def _nineq_atoms(self):
        """
        Internal method for estimating the number of inequivalent atoms

        Returns
        -------
        nineq_atoms, element_dict : tuple
            nineq_atoms : The estimated number of inequivalent atoms based on
                the valence and radius of each atom.
            element_dict : a dictionary of each element in the atom list where
                each element contains an atom dictionary of 'nineq_atoms',
                'n_atoms' and a complete 'atom_list'

        Examples
        --------
        >>> C1 = Atom('C', [0, 0, 0])
        >>> Re1 = Atom('Re', [0, 0, 0], valence=2.0)
        >>> Re2 = Atom('Re', [0, 0, 0], radius=1)
        >>> uc = Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        >>> mtz = MTZ_model(uc, atoms=[C1, Re1, Re2])
        >>> print(mtz._nineq_atoms())
         (3, {'Carbon': {'n_atoms': 1, 'atom_list': [Atom(Carbon, tag='C',
         coordinates=[0, 0, 0], Z=6, radius=0.91, valence=0)], 'nineq_atoms':
         1,'nineq_atoms_list': set([Atom(Carbon, tag='C',
         coordinates=[0, 0, 0], Z=6, radius=0.91, valence=0)])}, 'Rhenium': {
         'n_atoms': 2, 'atom_list': [Atom(Rhenium, tag='Re',
         coordinates=[0, 0, 0], Z=75, radius=1.97, valence=2.0), Atom(Rhenium,
         tag='Re', coordinates=[0, 0, 0], Z=75, radius=1, valence=0)],
         'nineq_atoms': 2, 'nineq_atoms_list': set([Atom(Rhenium, tag='Re',
         coordinates=[0, 0, 0], Z=75, radius=1.97, valence=2.0),
         Atom(Rhenium, tag='Re', coordinates=[0, 0, 0], Z=75, radius=1,
         valence=0)])}})

        """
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
        Append an Atom instance to the model

        Parameters
        ----------
        element : str or int
            Either an element name, symbol or atomic number.
        position : list(float) or ndarray
            The position x, y, z of the atom in Angstroms.

        """
        self.atoms.append(Atom(element, position, **kwargs))

    def check_coordinates(self):
        """
        Check for duplicate coordinates of different atoms in model.

        Raises
        ------
        CoordinateError : exception
          If duplicate positions found.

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
        """Returns the model name"""
        return getattr(self, "_name", "")

    @name.setter
    def name(self, name):
        """Sets the name of the model"""
        self._name = str(name) if not isinstance(name, str) else name

    @property
    def elements(self):
        """Returns a list of unique elements within the model"""
        return {atom.element for atom in self.atoms}

    @property
    def atoms(self):
        """Returns a list of atoms within this model"""
        if not hasattr(self, "_atoms"):
            self._atoms = []
        return self._atoms

    @atoms.setter
    def atoms(self, atoms):
        """
        Set the atoms for the model.

        Parameters
        ----------
        atoms : list(Atoms)
            Array of Atom instances. Entries in the list which are
            not of type Atom will be ignored.

        Raises
        ------
        TypeError : exception
          If atoms parameter is not a list.

        """
        if isinstance(atoms, list):
            self._atoms = [atom for atom in atoms if isinstance(atom, Atom)]
        else:
            raise TypeError

    @property
    def unique_atoms(self):
        """Returns one atom of each type in the order of the model.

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
        """Set atoms via the property setter for backwards compatibility."""
        self.atoms = atoms

    def set_unitcell(self, unitcell):
        """
        Set the unitcell for the model

        Parameters
        ----------
        unitcell : Unitcell
            Instance of Unitcell class to set to model.

        Raises
        ------
        TypeError : exception
          If unitcell parameter is not a Unitcell.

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
    """Return the highest l in the name of an atom type, for example 5 for Ni_+2_lmax5, or None."""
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

    Raises
    ------
    CoordinatesError : exception
        If two atoms are closer than 1 Angstrom, or closer than 0.5 Angstroms and one of them is hydrogen.

    """
    cluster = MTZ_model(Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    cluster._load_input_file(filename)
    _check_numbers(cluster.atoms, cluster.nh, cluster.exchange)
    cell = np.array(cluster.unitcell.basis)
    if abs(np.linalg.det(cell)) < 1e-6:
        raise CoordinatesError("The unit cell in '%s' has no volume" % filename)
    charge = sum(atom.valence for atom in cluster.atoms)
    if abs(charge) > 5e-5 * len(cluster.atoms) + 1e-9:  # not for valences which are rounded to four decimals
        warnings.warn(
            "The charge of the unit cell in '%s' is %+.4f, but the unit cell must be neutral. The phase shifts of a "
            "charged slab depend on the empty space between the slabs" % (filename, charge)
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
            % (filename, ", ".join("%s by %.2f Angstroms" % overlap for overlap in sorted(overlaps.items())))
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
    Muffin-tin potential Model subclass for producing input file
    for muffin-tin calculations in the Barbieri/Van Hove phase
    shift calculation package.
    """

    def __init__(self, unitcell, atoms, **kwargs):
        """
        Constructor for Model class.

        Parameters
        ----------
        unitcell : Unitcell
            An instance of the Unitcell class.
        atoms : list
            Array of Atom class instances which constitute the model.
        nh : int, optional
            The muffin-tin zero is the mean of the potential at about 64 nh^3 points,
            which fill the unit cell evenly (default: 10). The points between
            the muffin-tin spheres count. The error was below 0.001 Ry for nh = 10
            in all tested crystals, and the info file has an estimate.
        exchange : float, optional
            Hartree type exchange term alpha (default: 0.7200).
        c : float, optional
            The height of the slab in Angstroms - if this is much larger
            than the bulk c distance then there will be a large vacuum
            and therefore should be used when calculating a thin slab
            rather than a bulk muffin-tin potential. Default is to lookup
            the out-of-plane basis vector bulk value.
        nform : int or str, optional
            The phase shift calculation type, which can be 0 or 'cav' for
            using the cavpot subroutine, 1 or 'wil' for using the William's
            method, and 2 or 'rel' for using relativistic calculations suitable
            for the CLEED package.

        """
        self.atoms = []
        self.set_atoms(atoms)
        self.set_unitcell(unitcell)
        self.set_exchange(0.72)
        self.set_nh(10)
        self.mtz = None
        self.__dict__.update(kwargs)

    def set_nh(self, nh):
        """Sets the parameter for the number of points for the muffin-tin zero, which is about 64 nh^3"""
        self.nh = int(nh)  # check this is not float

    def set_exchange(self, alpha):
        """Sets the alpha exchange term for muffin-tin calculation"""
        try:
            self.exchange = float(alpha)
        except (TypeError, ValueError):
            return

    # set form of muffin-tin calculation: 0=cav, 1=wil, 2=rel
    def set_nform(self, nform):
        """
        Sets form of muffin-tin calculation

        Parameters
        ----------
        nform : int or str
          This governs the type of calculation, where nform can be:

          **1.** "cav" or 0 - use Cavendish method

          **2.** "wil" or 1 - use William's method

          **3.** "rel" or 2 - Relativistic calculations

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
            raise TypeError(str(exc))  # pylint: disable=raise-missing-from

    def set_slab_c(self, c):
        """Set the maximum height of the slab in Angstroms.

        If this is much larger than the bulk c distance then there will be a
        large vacuum and therefore should be used when calculating a thin slab
        rather than a bulk muffin-tin potential.

        Examples
        --------
        For Re the bulk c distance is 2.76Å, whereas a possible slab c distance
        could be ~10Å.

        """
        try:
            self.c = float(c)
            self._c = self.c / 0.529
        except (TypeError, ValueError):
            return

    def _load_input_file(self, filename):
        """
        Load an cluster/slab input file and update the class instance variables. All lengths are in Angstroms then.

        Parameters
        ----------
        filename : str
            The path of the input file (e.g. cluster*.i or *slab*.i)

        Raises
        ------
        IOError : exception
          If the file cannot be read.
        TypeError : exception
          If a input line cannot be parsed correctly.

        """

        filename = find_file(filename)

        try:
            with open(filename, "r") as f:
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

                    for i in range(0, n):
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

        except IOError:
            raise IOError("cannot read '%s'" % filename)

        except ValueError:
            raise ValueError("malformatted input in '%s'" % filename)

        for atom in self.atoms:  # the file has no other place for this number
            if lmax_from_tag(atom.tag):
                atom.lmax = lmax_from_tag(atom.tag)

    def load_from_file(self, filename):
        """
        Load an input file and update the class instance variables. All lengths are in Angstroms, also the vectors of the
        cell and the positions of the atoms. The atoms get the usual sign of the valence, which is the opposite of the
        sign in a cluster file. There is a warning for a file which is not from
        :meth:`gen_input`.

        Parameters
        ----------
        filename : str
            The path of the input file (e.g. cluster*.i or *slab*.i)

        Raises
        ------
        IOError : exception
            If the file cannot be read.
        TypeError : exception
            If a input line cannot be parsed correctly.

        """

        from phaseshifts.leed import Converter, CLEEDInputValidator

        filename = find_file(filename)
        if CLEEDInputValidator.is_cleed_file(filename):
            cleed_model = Converter.import_CLEED(filename)
            self.__dict__.update(cleed_model.__dict__)
            return
        self._load_input_file(filename)
        with io.open(filename, encoding="latin-1") as f:
            for message in libphsh.crystal.sign_warning(f.read(), [atom.valence for atom in self.atoms]):
                warnings.warn(message)

    def create_atorbs(self, **kwargs):
        """
        Create Atorb input files for each element in model.

        Parameters
        ----------
        output_dir : str
            Path to output directory for files
        library_dir : str
            Path to library of input files. Use this if you've previously
            created input files for a given element as it doesn't need to
            recalculate the radial charge density every time - note this
            is also a workaround to allow precalculated files if your machine's
            output is drastically different from what is expected.
        config : dict
            See help(atorb.gen_input) for list of keywords and values.

        Returns
        -------
        output_files : dict
            Dictionary list of atorb*.i input files for the Atorb class to
            calculate the charge density from.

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
            if not os.path.isdir(os.path.join(output_dir, "Atorb")):
                try:
                    os.makedirs(os.path.join(output_dir, "Atorb"))
                except OSError as e:
                    # Only ignore "directory already exists" errors, re-raise others
                    if e.errno != getattr(errno, "EEXIST", 17):
                        raise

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
        Create atomic*.i input file for MTZ input based on model or
        list of files.

        Parameters
        ----------
        input_dir : str
            Input directory where at*.i files are kept.
        input_files : tuple
            List of input files to generate atomic input file from.
        output_file : str
            The filename of the resulting atomic*.i output file, which is
            simply a superimposed set of the radial charge densities from
            the individual input files.

        Returns
        -------
        output_file : str
            Returns the output file path string.

        Raises
        ------
        IOError : exception
            If either input directory or files do not exist.

        Notes
        -----
        If 'input_files' is not given then the default list of input files are
        inferred from the list of atoms in the model.

        """

        # input
        if "input_dir" in kwargs:
            input_dir = os.path.abspath(find_file(kwargs["input_dir"]))
        else:
            input_dir = os.path.abspath(".")

        if os.path.isfile(input_dir):
            input_dir = os.path.dirname(input_dir)

        if not os.path.isdir(input_dir):
            raise IOError("'%s' is not a valid input directory - " "does not exist!" % input_dir)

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
                raise IOError("Radial charge density file " "'%s' does not exist!" % input_file)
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
        except (IOError, ValueError):
            return []
        return files if texts[0] == "".join(texts[1:]) else []

    def get_MTZ(self, filename):
        """Retrieves muffin-tin potential from file"""
        try:
            with open(filename, "r") as f:
                self.mtz = float([line for line in f][0])  # read first line
        except IOError:
            raise IOError

    def calculate_MTZ(self, mtz_string="", **kwargs):
        """
        Calculate the muffin-tin potential (MTZ) for a given cluster file

        Parameters
        ----------
        mtz_string : str or float
            The muffin-tin zero of the bulk, for a slab. Best is the number ``mtz`` of the model of the bulk.
        atomic_file : str
            The path to the atomic input file. If this is omitted the default
            is generate one using the MTZ_model.gen_atomic() method.
        cluster_file : str
            The path to the cluster input file which may be a bulk or slab
            model.
        slab : int or bool
            Determines whether the MTZ calculation is for a slab model (True).
            The default is a bulk calculation.
        output : dict
            Dictionary with the muffin-tin potential 'mtz', and with 'output_file',
            the path to the MTZ output file.

        Returns
        -------
        output_files : list(str)
            Paths to the MTZ output file.

        """

        # check to see if cluster input exists
        if "cluster_file" in kwargs:
            cluster_file = os.path.abspath(find_file(kwargs["cluster_file"]))
        else:
            cluster_file = os.path.abspath("cluster.i")

        if not os.path.isfile(cluster_file):
            raise IOError("MTZ cluster file '%s' does not exist!" % cluster_file)

        if not os.access(os.path.dirname(cluster_file), os.W_OK) and "atomic_file" not in kwargs:
            raise IOError("Do not have write access to '%s'" % os.path.dirname(cluster_file))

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
            raise IOError("Appended radial charge densities file '%s' does not exist!" % atomic_file)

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
            raise IOError("Failed to write muffin-tin potential file '%s'" % output_file)

        return output_file

    @staticmethod
    def give_warnings(info_file):
        """Give the warnings of a Fortran program to the user, and raise a ValueError if it has no result."""
        if not os.path.isfile(info_file):
            return
        with io.open(info_file, encoding="latin-1") as f:
            messages = [" ".join(line.split()) for line in f if line.startswith((" WARNING: ", " ERROR: "))]
        for message in messages:
            if message.startswith("ERROR: "):
                raise ValueError(message[7:])
            warnings.warn(message[9:])

    def gen_input(self, **kwargs):
        """
        Generate input file for use in the Barbieri/Van Hove phase shift
        calculation package (phsh1 or libphsh)

        Parameters
        ----------
        filename : str
            The path of the generated file (e.g. 'cluster.i')
        header : str
            A file header string.
        bulk : bool
            Specify whether generated file is a bulk or slab model
        pos_check : bool
            If true, the positions of each atom will be checked and
            any duplicates will cause a CoordinateError to be raised.
        nform : int or str
            Choose calculation type from either:
              - Cavendish (0)
              - Williams (1)
              - Relativistic (2)
        exchange : float
            Hartree-Fock exchange term alpha.
        nh : int
            Term used to estimate the muffin-tin zero.

        Notes
        -----
        The atoms of the model are not changed. Atom types with the same tag
        get different tags in the file. Call label_types before, if the model
        needs these tags too.

        Raises
        ------
        CoordinatesError : exception
          if the model atoms have duplicate coordinates and the 'pos_check'
          kwarg is set to True.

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
        if "pos_check" in kwargs:
            if bool(kwargs["pos_check"]):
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

            # TODO: better nineq_atoms prediction
            try:
                nineq_atoms = int(kwargs["nineq_atoms"])
            except TypeError:
                nineq_atoms = self.nineq_atoms()[0]
            except KeyError:
                nineq_atoms = len(set(self.atoms))

            tags = []

            # check to see if nineq_atoms is estimated in code
            if isinstance(nineq_atoms, tuple):
                f.write(str("%4i" % nineq_atoms[0]).ljust(33) + "# groups of equivalent atoms\n")

                # now loop through each inequivalent atom and add to file
                elements_dict = nineq_atoms[1]
                for element in elements_dict:
                    atoms = elements_dict.get(element)["atom_list"]

                    # Loop through each inequivalent atom type
                    for ineq_atom in set(atoms):
                        # get list of atoms of this type
                        # i.e. same element, radius & valence
                        ineq_atoms = [atom for atom in atoms if atom == ineq_atom]
                        ineq_tags = {atom.tag for atom in ineq_atoms if atom.tag not in tags}

                        # select first unused tag from list
                        for tag in ineq_tags:
                            if tag not in tags:
                                ineq_atom.tag = tag
                                break

                        # avoid duplicate tags for different atoms
                        while ineq_atom.tag in tags:
                            number = "".join([ch for ch in ineq_atom.tag if ch.isdigit()])
                            try:
                                number = int(number)
                                number += 1
                            except ValueError:
                                number = 1
                            ineq_atom.tag = (
                                "".join([ch for ch in ineq_atom.tag if ch.isalpha() or ch in ["_", "-", "+"]])
                                + "_"
                                + str(number)
                            )

                        f.write(
                            "{0} {1}".format(ineq_atom.element.name.capitalize(), ineq_atom.tag).ljust(33)
                            + "# element, name tag\n"
                        )
                        f.write(
                            str(
                                "%4i %s %7.4f %7.4f"
                                % (
                                    len(ineq_atoms),
                                    _format_charge(ineq_atom.Z),
                                    0.0 - ineq_atom.valence,
                                    ineq_atom.radius / 0.529,
                                )
                            ).ljust(33)
                            + _numbers_comment(ineq_atom)
                        )

                        # write each inequivalent atom list to file
                        for atom in ineq_atoms:
                            f.write(
                                str(
                                    " %7.4f %7.4f %7.4f"
                                    % (
                                        atom.coordinates[0] / a,
                                        atom.coordinates[1] / a,
                                        atom.coordinates[2] / a,
                                    )
                                ).ljust(33)
                                + "# position in units of a\n"
                            )

            else:  # assume each element is an inequivalent atom
                f.write(str("%4i" % nineq_atoms).ljust(33) + "# groups of equivalent atoms\n")

                for atom in self.unique_atoms:
                    equal_atoms = [other for other in self.atoms if other == atom]
                    f.write(
                        "{0} {1}".format(atom.element.name.capitalize(), atom.tag).ljust(33) + "# element, name tag\n"
                    )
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
        """Return the unique elements in model"""
        return set([atom.name for atom in self.atoms])
