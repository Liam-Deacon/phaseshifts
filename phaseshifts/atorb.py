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
r"""
Input files and densities of free atoms.

This module provides a high-level Python interface for generating input files and
executing atomic structure calculations using the 'atorb' program (part of the
Barbieri/Van Hove LEED phase shift package).

The core functionality allows users to:

1.  Determine the ground-state electronic configuration of elements.
2.  Write input files for the program ``hartfock``.
3.  Calculate radial charge densities :math:`\rho(r)` by solving the
    Dirac-Fock (relativistic) or Hartree-Fock (non-relativistic) equations
    for a free atom.

These charge densities serve as the starting potential for calculating
scattering phase shifts in Low-Energy Electron Diffraction (LEED) and
photoelectron diffraction experiments.

:See: https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html

The input files are written without other programs. For the densities the program ``hartfock`` must be installed,
see the command ``phaseshifts fetch-bvh``.

"""

import contextlib
import os
import re
import shutil
import sys
import threading
from collections import OrderedDict
from configparser import ConfigParser
from functools import partial
from io import StringIO
from tempfile import mkdtemp
from typing import Literal, Optional

from phaseshifts import elements
from phaseshifts import elements as elements_module
from phaseshifts._compat import not_offered
from phaseshifts.utils import expand_filepath, replace_file, replace_files, write_text
from phaseshifts.validation.atorb import (
    AtorbElectron,
    AtorbInputModel,
    coerce_model,
    parse_relic,
    read_atorb_records,
    render_atorb_file,
    validate_atorb_file,
)

ElementBackendType = Literal["mendeleev", "elementy", "periodictable"]

try:
    import periodictable  # type: ignore [import-untyped]
except ImportError:
    periodictable = None

try:
    import elementy  # type: ignore [import-not-found]
except ImportError:
    elementy = None

try:
    import mendeleev  # type: ignore [import-not-found]
except ImportError:
    mendeleev = None  # Need to install mendeleev


# While a function of the caller runs, its folder is the current folder of all threads, so it runs alone.
_ONE_FUNCTION_OF_A_CALLER = threading.RLock()

eeasisss_hartfock = not_offered(
    "phaseshifts.atorb.eeasisss_hartfock",
    "EEASiSSS is not a part of this package. Use phaseshifts.atorb.Atorb.calculate_Q_density for densities of atoms, "
    "or for phase shifts --backend eeasisss --backend-mode native (the version of 2021, see: phaseshifts "
    "fetch-eeasisss) or --backend viperleed with an installed ViPErLEED.",
)

elements_dict = OrderedDict(
    [
        ("H", "Hydrogen"),
        ("He", "Helium"),
        ("Li", "Lithium"),
        ("Be", "Beryllium"),
        ("B", "Boron"),
        ("C", "Carbon"),
        ("N", "Nitrogen"),
        ("O", "Oxygen"),
        ("F", "Fluorine"),
        ("Ne", "Neon"),
        ("Na", "Sodium"),
        ("Mg", "Magnesium"),
        ("Al", "Aluminium"),
        ("Si", "Silicon"),
        ("P", "Phosphorus"),
        ("S", "Sulfur"),
        ("Cl", "Chlorine"),
        ("Ar", "Argon"),
        ("K", "Potassium"),
        ("Ca", "Calcium"),
        ("Sc", "Scandium"),
        ("Ti", "Titanium"),
        ("V", "Vanadium"),
        ("Cr", "Chromium"),
        ("Mn", "Manganese"),
        ("Fe", "Iron"),
        ("Co", "Cobalt"),
        ("Ni", "Nickel"),
        ("Cu", "Copper"),
        ("Zn", "Zinc"),
        ("Ga", "Gallium"),
        ("Ge", "Germanium"),
        ("As", "Arsenic"),
        ("Se", "Selenium"),
        ("Br", "Bromine"),
        ("Kr", "Krypton"),
        ("Rb", "Rubidium"),
        ("Sr", "Strontium"),
        ("Y", "Yttrium"),
        ("Zr", "Zirconium"),
        ("Nb", "Niobium"),
        ("Mo", "Molybdenum"),
        ("Tc", "Technetium"),
        ("Ru", "Ruthenium"),
        ("Rh", "Rhodium"),
        ("Pd", "Palladium"),
        ("Ag", "Silver"),
        ("Cd", "Cadmium"),
        ("In", "Indium"),
        ("Sn", "Tin"),
        ("Sb", "Antimony"),
        ("Te", "Tellurium"),
        ("I", "Iodine"),
        ("Xe", "Xenon"),
        ("Cs", "Cesium"),
        ("Ba", "Barium"),
        ("La", "Lanthanum"),
        ("Ce", "Cerium"),
        ("Pr", "Praseodymium"),
        ("Nd", "Neodymium"),
        ("Pm", "Promethium"),
        ("Sm", "Samarium"),
        ("Eu", "Europium"),
        ("Gd", "Gadolinium"),
        ("Tb", "Terbium"),
        ("Dy", "Dysprosium"),
        ("Ho", "Holmium"),
        ("Er", "Erbium"),
        ("Tm", "Thulium"),
        ("Yb", "Ytterbium"),
        ("Lu", "Lutetium"),
        ("Hf", "Hafnium"),
        ("Ta", "Tantalum"),
        ("W", "Tungsten"),
        ("Re", "Rhenium"),
        ("Os", "Osmium"),
        ("Ir", "Iridium"),
        ("Pt", "Platinum"),
        ("Au", "Gold"),
        ("Hg", "Mercury"),
        ("Tl", "Thallium"),
        ("Pb", "Lead"),
        ("Bi", "Bismuth"),
        ("Po", "Polonium"),
        ("At", "Astatine"),
        ("Rn", "Radon"),
        ("Fr", "Francium"),
        ("Ra", "Radium"),
        ("Ac", "Actinium"),
        ("Th", "Thorium"),
        ("Pa", "Protactinium"),
        ("U", "Uranium"),
        ("Np", "Neptunium"),
        ("Pu", "Plutonium"),
        ("Am", "Americium"),
        ("Cm", "Curium"),
        ("Bk", "Berkelium"),
        ("Cf", "Californium"),
        ("Es", "Einsteinium"),
        ("Fm", "Fermium"),
        ("Md", "Mendelevium"),
        ("No", "Nobelium"),
        ("Lr", "Lawrencium"),
        ("Rf", "Rutherfordium"),
        ("Db", "Dubnium"),
        ("Sg", "Seaborgium"),
        ("Bh", "Bohrium"),
        ("Hs", "Hassium"),
        ("Mt", "Meitnerium"),
        ("Ds", "Darmstadtium"),
        ("Rg", "Roentgenium"),
        ("Cn", "Copernicium"),
        ("Uut", "Ununtrium"),
        ("Fl", "Flerovium"),
        ("Uup", "Ununpentium"),
        ("Lv", "Livermorium"),
        ("Uus", "Ununseptium"),
        ("Uuo", "Ununoctium"),
    ]
)


def get_element(element, backend: Optional[ElementBackendType] = None):
    """
    Return the data of an element.

    The table of this package is always the first one. The other libraries are only asked for an element which it does
    not have.

    Parameters
    ----------
    element : str, int or Element
        The symbol (e.g., 'Fe'), the name or the atomic number (e.g., 26) of the element. An object of the class
        :class:`phaseshifts.elements.Element` is returned as it is.
    backend : {'mendeleev', 'elementy', 'periodictable'}, optional
        The only other library to ask. By default all of them are asked in this order, if they are installed.

    Returns
    -------
    object
        Usually a :class:`phaseshifts.elements.Element`, else the object of the other library. The attributes of these
        differ, most have ``symbol`` and ``name``.

    Raises
    ------
    LookupError
        If no table has the element.
    """
    if isinstance(element, elements.Element):
        return element
    if element in elements.ELEMENTS:
        return elements.ELEMENTS[element]
    tables = []
    # version 1.0 only knew the wrong names of two libraries, so these stay
    if mendeleev and backend in ("mendeleev", "mandeleev", None):
        tables.append(mendeleev.get_all_elements())
    if elementy and backend in ("elementy", None):
        tables.append(elementy.PeriodicTable().elements)
    if periodictable and backend in ("periodictable", "periodtable", None):
        tables.append(periodictable.elements)
    for table in tables:
        for entry in table:
            number = entry.number if hasattr(entry, "number") else entry.protons
            if element in (number, entry.symbol, entry.name, entry.name.title()):
                return entry
    raise LookupError("Unable to match element {}".format(element))


def get_electron_config(element_obj):
    """
    Return the electronic configuration of an element.

    Parameters
    ----------
    element_obj : object
        The element from :func:`get_element`.

    Returns
    -------
    str or None
        The configuration of the ground state as in the table of the element, for example '[Ar] 4s2 3d10 4p5'. None if
        the object has no configuration.
    """
    electron_config = None
    if hasattr(element_obj, "orbitals"):
        electron_config = " ".join(["{orbital}{electrons}".format(**x) for x in element_obj.orbitals])
    else:
        electron_config = getattr(element_obj, "eleconfig", None) or getattr(element_obj, "econf", None)
    return electron_config


def find_density(symbol, folder):
    """
    Find an existing charge density 'at_<symbol>.i' in a folder.

    The muffin-tin program reads relativistic densities (RELA), the tables of Herman and Skillman (HERM) and functions
    of Clementi (CLEM). The last ones have no atomic number, but the program counts the electrons of all of them.

    Parameters
    ----------
    symbol : str
        The symbol of the element.
    folder : str
        The folder with the file.

    Returns
    -------
    str or None
        The path of the file, or None if there is no such file.

    Raises
    ------
    ValueError
        If the file is not a charge density, or if it belongs to another element.
    """
    filename = os.path.join(folder, "at_%s.i" % symbol)
    if not os.path.isfile(filename):
        return None
    with open(filename, encoding="latin-1") as handle:
        lines = [handle.readline().rstrip() for _ in range(4)]
    kind, protons = lines[0][:4], elements.ELEMENTS[symbol].protons
    if kind not in ("RELA", "HERM", "CLEM"):
        raise ValueError(
            "The file '%s' is not the charge density of an atom, its first line is '%s'. Delete it or use "
            "another folder" % (filename, lines[0])
        )
    if kind == "CLEM":
        return filename
    number, decimals = (lines[3][35:40], 2) if kind == "RELA" else (lines[2][:9], 4)
    number = number.strip()
    if number == "*****" and protons >= 100:  # from a version which had no space for these numbers
        return filename
    try:
        # the Fortran format puts the decimals behind a number without a point, so '2800' is 28.00
        same = abs(float(number) / (1 if "." in number else 10**decimals) - protons) < 0.01
    except ValueError:
        same = False
    if not same:
        raise ValueError(
            "The file '%s' has the charge density of an atom with Z = %s and not of %s. Delete it or use another folder"
            % (filename, number, symbol)
        )
    return filename


class Atorb:
    r"""
    Input files and radial charge densities of free atoms, with the program ``hartfock``.

    The program is by Eric Shirley and a part of the package of Barbieri and Van Hove. It integrates the radial Dirac
    equation, or the Schrödinger equation without relativistic effects, for each bound electron, until the levels do not
    change any more.

    The values of an object are only used by :meth:`gen_conf_file`. The methods :meth:`gen_input` and
    :meth:`calculate_Q_density` are static. They need their own arguments and have their own default values.

    Parameters
    ----------
    ngrid : int
        Number of points of the radial grid.
    rel : bool
        True for the Dirac equation, False for the Schrödinger equation.
    exchange : float
        The exchange: 0.0 is Hartree-Fock, 1.0 is the local density approximation (LDA), and a negative number -a is the
        X-alpha method with the factor a.
    relic : int
        Number of frozen core levels.
    mixing_SCF : float
        The part of the new values in each round of the self-consistent calculation, between 0 and 1.
    tolerance : float
        The calculation ends if the levels change by less than this value in Hartree.
    xnum : float
        The number behind the tolerance in the input file. It limits very large exchange terms between two levels.
    ifil : int
        1 if the program of EEASiSSS shall read ``vpert`` from the file ``vvalence``, else 0.
    **kwargs : dict
        Other attributes for the object, for example ``fmt``, the format of the input file.

    Notes
    -----
    The calculations are performed on a logarithmic radial grid defined by:

    .. math::
        r_i = r_{min} \cdot \left(\frac{r_{max}}{r_{min}}\right)^{\frac{i}{N_R}}, \quad i=1, \dots, N_R

    where :math:`N_R` is the number of grid points. Distances are in Bohr radii
    (:math:`a_0 \simeq 0.529 \mathrm{\AA}`).

    The total spherical charge density :math:`\rho(r)` (in electrons per cubic Bohr)
    is constructed from the radial wavefunctions (stored in internal `phe` arrays):

    .. math::
        \rho(r_i) = \sum_{j=1}^{N_{orb}} \frac{occ_j \cdot |\phi_j(r_i)|^2}{4\pi r_i^2}

    where :math:`occ_j` is the occupancy of the :math:`j`-th orbital.
    The files with the densities have :math:`4 \pi r^2 \rho(r)`, the electrons per Bohr radius.

    For relativistic calculations (Dirac-Fock), the orbital density includes
    both large (:math:`F`) and small (:math:`G`) components:

    .. math::
        |\phi(r)|^2 = F(r)^2 + G(r)^2

    The Breit interaction is neglected, which is a valid approximation for
    valence states dominating the scattering potential in LEED.
    """

    atlib = "$ATLIB" if "ATLIB" in os.environ else "~/atlib/"
    userhome = "~/hf.conf"
    datalib = os.path.join(os.environ["APPDATA"], "phaseshifts") if sys.platform.startswith("win") else "~/.phaseshifts"

    def __init__(
        self,
        ngrid=1000,
        rel=True,
        exchange=0.0,
        relic=0,
        mixing_SCF=0.05,
        tolerance=0.0005,
        xnum=100,
        ifil=0,
        **kwargs,
    ):
        """Set the values for :meth:`gen_conf_file`. A value of a wrong type becomes the default value."""
        # set private data members
        self.ngrid = ngrid if isinstance(ngrid, int) else 1000
        self.rel = rel if isinstance(rel, bool) else True
        self.exchange = exchange if isinstance(exchange, (float, int)) else 0.0
        self.relic = relic
        self.mixing_SCF = mixing_SCF if isinstance(mixing_SCF, float) else 0.05
        self.tolerance = tolerance if isinstance(tolerance, float) else 0.0005
        self.xnum = xnum if isinstance(xnum, int) else 100

        # set other (compatibility) kwargs
        self.ifil = ifil if isinstance(ifil, int) else 0
        self.fmt = kwargs.get("fmt") or "bhv"
        self.__dict__.update(kwargs)

    @property
    def ngrid(self):
        """Number of points of the radial grid."""
        return self._ngrid

    @ngrid.setter
    def ngrid(self, ngrid):
        """Set the number of points. A text which is not a number changes nothing."""
        with contextlib.suppress(ValueError):
            self._ngrid = abs(int(ngrid))

    @property
    def rel(self):
        """Whether the calculation is relativistic."""
        return self._rel

    @rel.setter
    def rel(self, rel):
        """Set the flag. True, 1 and "rel" mean relativistic."""
        self._rel = rel == "rel" or rel is True or rel == 1

    @property
    def exchange(self):
        """The exchange: 0.0 is Hartree-Fock, 1.0 is LDA and -a is X-alpha with the factor a."""
        return self._exchange

    @exchange.setter
    def exchange(self, exchange):
        """Set the exchange. A text which is not a number changes nothing."""
        with contextlib.suppress(ValueError):
            self._exchange = float(exchange)

    @property
    def tolerance(self):
        """The largest change of a level in Hartree at the end of the calculation."""
        return self._tolerance

    @tolerance.setter
    def tolerance(self, tolerance):
        """Set the tolerance. A text which is not a number changes nothing."""
        with contextlib.suppress(ValueError):
            self._tolerance = float(tolerance)

    @property
    def relic(self):
        """Number of frozen core levels."""
        return self._relic

    @relic.setter
    def relic(self, relic):
        """Set the number of frozen core levels."""
        self._relic = parse_relic(relic)

    @property
    def mixing_SCF(self):
        """The part of the new values in each round of the self-consistent calculation."""
        return self._mixing_SCF

    @mixing_SCF.setter
    def mixing_SCF(self, mixing):
        """Set the mixing ratio. None, or a text which is not a number, changes nothing."""
        with contextlib.suppress(TypeError, ValueError):
            self._mixing_SCF = float(mixing)

    @property
    def xnum(self):
        """The number behind the tolerance in the input file, a limit for very large exchange terms."""
        return self._xnum

    @xnum.setter
    def xnum(self, xnum):
        """Set the limit. A text which is not a number changes nothing."""
        with contextlib.suppress(ValueError):
            self._xnum = float(xnum)

    def gen_conf_file(self, conf_file="hf.conf"):
        """
        Write the values of this object into a configuration file.

        Parameters
        ----------
        conf_file : str
            Path of the new file (default: 'hf.conf'). Its folder is made if it does not exist.
        """
        conf_file = expand_filepath(conf_file)
        os.makedirs(os.path.dirname(conf_file) or os.curdir, exist_ok=True)
        write_text(conf_file, self._conf_text())

    def _conf_text(self):
        """Return the text of the configuration file."""
        config = ConfigParser(allow_no_value=True)
        config.set("DEFAULT", "# parameters common to all backends")
        config.set("DEFAULT", "ngrid", str(self.ngrid))
        config.set("DEFAULT", "rel", str(self.rel))
        config.set("DEFAULT", "exchange", str(self.exchange))
        config.set("DEFAULT", "relic", str(self.relic))
        config.set("DEFAULT", "mixing_SCF", str(self.mixing_SCF))
        config.set("DEFAULT", "tolerance", str(self.tolerance))
        config.set("DEFAULT", "xnum", str(self.xnum))

        header = "hartfock config file"
        f = StringIO()
        f.write("#".ljust(len(header) + 3, "#") + "\n")
        f.write("# {} #\n".format(header))
        f.write("#".ljust(len(header) + 3, "#") + "\n")
        config.write(f)
        return f.getvalue()

    def update_config(self, conf):
        """
        Change the values of this object.

        Parameters
        ----------
        conf : str or dict
            The path of a configuration file with the parameters of the calculation, or a dictionary with the names and
            values. A file which does not exist changes nothing, and also a text which is not a number, or not a truth
            value for ``rel``.

        Raises
        ------
        ValueError
            If ``conf`` is neither a str nor a dict, or if ``relic`` is not a whole number. Then no value changes.
        """
        if isinstance(conf, str):
            conf = self._get_conf_parameters(conf) if os.path.isfile(expand_filepath(conf)) else {}
        elif not isinstance(conf, dict):
            raise ValueError("conf argument '{}' is neither a str or dict instance".format(conf))
        before = dict(vars(self))
        try:
            for name, value in conf.items():
                if name == "rel" and isinstance(value, str):
                    value = {**ConfigParser.BOOLEAN_STATES, "rel": True}.get(value.lower(), self.rel)
                setattr(self, "mixing_SCF" if name == "mixing_scf" else str(name), value)  # the file has small letters
        except Exception:
            vars(self).clear()
            vars(self).update(before)
            raise

    def _get_conf_lookup_dirs(self):
        """
        Return the usual paths of 'hf.conf'. If there is more than one file then the values in the later one count.

        The order is:

        1. :envvar:`ATLIB` or ``~/atlib/``
        2. ``~/`` or ``%USERPROFILE%/``
        3. ``~/.phaseshifts/`` or ``%APPDATA%/phaseshifts``
        4. './'
        """
        filenames = [
            os.path.join(directory, "hf.conf")
            for directory in [self.atlib, os.path.dirname(self.userhome), self.datalib, os.path.curdir]
        ]
        return [os.path.abspath(expand_filepath(f)) for f in filenames]

    def _get_conf_parameters(self, conf_file="hf.conf"):
        """Return the values in a configuration file, or in the files at the usual places if it does not exist."""
        conf_file = expand_filepath(conf_file)

        config = ConfigParser()
        if not config.read(conf_file):
            config.read(self._get_conf_lookup_dirs())

        return dict(config.items("DEFAULT"))

    def get_conf_parameters(self, conf_file="hf.conf"):
        """
        Read a configuration file.

        Parameters
        ----------
        conf_file : str
            Path of the file. If it does not exist then the files ``hf.conf`` in the folders below are read. If more
            than one has a value then the last one counts.

        Returns
        -------
        list of tuple of str
            The names and the values, ``dict(...)`` makes a dictionary of them. The names have small letters, and all
            values are texts.

        Notes
        -----
        The folders are:

        1. :envvar:`ATLIB` or ``~/atlib/``
        2. ``~/`` or ``%USERPROFILE%/``
        3. ``~/.phaseshifts/`` or ``%APPDATA%/phaseshifts``
        4. './'
        """
        return list(self._get_conf_parameters(conf_file).items())

    @staticmethod
    def get_quantum_info(shell):  # (str) -> Tuple[int|float|List[int|float], ...]
        r"""
        Parse quantum numbers from a subshell string (e.g., '3d6').

        Decomposes a standard spectroscopic notation into the set of quantum
        numbers required for the radial equation solver. Handles the splitting
        of shells into spin-orbit coupled states (:math:`j = l \pm 1/2`).

        Parameters
        ----------
        shell : str
            Subshell string, e.g., '1s2', '4f14', '3d5'.

        Returns
        -------
        tuple
            (n, l, j_list, occ_list)

            - **n** (int): Principal quantum number.
            - **l** (int): Azimuthal quantum number.
            - **j_list** (list[float]): Total angular momentum values :math:`j`
              associated with this shell. For :math:`l > 0`, this will be
              [:math:`l-1/2`, :math:`l+1/2`].
            - **occ_list** (list[float]): Occupancy for each :math:`j` level.
              Electrons are distributed according to statistical weight
              (:math:`2j+1`).

        Examples
        --------
        >>> Atorb.get_quantum_info('3d6')
        (3, 2, [1.5, 2.5], [2.4, 3.6])

        For a full '3d10' shell:

        >>> Atorb.get_quantum_info('3d10')
        (3, 2, [1.5, 2.5], [4.0, 6.0])

        Here, :math:`n=3`, :math:`l=2`. The states are :math:`d_{3/2}` (occupancy 4)
        and :math:`d_{5/2}` (occupancy 6).
        """
        subshell = "".join([s for s in shell if s.isalpha()])
        try:
            (n, nelectrons) = [t(s) for t, s in zip((int, int), shell.replace(subshell, " ").split())]
        except ValueError:  # assume 1 electron in shell
            n = int(shell.replace(subshell, " ").split()[0])
            nelectrons = 1

        s = 0.5
        shell_info = None
        if subshell == "s":
            l = 0
            occ = [nelectrons / 1.0]
            j = [l + s]
            shell_info = (n, l, j, occ)
        elif subshell == "p":
            # 3 subshells
            l = 1
            max_occ = 6
            occ = []
            for j in [l - s, l + s]:
                occ.append(((2.0 * j) + 1) * nelectrons / max_occ)
            shell_info = (n, l, [l - s, l + s], occ)
        elif subshell == "d":
            # 5 subshells
            l = 2
            max_occ = 10
            occ = []
            for j in [l - s, l + s]:
                occ.append(((2.0 * j) + 1) * nelectrons / max_occ)
            shell_info = (n, l, [l - s, l + s], occ)
        elif subshell == "f":
            # 7 subshells!
            l = 3
            max_occ = 14
            occ = []
            for j in [l - s, l + s]:
                occ.append(((2.0 * j) + 1) * nelectrons / max_occ)
            shell_info = (n, l, [l - s, l + s], occ)
        else:
            raise NotImplementedError("Exotic sub-shells beyond f-block have not been implemented")
        return shell_info

    @staticmethod
    def replace_core_config(electron_config):
        """
        Expand noble gas core abbreviations into full orbital strings.

        The `atorb` solver requires explicit definitions for all orbitals
        starting from 1s. This function replaces '[Ar]', '[Xe]', etc., with
        their constituent subshells.

        Parameters
        ----------
        electron_config : str
            Electronic configuration string, potentially containing noble gas
            cores (e.g., '[Ar] 4s2').

        Returns
        -------
        str
            The fully expanded configuration string.

        Examples
        --------
        >>> Atorb.replace_core_config('[He] 2s1')
        '1s2 2s1'
        """
        cores = {
            "[He]": "1s2",
            "[Ne]": "1s2 2s2 2p6",
            "[Ar]": "1s2 2s2 2p6 3s2 3p6",
            "[Kr]": "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6",
            "[Xe]": "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 5s2 4d10 5p6",
            "[Rn]": "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 5s2 4d10 5p6 " "4f14 5d10 6s2 6p6",
        }
        core = electron_config.split()[0]

        return electron_config.replace(core, cores.get(core, core))

    @staticmethod
    def gen_input(element, **kwargs):
        """
        Write the input file of ``hartfock`` for an element.

        The levels are those of the ground state in the table of the element. A shell with l > 0 has two levels, and its
        electrons are divided between them in the ratio of their number of states.

        Parameters
        ----------
        element : str, int or Element
            The symbol (e.g., 'Cu'), name or atomic number (e.g., 29) of the element.
        **kwargs : dict, optional
            Options for the calculation:

            output : str
                Name of the file which ``hartfock`` writes with the density (default: 'at_<symbol>.i').
            ngrid : int
                Number of points of the logarithmic radial grid (default: 1000).
            rel : int or bool
                1 or True for the Dirac equation with spin-orbit coupling (default), 0 or False for the Schrödinger
                equation.
            filename : str
                Name of the new input file (default: 'atorb_<symbol>.txt').
            header : str
                Comment at the top of the input file (default: the name of the file).
            method : str or float
                The exchange: '0.d0' or 'HF' is Hartree-Fock (default), '1.d0' or 'LDA' is the local density
                approximation, and a negative number -a is the X-alpha method with the factor a.
            relic : int
                Number of frozen core levels (default: 0).
            mixing_SCF : float
                The part of the new values in each round of the self-consistent calculation (default: 0.5).
            tolerance : float
                The calculation ends if the levels change by less than this value in Hartree (default: 0.0005).
            ech : int
                A limit for very large exchange terms between two levels (default: 100).
            atorb_file : str or file object
                The same as `filename`. The text can also go into an open file or an ``io.StringIO``.
            fmt : str
                'vht' for the program of Barbieri and Van Hove (default), 'rundgren' or 'eeasisss' for the one of
                EEASiSSS.
            xnum : float
                The same as `ech` for the format of EEASiSSS (default: 100).
            ifil : int
                1 if the program of EEASiSSS shall read ``vpert`` from the file ``vvalence`` (default: 0).

        Returns
        -------
        str
            The path of the input file. For an open file this is its name, or 'atorb_<symbol>.txt' if it has none.

        Raises
        ------
        LookupError
            If the element is not known.
        ValueError
            If a value is not possible, for example a mesh without points.

        Examples
        --------
        >>> Atorb.gen_input('H', rel=False, filename="atorb_H.txt", output='at_H.i')
        'atorb_H.txt'
        >>> with open('atorb_H.txt') as f: print(f.read(), end="")
        C*********************************************************************
        C atorb input file: atorb_H.txt.
        C*********************************************************************
        i
        1 1000                         ! atomic number, points of the radial grid
        d
        0                              ! relativistic: 1 yes, 0 no
        x
        0.d0                           ! exchange: 0.d0 Hartree-Fock, 1.d0 LDA, -a X-alpha with the factor a
        a
        0 1 0.5 0.0005 100             ! frozen levels, levels, mixing, tolerance, ech
         1 0 0  -0.5 1     1.00000000  ! quantum numbers n l m -j s, electrons
        w
        at_H.i
        q
        """
        ele = get_element(element, backend=None)
        Z = ele.protons

        # get full electronic configuration
        electron_config = get_electron_config(ele)
        config = Atorb.replace_core_config(electron_config)

        # get quantum numbers & occupancy for each electronic orbital in atom
        electrons = []
        nlevels = 0
        for shell in config.split():
            (n, l, J, occ) = Atorb.get_quantum_info(shell)
            for i, j in enumerate(J):
                electrons.append((n, l, l, -j, 1, occ[i]))
                nlevels += 1

        # test kwargs and generate output arguments
        output = str(kwargs.get("output", "at_{0}.i".format(ele.symbol)))

        NR = int(kwargs.get("ngrid", 1000))  # default grid resolution
        rel = int(kwargs.get("rel", 1))  # default is relativistic

        filename = kwargs.get("filename") or kwargs.get("atorb_file")
        if filename is None:
            filename = "atorb_{0}.txt".format(ele.symbol)

        file_handle = filename if hasattr(filename, "write") else None
        if file_handle is not None:
            filename = getattr(file_handle, "name", None) or "atorb_{0}.txt".format(ele.symbol)

        if not hasattr(filename, "write"):
            filename = expand_filepath(filename)

        header = kwargs.get("header")
        if header is None:
            header = "  atorb input file: {0}.".format(os.path.basename(filename))

        method_value = kwargs.get("method", "0.d0")
        methods_dict = {"HF": "0.d0", "LDA": "1.d0", "XALPHA": "-alpha"}
        if isinstance(method_value, str):
            method = methods_dict.get(method_value.upper(), method_value)
        else:
            method = str(method_value)

        relic = parse_relic(kwargs.get("relic", 0))
        mixing_SCF = float(kwargs.get("mixing_SCF", 0.5))
        eigen_tol = float(kwargs.get("tolerance", 0.0005))
        ech = int(kwargs.get("ech", 100))

        fmt = kwargs.get("fmt") or "vht"
        fmt_lower = str(fmt).lower()
        xnum = float(kwargs.get("xnum", 100))
        ifil = int(kwargs.get("ifil", 0))

        use_alt_format = fmt_lower in ("rundgren", "eeasisss")
        use_stream = file_handle is not None

        if not use_alt_format and not use_stream:
            orbital_models = []
            for entry in electrons:
                orbital_models.append(
                    coerce_model(
                        AtorbElectron,
                        {
                            "n": entry[0],
                            "l": entry[1],
                            "m": entry[2],
                            "j": entry[3],
                            "s": entry[4],
                            "occ": entry[5],
                        },
                    )
                )

            atorb_model = coerce_model(
                AtorbInputModel,
                {
                    "z": Z,
                    "nr": NR,
                    "rel": rel,
                    "method": method,
                    "relic": relic,
                    "nlevels": nlevels,
                    "mixing_scf": mixing_SCF,
                    "eigen_tol": eigen_tol,
                    "ech": ech,
                    "orbitals": orbital_models,
                    "output": output,
                    "header": header,
                },
            )
            atorb_model.ensure_valid()
            render_atorb_file(atorb_model, filename=filename)
        else:
            handle = file_handle if use_stream else StringIO()
            comment_prefix = "!" if use_alt_format else "C"
            if header is not None:
                header_text = str(header)
            else:
                header_text = (
                    "{0} hartfock input auto-generated by phaseshifts".format(
                        fmt.upper() if fmt_lower in ("vht", "eeasisss") else fmt.title()
                    )
                    if use_alt_format
                    else "atorb input file"
                )

            handle.write(comment_prefix.ljust(70, "*") + "\n")
            handle.write("{0} {1}\n".format(comment_prefix, header_text))
            handle.write(comment_prefix.ljust(70, "*") + "\n")
            handle.write("i\n")
            if use_alt_format:
                handle.write("{0}\n".format(ele.symbol))
            handle.write("{0} {1}".format(Z, int(NR)).ljust(30, " ") + " ! atomic number, points of the radial grid\n")
            handle.write("d\n")
            handle.write("{0}".format(int(rel)).ljust(30) + " ! relativistic: 1 yes, 0 no\n")
            handle.write("x\n")
            handle.write(
                "{0}".format(method).ljust(30)
                + " ! exchange: 0.d0 Hartree-Fock, 1.d0 LDA, -a X-alpha with the factor a\n"
            )
            handle.write("a\n")
            if use_alt_format:
                line = "{0} {1} {2} {3} {4} {5}".format(relic, nlevels, mixing_SCF, eigen_tol, xnum, ifil)
                comment = " ! frozen levels, levels, mixing, tolerance, xnum, ifil\n"
            else:
                line = "{0} {1} {2} {3} {4}".format(relic, nlevels, mixing_SCF, eigen_tol, ech)
                comment = " ! frozen levels, levels, mixing, tolerance, ech\n"
            handle.write(line.ljust(30) + comment)
            for entry in electrons:
                handle.write(
                    "{0} {1} {2} {3} {4} {5}".format(*entry).ljust(30) + " ! quantum numbers n l m -j s, electrons\n"
                )
            handle.write("w\n")
            handle.write("{0}\n".format(output))
            handle.write("q\n")
            if not use_stream:
                write_text(filename, handle.getvalue())

        return filename  # return output filename for further use

    @staticmethod
    def validate_input_file(input_path):
        """
        Validate a generated or user-supplied atorb input file.

        Parses the input file using the `phaseshifts.validation.atorb` logic
        to ensure it meets the strict formatting and physical requirements of
        the solver.

        Parameters
        ----------
        input_path : str
            Path to the file to validate.

        Returns
        -------
        AtorbInputModel
            Parsed and validated representation of the input file.
        """
        return validate_atorb_file(os.path.abspath(input_path))

    @staticmethod
    def _run_hartfock(input_path, folder="", copies=()):
        """
        Run hartfock. The output files are in this folder, and they are only written if there was no error.

        It gets the lines as the validation reads them, because it does not know all kinds of comments. `copies` are
        other files with the input, which are not replaced by a result.
        """
        from phaseshifts import bvh
        from phaseshifts.bvh.run import _check_outputs

        place, inputs = mkdtemp(prefix="phaseshifts-"), [input_path] + list(copies)
        try:
            lines, name_positions = read_atorb_records(input_path)
            names = {}
            for index in name_positions:
                if lines[index - 1] == "w":
                    names.setdefault(lines[index], "density%i" % len(names))
                    lines[index] = names[lines[index]]
            outputs = [os.path.join(folder, name) for name in names]
            _check_outputs(inputs, outputs)
            path = os.path.join(place, "atorb")
            write_text(path, "\n".join(lines) + "\n")
            bvh.hartfock(path, _inputs=inputs, _folder=place)
            others = sorted(set(os.listdir(place)) - {"atorb"} - set(names.values()))  # for example fort.10
            outputs += [os.path.join(folder, name) for name in others]
            _check_outputs(inputs, outputs)
            sources = [os.path.join(place, name) for name in list(names.values()) + others]
            replace_files([(new, partial(shutil.copyfile, old)) for old, new in zip(sources, outputs)])
        finally:
            shutil.rmtree(place, ignore_errors=True)

    @staticmethod
    def _input_file(element, folders, **kwargs):
        """
        Write the input file for an element into the first of these folders which has no other file with its name.

        A file with other input, for example because the user has edited it, stays as it is. Return the name of the file
        with the input, or None. `kwargs` are the arguments of :meth:`gen_input`.
        """
        name = "atorb_%s.txt" % get_element(element, backend=None).symbol
        place = mkdtemp(prefix="phaseshifts-")
        try:
            source = Atorb.gen_input(element, filename=os.path.join(place, name), **kwargs)
            for path in [os.path.join(folder, name) for folder in folders]:
                if not os.path.lexists(path):
                    replace_file(path, partial(shutil.copyfile, source))
                    return path
                with contextlib.suppress(OSError, UnicodeDecodeError):  # for example a folder with this name
                    if read_atorb_records(path) == read_atorb_records(source):
                        return path
                sys.stderr.write("'%s' has other input. It stays as it is, and it is not used here.\n" % path)
        finally:
            shutil.rmtree(place, ignore_errors=True)
        return None

    @staticmethod
    def calculate_Q_density(**kwargs):
        """
        Calculate the radial charge density of an atom with ``hartfock``.

        The input is either written for an element, or it is a file which is there already. With an element the function
        also writes the input into the file 'atorb_<symbol>.txt' in the current folder, or into the output folder if the
        first one has a file with other input.

        Parameters
        ----------
        **kwargs : dict, optional
            Either `element` or `input` is necessary. The other arguments are those of :meth:`gen_input` for an element.

            element : str, int or Element
                The element, see :meth:`gen_input`.
            input : str
                Path of an input file. It is not used if there is an `element`.
            output_dir : str
                The folder for the density. By default this is the current folder.
            subroutine : callable
                A function of your own instead of ``hartfock``. It gets the path of the input file, and writes the
                density into the current directory, which is `output_dir` during the call. This is so for all threads
                of the program, so two such calls wait for each other, and other threads must not use relative names
                at this time.

        Returns
        -------
        str
            Path of the file with the density. It has the electrons per Bohr radius at each point of the radial grid.

        Raises
        ------
        ValueError
            If neither `element` nor `input` is there, or if the input has a mistake.
        OSError
            If the output folder cannot be made.
        phaseshifts.bvh.ProgramsNotInstalled
            If ``hartfock`` is not installed. The input file is there, and the text has the command to install it.
        phaseshifts.bvh.ProgramError
            If the calculation has no result.

        Examples
        --------
        >>> Atorb.calculate_Q_density(input='atorb_C.txt')  # doctest: +SKIP
        'at_C.i'

        >>> Atorb.calculate_Q_density(element='H')  # doctest: +SKIP
        'at_H.i'
        """
        subroutine = kwargs.pop("subroutine", None)
        output_dir = kwargs.pop("output_dir", None)
        folder = output_dir or ""
        inp, copy = kwargs.pop("input", None), None
        place = mkdtemp(prefix="phaseshifts-")
        if subroutine is not None:
            _ONE_FUNCTION_OF_A_CALLER.acquire()
        try:
            if not inp and "element" not in kwargs:
                raise ValueError("Input file not specified")
            try:
                os.makedirs(folder or os.curdir, exist_ok=True)
            except OSError as err:
                raise OSError("Unable to create output directory due to {!r}".format(err)) from err
            if "element" in kwargs:
                element = kwargs.pop("element")
                if kwargs.get("filename") or kwargs.get("atorb_file"):
                    copy = Atorb.gen_input(element, **kwargs)
                else:
                    copy = Atorb._input_file(element, ["", folder][not folder :], **kwargs)
                # another calculation can replace the file for the user, so this one has its own and reads only this
                kwargs["filename"] = os.path.join(place, "atorb")
                inp = Atorb.gen_input(element, **kwargs)
            output_filename = validate_atorb_file(os.path.abspath(inp)).output
            if subroutine is None:
                Atorb._run_hartfock(inp, folder, [copy] if copy else [])
            else:  # a function of the caller writes the file with the name in the input, so it needs the folder
                current, inp = os.getcwd(), os.path.abspath(inp)
                try:
                    os.chdir(folder or os.curdir)
                    subroutine(inp)
                finally:
                    os.chdir(current)
        finally:
            if subroutine is not None:
                _ONE_FUNCTION_OF_A_CALLER.release()
            shutil.rmtree(place, ignore_errors=True)

        return os.path.join(output_dir, output_filename) if output_dir is not None else output_filename


class EEASiSSSAtorb(Atorb):
    """
    The input files for the atomic program of EEASiSSS.

    EEASiSSS is not a part of this package, and this class cannot start its atomic program. For densities use
    :meth:`Atorb.calculate_Q_density`.

    Parameters
    ----------
    ifil : int
        1 if the program shall read ``vpert`` from the file ``vvalence``, else 0.
    **kwargs : dict
        The parameters of :class:`Atorb`. Here the default of ``ngrid`` is 2000.
    """

    def __init__(self, ifil=0, **kwargs):
        # set higher default number of grid points for EEASiSSS
        kwargs.setdefault("ngrid", 2000)
        kwargs["fmt"] = "eeasisss"
        Atorb.__init__(self, **kwargs)
        self.ifil = int(ifil) if isinstance(ifil, (bool, int)) else 0

    @property
    def ifil(self):
        """Whether the program reads ``vpert`` from the file ``vvalence``, 1 or 0."""
        return self._ifil

    @ifil.setter
    def ifil(self, ifil):
        """Set the flag. A text which is not a number changes nothing."""
        with contextlib.suppress(ValueError):
            self._ifil = int(ifil)

    def gen_conf_file(
        self,
        conf_file=("$ATLIB/hf.conf" if "ATLIB" in os.environ else "~/atlib/hf.conf"),
    ):
        """
        Write the values of this object into a configuration file, with a section for EEASiSSS.

        Parameters
        ----------
        conf_file : str
            Path of the new file (default: 'hf.conf' in the folder :envvar:`ATLIB` or in '~/atlib').

        Examples
        --------
        >>> from phaseshifts.atorb import EEASiSSSAtorb
        >>> atorb = EEASiSSSAtorb(ngrid=3000)
        >>> atorb.gen_conf_file('hf.conf')  # without a name it is for all calculations of the user
        """
        Atorb.gen_conf_file(self, conf_file)

    def _conf_text(self):
        # add new section specific to EEASiSSS
        """Return the text of the configuration file. The section for EEASiSSS is behind the values for all programs."""
        config = ConfigParser(allow_no_value=True)
        config.add_section("EEASiSSS")
        config.set("EEASiSSS", "# parameters specific to EEASiSSS backend")
        config.set("EEASiSSS", "ngrid", str(self.ngrid))  # override of base
        config.set("EEASiSSS", "ifil", str(self.ifil))

        f = StringIO()
        config.write(f)
        return Atorb._conf_text(self) + f.getvalue()

    def _get_conf_parameters(self, conf_file="~/atlib/hf.conf"):
        """Return the values in the section for EEASiSSS of a configuration file, or the common ones."""
        conf_file = expand_filepath(conf_file)

        config = ConfigParser()
        if not config.read(conf_file):
            config.read(self._get_conf_lookup_dirs())

        return dict(config.items("EEASiSSS" if config.has_section("EEASiSSS") else "DEFAULT"))

    def get_conf_parameters(self, conf_file="~/atlib/hf.conf"):
        """
        Read the values for EEASiSSS from a configuration file.

        Parameters
        ----------
        conf_file : str
            Path of the file. If it does not exist then the files at the usual places are read, see
            :meth:`Atorb.get_conf_parameters`.

        Returns
        -------
        dict
            The names and the values in the section 'EEASiSSS' and in 'DEFAULT'. The names have small letters, and all
            values are texts.
        """
        return self._get_conf_parameters(conf_file)

    @staticmethod
    def gen_input(elements=None, atorb_file="inputA", **kwargs):
        """
        Write one input file for a list of elements.

        Parameters
        ----------
        elements : list
            The elements. Each one can be an atomic number, a symbol, a name or an object of the class
            :class:`phaseshifts.elements.Element`. An element which is there twice is written once.
        atorb_file : str
            Path of the new input file (default: 'inputA').
        **kwargs : dict, optional
            The options of :meth:`Atorb.gen_input` for all elements, without `fmt`.

        Returns
        -------
        str
            The value of `atorb_file`.

        Examples
        --------
        >>> from phaseshifts.elements import ELEMENTS, SERIES
        >>>
        >>> # generate hartfock input file for InGaAs
        >>> InGaAs = ['In', 31, 'Arsenic']
        >>> EEASiSSSAtorb.gen_input(elements=InGaAs, atorb_file='InGaAs.hf')
        'InGaAs.hf'
        >>> # generate hartfock input file for all halogens
        >>> halogens = [e for e in ELEMENTS if SERIES[e.series] == 'Halogens']
        >>> EEASiSSSAtorb.gen_input(halogens, atorb_file='halogens.hf')
        'halogens.hf'
        """
        elements = elements or []
        io = StringIO()
        try:
            kwargs.pop("fmt", None)
            # generate buffer string of input for each element
            for element in dict.fromkeys(elements):  # each one once, in the order of the caller
                Atorb.gen_input(element, atorb_file=io, fmt="eeasisss", **kwargs)
            # write buffered string to disk
            write_text(atorb_file, io.getvalue())
        finally:
            # clean up
            io.close()
        return atorb_file

    @staticmethod
    def calculate_Q_density(
        elements=None,
        atorb_input="inputA",
        output_dir=None,
        **kwargs,
    ):
        """
        Raise an error, because the library of EEASiSSS is not a part of this package since version 1.0.

        :py:meth:`EEASiSSSAtorb.gen_input` still writes the input files, and :py:meth:`Atorb.calculate_Q_density`
        calculates the densities for the programs of Barbieri and Van Hove.

        Parameters
        ----------
        elements : list of Element, int or str
            If the list is empty then the function returns an empty list, as before.
        atorb_input : str, optional
            The path to the atorb input file.
        output_dir : str, optional
            The output directory for the densities.
        **kwargs : dict, optional
            Not used.

        Returns
        -------
        list
            An empty list, if there are no elements.

        Raises
        ------
        NotImplementedError
            If there is an element in the list.
        """
        return eeasisss_hartfock(atorb_input) if elements else []


if __name__ == "__main__":
    atorb = EEASiSSSAtorb()
    atorb.gen_conf_file("~/atlib/hf.conf")
    if os.environ.get("PHASESHIFTS_RUN_FULL_ATORB") == "1":
        for i in range(1, 112):
            atorb.calculate_Q_density(elements=[elements_module.ELEMENTS[i].symbol])
    else:
        sys.stdout.write("Set PHASESHIFTS_RUN_FULL_ATORB=1 to generate charge densities for all elements.\n")


def get_substr_positions(string, substring="\n"):
    """
    Return the places where a pattern is found in a text.

    Parameters
    ----------
    string : str
        The text.
    substring : str
        The pattern, a regular expression (default: the end of a line).

    Returns
    -------
    list of int
        The index of the first letter of each place.
    """
    return [m.start() for m in re.finditer(substring, string)]
