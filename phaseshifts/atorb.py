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
**atorb.py**

This module provides a high-level Python interface for generating input files and
executing atomic structure calculations using the 'atorb' program (part of the
Barbieri/Van Hove LEED phase shift package).

The core functionality allows users to:

1.  Determine the ground-state electronic configuration of elements.
2.  Write input files for the program ``hartfock``.
3.  Calculate radial charge densities :math:`\\rho(r)` by solving the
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
import io
import os
import re
import shutil
import sys
import threading
from configparser import ConfigParser
from collections import OrderedDict
from functools import partial
from tempfile import mkdtemp

try:
    from io import StringIO
except ImportError:  # pragma: no cover
    # => python 2.7 fallback
    from StringIO import StringIO  # type: ignore

from phaseshifts import elements as elements_module
from phaseshifts._compat import not_offered
from phaseshifts.utils import expand_filepath, replace_file, replace_files, write_text

# TODO: Clean this up when the project officially drops support for Python 2.7
try:
    from typing import Optional  # noqa: F401
    from typing_extensions import Literal

    ElementBackendType = Literal["mendeleev", "elementy", "periodictable"]
except ModuleNotFoundError:
    # we are likely on an old version of python
    ElementBackendType = str  # type: ignore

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

from phaseshifts.validation.atorb import (
    AtorbElectron,
    AtorbInputModel,
    coerce_model,
    parse_relic,
    read_atorb_records,
    render_atorb_file,
    validate_atorb_file,
)

from phaseshifts import elements


# While a function of the caller runs, its folder is the current folder of all threads, so it runs alone.
_ONE_FUNCTION_OF_A_CALLER = threading.RLock()

eeasisss_hartfock = not_offered(
    "phaseshifts.atorb.eeasisss_hartfock",
    "EEASiSSS is not a part of this package. Use phaseshifts.atorb.Atorb.calculate_Q_density for densities of atoms, or "
    "for phase shifts --backend eeasisss --backend-mode native (the version of 2021, see: phaseshifts fetch-eeasisss) or "
    "--backend viperleed with an installed ViPErLEED.",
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


def get_element(element, backend=None):  # type: (str, Optional[ElementBackendType]) -> object
    """
    Retrieve an element object from the specified chemical data backend.

    This function abstracts the details of various chemistry libraries
    (mendeleev, elementy, periodictable) to provide a unified interface
    for accessing atomic properties like proton count (Z) and electronic
    configurations.

    Parameters
    ----------
    element : str or int
        The symbol (e.g., 'Fe') or atomic number (e.g., 26) of the element.
    backend : str, optional
        The preferred backend library to use ('mendeleev', 'elementy', 'periodictable').
        If None, tries available backends in order.

    Returns
    -------
    object
        An object containing element data (attributes vary by backend but usually
        include `protons`, `symbol`, `name`).

    Raises
    ------
    LookupError
        If the element cannot be found in any available backend.
    """
    ele_obj = elements.ELEMENTS.get(element)
    if mendeleev and not ele_obj and backend in ("mandeleev", None):
        elements_data = mendeleev.get_all_elements()
        elements_data = {e.protons: e for e in elements_data}
        elements_data.update({e.symbol: e for e in elements_data})
        elements_data.update({e.name: e for e in elements_data})
        ele_obj = elements_data.get(element)
    if elementy and not ele_obj and backend in ("elementy", None):
        periodic_table = elementy.PeriodicTable()
        elements_data = {e.protons: e for e in periodic_table.elements}
        elements_data.update({e.symbol: e for e in periodic_table.elements})
        elements_data.update({e.name: e for e in periodic_table.elements})
        ele_obj = elements_data.get(element)
    if periodictable and not ele_obj and backend in ("periodtable", None):
        ele_obj = getattr(periodictable, element, None) or getattr(periodictable, str(element).lower())
    if ele_obj is None:
        raise LookupError("Unable to match element {}".format(element))
    return ele_obj


def get_electron_config(element_obj):
    """
    Extract the electronic configuration string from an element object.

    Retrieves the standard ground-state configuration (e.g., '[Ar] 4s2 3d10 4p5')
    from the backend-specific element object.

    Parameters
    ----------
    element_obj : object
        The element object returned by `get_element`.

    Returns
    -------
    str
        The electronic configuration string.
    """
    electron_config = None
    if hasattr(element_obj, "orbitals"):
        electron_config = " ".join(["{orbital}{electrons}".format(**x) for x in element_obj.orbitals])
    else:
        electron_config = getattr(element_obj, "eleconfig", None) or getattr(element_obj, "econf", None)
    return electron_config


def find_density(symbol, folder):
    """
    Return the path of an existing charge density 'at_<symbol>.i' in a folder, or None if there is no such file.

    The muffin-tin program reads relativistic densities (RELA), the tables of Herman and Skillman (HERM) and functions
    of Clementi (CLEM). The last ones have no atomic number, but the program counts the electrons of all of them.

    Raises
    ------
    ValueError
        If the file is not a charge density, or if it belongs to another element.
    """
    filename = os.path.join(folder, "at_%s.i" % symbol)
    if not os.path.isfile(filename):
        return None
    with io.open(filename, encoding="latin-1") as handle:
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


class Atorb(object):
    r"""
    Wrapper for the `atorb` atomic structure solver.

    This class encapsulates the logic for interacting with the Barbieri/Van Hove
    `atorb` program. It calculates atomic orbitals and radial charge densities
    on a logarithmic grid.

    The solver numerically integrates the radial Dirac equation (or Schrödinger
    equation if relativistic effects are disabled) to find the eigenvalues
    and eigenfunctions of the bound electrons.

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

    For relativistic calculations (Dirac-Fock), the orbital density includes
    both large (:math:`F`) and small (:math:`G`) components:

    .. math::
        |\phi(r)|^2 = F(r)^2 + G(r)^2

    The Breit interaction is neglected, which is a valid approximation for
    valence states dominating the scattering potential in LEED.

    The ``hartfock`` program was written by Eric Shirley.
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
        """
        Initialize the Atorb wrapper.

        Parameters
        ----------
        **kwargs : dict
            Arbitrary attributes to store on the instance.
        """
        # set private data members
        self.ngrid = ngrid if isinstance(ngrid, int) else 1000
        self.rel = rel if isinstance(rel, bool) else True
        self.exchange = exchange if isinstance(exchange, float) or isinstance(exchange, int) else 0.0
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
        """Returns the number of points in the radial charge grid"""
        return self._ngrid

    @ngrid.setter
    def ngrid(self, ngrid):
        """
        Sets the number of points in the radial charge grid

        Parameters
        ----------
        ngrid : int
            Number of points in the radial grid.
        """
        try:
            self._ngrid = abs(int(ngrid))
        except ValueError:
            pass

    @property
    def rel(self):
        """Returns boolean value of whether to consider relativistic effects"""
        return self._rel

    @rel.setter
    def rel(self, rel):
        """Sets flag to consider relativistic effects"""
        self._rel = rel == "rel" or rel is True or rel == 1

    @property
    def exchange(self):
        """
        Returns the exchange correlation value,
        where 0.0=Hartree-Fock, 1.0=LDA or <float>=-alpha"""
        return self._exchange

    @exchange.setter
    def exchange(self, exchange):
        """
        Sets the exchange correlation value.

        Parameters
        ----------
        exchange : float
            Exchange value for calculation. The value determines the
            calculation method, where :code:`0.0` = Hartee-Fock,
            :code:`1.0` = LDA or :code:`<float>` = -alpha .
        """
        try:
            self._exchange = float(exchange)
        except ValueError:
            pass

    @property
    def tolerance(self):
        """Returns the eigenvalue tolerance"""
        return self._tolerance

    @tolerance.setter
    def tolerance(self, tolerance):
        """
        Sets the eigenvalue tolerance

        Parameters
        ----------
        tolerance : float
            The eigenvalue tolerance value to set to.
        """
        try:
            self._tolerance = float(tolerance)
        except ValueError:
            pass

    @property
    def relic(self):
        """Returns the relic value for calculation"""
        return self._relic

    @relic.setter
    def relic(self, relic):
        """
        Sets the relic value for calculation.

        Parameters
        ----------
        relic : int
            Number of frozen core levels.
        """
        self._relic = parse_relic(relic)

    @property
    def mixing_SCF(self):
        """Returns the self-consisting field value"""
        return self._mixing_SCF

    @mixing_SCF.setter
    def mixing_SCF(self, mixing):
        """Sets the self-consisting field value"""
        try:
            self._mixing_SCF = mixing
        except ValueError:
            pass

    @property
    def xnum(self):
        """Returns xnum value"""
        return self._xnum

    @xnum.setter
    def xnum(self, xnum):
        """
        Sets the xnum value.

        Parameters
        ----------
        xnum : float
            ???
        """
        try:
            self._xnum = float(xnum)
        except ValueError:
            pass

    def gen_conf_file(self, conf_file="hf.conf"):
        """
        Generates conf file from Atorb() object instance.

        Parameters
        ----------
        conf_file : str
            Filepath for conf output file (default: 'hf.conf').

        """
        conf_file = expand_filepath(conf_file)
        os.makedirs(os.path.dirname(conf_file) or os.curdir, exist_ok=True)
        write_text(conf_file, self._conf_text())

    def _conf_text(self):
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
        f.write(str("#").ljust(len(header) + 3, "#") + "\n")
        f.write("# {} #\n".format(header))
        f.write(str("#").ljust(len(header) + 3, "#") + "\n")
        config.write(f)
        return f.getvalue()

    def update_config(self, conf):
        """
        Updates Atorb() instance with arguments found from ``conf``.

        Parameters
        ----------
        conf : str or dict
            Either filepath to the user-specified ``*.conf`` file containing
            the atomic charge density calculation parameters or else
            a dictionary of the keyword arguments to update.

        Raises
        ------
        ValueError if ``conf`` is neither a str or dict instance.
        """
        if isinstance(conf, str):
            if os.path.isfile(conf):
                self.__dict__.update(self._get_conf_parameters(conf))
        elif isinstance(conf, dict):
            self.__dict__.update(conf)
        else:
            raise ValueError("conf argument '{}' is neither a " "str or dict instance".format(conf))

    def _get_conf_lookup_dirs(self):
        """
        Returns a list of lookup locations for configuration files.

        Locations include (in order):

                1. :envvar:`ATLIB` or ``~/atlib/``
                2. ``~/`` or ``%USERPROFILE%/``
                3. ``~/.phaseshifts/`` or ``%APPDATA%/phaseshifts``
                4. './'

        """
        filenames = [
            os.path.join(directory, "hf.conf")
            for directory in [self.atlib, self.userhome, self.datalib, os.path.curdir]
        ]
        return [os.path.abspath(expand_filepath(f)) for f in filenames]

    def _get_conf_parameters(self, conf_file="hf.conf"):
        """
        Reads ``*.conf`` file for Atorb.gen_input() user-specified defaults and
        returns a dictionary of the relevant keyword arguments.

        Parameters
        ----------
        conf_file : str
            Path to ``*.conf`` file to read from. If the file does not exist
            then the function will attempt to read ``hf.conf`` from normal
            lookup storage locations, including (in order):

                1. :envvar:`ATLIB` or ``~/atlib/``
                2. ``~/`` or ``%USERPROFILE%/``
                3. ``~/.phaseshifts/`` or ``%APPDATA%/phaseshifts``
                4. './'

        Returns
        -------
        Dictionary of Atorb.gen_input() keyword arguments.

        """
        conf_file = expand_filepath(conf_file)

        config = ConfigParser()
        config.read([conf_file] + self._get_conf_lookup_dirs())

        return config.items("DEFAULT")

    def get_conf_parameters(self, conf_file="hf.conf"):
        """
        Public wrapper to read Atorb configuration parameters.
        """
        return self._get_conf_parameters(conf_file)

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

        if core in cores:
            config = electron_config.replace(core, cores.get(core))
        else:
            config = electron_config
        return config

    def _gen_input(self, element, conf_file=None):
        if conf_file is not None:
            self.update_config(self.get_conf_parameters(conf_file))

        Atorb.gen_input(
            element,
            ngrid=self.ngrid,
            rel=self.rel,
            exchange_method=self.exchange,
            relic=self.relic,
            mixing_SCF=self.mixing_SCF,
            tolerance=self.tolerance,
            xnum=self.xnum,
            atorb_file=(self.__dict__["atorb_file"] if "atorb_file" in self.__dict__ else None),
            output=(self.__dict__["output"] if "output" in self.__dict__ else None),
            header=(self.__dict__["header"] if "header" in self.__dict__ else None),
            ifil=(0 if "ifil" not in self.__dict__ else int(self.__dict__["ifil"])),
            fmt=("vht" if "fmt" not in self.__dict__ else self.__dict__["fmt"]),
        )

    @staticmethod
    def gen_input(element, **kwargs):
        """
        Generate the input file for the 'atorb' atomic structure solver.

        This method constructs a formatted input file required by the Barbieri/Van Hove
        'atorb' program (encapsulated in `libphsh`). It determines the electronic
        configuration of the specified element, handles noble gas core expansion,
        and sets up the radial grid and exchange-correlation parameters for the
        Dirac-Fock calculation.

        Parameters
        ----------
        element : str or int
            The chemical symbol (e.g., 'Cu') or atomic number (e.g., 29) of the target element.
        **kwargs : dict, optional
            Configuration options for the calculation:

            output : str
                Filename for the resulting charge density output (default: 'at_<symbol>.i').
            ngrid : int
                Number of points in the logarithmic radial grid (default: 1000).
                Higher values provide better numerical resolution near the nucleus.
            rel : int or bool
                Relativistic flag (default: 1).
                1 (or True): Solve Dirac equations (includes spin-orbit coupling).
                0 (or False): Solve non-relativistic Schrödinger equations.
            filename : str
                Filename for the generated input text file (default: 'atorb_<symbol>.txt').
            header : str
                Comment line at the top of the input file (default: auto-generated).
            method : str
                Exchange-correlation potential approximation (default: '0.d0' for Hartree-Fock).
                '0.d0': Hartree-Fock (HF).
                '1.d0': Local Density Approximation (LDA).
                '-alpha': X-alpha method (requires providing alpha value).
            relic : int
                Number of frozen core levels, `nfc` in the Fortran program (default: 0).
            mixing_SCF : float
                Mixing parameter for Self-Consistent Field convergence (default: 0.5).
            tolerance : float
                Convergence tolerance for orbital eigenvalues (default: 0.0005 Hartrees).
            ech : int
                Parameter for the exchange potential (default: 100).
            atorb_file : str or IO, optional
                Override the destination for the generated input file. Accepts a file path
                or a file-like object (e.g., StringIO) for buffered writes.
            xnum : float, optional
                Extra numeric parameter used by EEASiSSS input formatting (default: 100).
            ifil : int, optional
                Flag to read `vpert` from `vvalence`. Only used when fmt='rundgren' or 'eeasisss'
                (default: 0).
            fmt : str, optional
                Format of generated atorb input file; use 'vht' for Barbieri/Van Hove
                or 'rundgren'/'eeasisss' for EEASiSSS (default: 'vht').

        Examples
        --------
        >>> Atorb.gen_input('H',rel=False,filename="atorb.txt",output='at_H.i')
        >>> with open('atorb_H.txt', 'r') as f: print("".join(f.readlines())
        C*********************************************************************
        C  atorb input file: atorb_H.txt.
        C*********************************************************************
        i
        1 1000                   ! atomic number, points of the radial grid
        d
        0                        ! relativistic: 1 yes, 0 no
        x
        0.d0                     ! exchange: 0.d0 Hartree-Fock, 1.d0 LDA, -a X-alpha with the factor a
        a
        0 1 0.5 0.0005 100       ! frozen levels, levels, mixing, tolerance, ech
        1 0 0 -0.5 1 1.0         ! quantum numbers n l m -j s, electrons
        w
        at_H.i
        q

        Returns
        -------
        str
            The path to the generated input file.

        Notes
        -----
        The resulting file allows `libphsh` to solve the radial Dirac equation:

        .. math::
            H \\Psi = E \\Psi

        where density functional theory (DFT) or Hartree-Fock approximations define
        the potential.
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
        Execute the atomic structure calculation to obtain radial charge densities.

        This method serves as the primary driver for the program ``hartfock``.
        It either generates a new input file based on an element symbol or validates
        an existing input file, then starts ``hartfock``.

        The solver computes the radial wavefunctions :math:`\\phi_{n,l,j}(r)` and
        constructs the total spherical charge density :math:`\\rho(r)`.

        Parameters
        ----------
        **kwargs : dict, optional
            Keyword arguments passed to :meth:`gen_input` if `element` is provided.

            element : str or int
                Target element. If provided, an input file is generated on-the-fly.
            input : str
                Path to an existing atorb input file. Ignored if `element` is provided.
            output_dir : str
                Directory where the output file (containing phase shifts or charge densities)
                should be placed. Defaults to current directory.
            subroutine : callable
                A function of your own instead of ``hartfock``. It gets the path of the input file, and writes the
                density into the current directory, which is `output_dir` during the call. This is so for all threads
                of the program, so two such calls wait for each other, and other threads must not use relative names
                at this time.

        Returns
        -------
        str
            Path to the output file containing the calculated atomic charge densities.

        Raises
        ------
        ValueError
            If neither `element` nor `input` is specified.
        IOError
            If the output directory cannot be created or accessed.
        phaseshifts.bvh.ProgramsNotInstalled
            If ``hartfock`` is not installed. The input file is there, and the text has the command to install it.

        Examples
        --------
        >>> Atorb.calculate_Q_density(input='atorb_C.txt')
        'at_C.i'

        >>> Atorb.calculate_Q_density(element='H')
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
                raise IOError("Unable to create output directory due to {!r}".format(err))  # noqa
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
    def __init__(self, ifil=0, **kwargs):
        # set higher default number of grid points for EEASiSSS
        kwargs.setdefault("ngrid", 2000)
        kwargs["fmt"] = "eeasisss"
        Atorb.__init__(self, **kwargs)
        self.ifil = int(ifil) if isinstance(ifil, (bool, int)) else 0

    @property
    def ifil(self):
        """
        Returns flag for reading :code:`vpert` array from file :file:`vvalence`
        """
        return self._ifil

    @ifil.setter
    def ifil(self, ifil):
        """
        Sets whether to read :code:`vpert` array from :file:`vvalence`
        """
        try:
            self._ifil = int(ifil)
        except ValueError:
            pass

    def gen_conf_file(
        self,
        conf_file=("$ATLIB/hf.conf" if "ATLIB" in os.environ else "~/atlib/hf.conf"),
    ):
        """
        Generates hartfock conf file from EEASiSSSAtorb() object

        Parameters
        ----------
        conf_file : str
            Filepath for conf output file (default: '~/atlib/hf.conf').

        Examples
        --------
        >>> from phaseshifts.atorb import EEASiSSSAtorb
        >>> atorb = EEASiSSSAtorb()  # create an object instance
        >>> # create a config file in the default location
        >>> atorb.gen_conf_file()
        """
        Atorb.gen_conf_file(self, conf_file)

    def _conf_text(self):
        # add new section specific to EEASiSSS
        config = ConfigParser(allow_no_value=True)
        config.add_section("EEASiSSS")
        config.set("EEASiSSS", "# parameters specific to EEASiSSS backend")
        config.set("EEASiSSS", "ngrid", str(self.ngrid))  # override of base
        config.set("EEASiSSS", "ifil", str(self.ifil))

        f = StringIO()
        config.write(f)
        return Atorb._conf_text(self) + f.getvalue()

    def _get_conf_parameters(self, conf_file="~/atlib/hf.conf"):
        """
        Reads ``*.conf`` file for Atorb.gen_input() user-specified defaults and
        returns a dictionary of the relevant keyword arguments.

        Parameters
        ----------
        conf_file : str
            Path to ``*.conf`` file to read from. If the file does not exist
            then the function will attempt to read ``hf.conf`` from normal
            storage locations, including (in order):

                1. :envvar:`ATLIB` or ``~/atlib/``
                2. ``~/`` or ``%USERPROFILE%/``
                3. ``~/.phaseshifts/`` or ``%APPDATA%/phaseshifts``
                4. './'

        Returns
        -------
        Dictionary of keyword arguments for :py:meth:`Atorb.gen_input()`.

        """
        conf_file = expand_filepath(conf_file)

        config = ConfigParser()
        config.read([conf_file] + self._get_conf_lookup_dirs())

        conf_dict = {}
        conf_dict.update(config.items("DEFAULT"))
        conf_dict.update(config.items("EEASiSSS"))
        return conf_dict

    def get_conf_parameters(self, conf_file="~/atlib/hf.conf"):
        """
        Public wrapper to read EEASiSSS-specific configuration parameters.
        """
        return self._get_conf_parameters(conf_file)

    def _gen_input(self, element, conf_file=None):
        """Internal bound version of :py:meth:`EEEASiSSSAtorb.gen_input`"""
        if conf_file is not None:
            self.update_config(self.get_conf_parameters(conf_file))

        EEASiSSSAtorb.gen_input(
            element,
            ngrid=self.ngrid,
            rel=self.rel,
            exchange_method=self.exchange,
            relic=self.relic,
            mixing_SCF=self.mixing_SCF,
            tolerance=self.tolerance,
            xnum=self.xnum,
            ifil=self.ifil,
            atorb_file=self.__dict__.get("atorb_file", "inputA"),
            output=(self.__dict__["output"] if "output" in self.__dict__ else None),
            header=(self.__dict__["header"] if "header" in self.__dict__ else None),
            fmt=("eeasisss" if "fmt" not in self.__dict__ else self.__dict__["fmt"]),
        )

    @staticmethod
    def gen_input(elements=None, atorb_file="inputA", **kwargs):
        """
        :py:class:`EEASiSSSAtorb` override of :py:class:`Atorb` base class
        method which produces an input file for a set of elements rather
        than just individual ones.

        Parameters
        ----------
        elements : list
            List of elements to include in the generated input file. Each
            element can be either the atomic number, symbol, name or an
            :py:class:`phaseshifts.Element` instance.
        output : str, optional
            File string for atomic orbital output (default: 'at_<symbol>.i')
        ngrid : int, optional
            Number of points in radial grid (default: 1000)
        rel : bool, optional
            Specify whether to consider relativistic effects (default: True)
        atorb_file : str, optional
            Name for generated input file (default: 'inputA')
        header : str, optional
            Comment at beginning of input file (default: None)
        method : str or float, optional
            Exchange correlation method using either 0.0=Hartree-Fock,
            1.0=LDA, -alpha = float (default: 0.0)
        relic : int, optional
            Number of frozen core levels (default: 0)
        mixing_SCF : float, optional
            Self consisting field value (default: 0.5)
        tolerance : float, optional
            Eigenvalue tolerance (default: 0.0005)
        xnum : float, optional
            ??? (default: 100)
        ifil : int, optional
            flag to read :code:`vpert` array from :file:`vvalence` - possibly
            redundant. Only used when fmt='rundgren' or 'eeasisss' (default: 0)

        Returns
        -------
        Filename of input file once generated or else instance of StringIO
        object containing written input text. :code:`None` will be returned if
        the method failed to generate the input.

        Notes
        -----
        output can also be a StringIO() object to avoid saving to file.

        Examples
        --------
        >>> from phaseshifts.elements import ELEMENTS, SERIES
        >>>
        >>> # generate hartfock input file for InGaAs
        >>> InGaAs = ['In', 31, 'Arsenic']
        >>> EEASiSSS.gen_input(elements=InGaAs, atorb_file='~/atlib/InGaAs.hf')
        >>>
        >>> # generate hartfock input file for all halogens
        >>> halogens = [e for e in ELEMENTS if SERIES[e.series] == 'Halogens']
        >>> EEASiSSS.gen_input(halogens, atorb_file='$ATLIB/halogens.hf')
        >>>
        >>> # do likewise for all non-metals, but using hf.conf file parameters
        >>> non_metals = [e for e in ELEMENTS if SERIES[e.series] == 'Nonmetals']
        >>> EEASiSSS.gen_input(non_metals, atorb_file='./nonmetals.hf')
        """
        elements = elements or []
        io = StringIO()
        try:
            kwargs.pop("fmt", None)
            # generate buffer string of input for each element
            for element in set(elements):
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
        Not offered since version 1.0, because the library of EEASiSSS is not a part of this package. Nothing is written.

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
    """Return start indices for all substring occurrences."""
    return [m.start() for m in re.finditer(substring, string)]
