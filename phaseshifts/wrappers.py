#!/usr/bin/env python

##############################################################################
# Author: Liam Deacon                                                        #
#                                                                            #
# Contact: liam.deacon@diamond.ac.uk                                         #
#                                                                            #
# Copyright: Copyright (C) 2014-2015 Liam Deacon                             #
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
"""Provide the calculation of phase shifts as classes."""

import os
from abc import ABCMeta, abstractmethod

from . import atorb, phsh
from ._compat import CHANGES, NotOffered
from .utils import FileUtils, work_folder


class Wrapper(metaclass=ABCMeta):
    """Abstract base wrapper class for generating phase shifts."""

    @abstractmethod
    def autogen_from_input(self, bulk_file, slab_file, tmp_dir=None, model_name=None, lmax=10, verbose=False, **kwargs):
        """Calculate phase shifts from the input files of the bulk and of the slab."""
        pass

    @abstractmethod
    def autogen_atorbs(self, elements=None, output_dir="."):
        """
        Calculate the densities of atoms.

        Parameters
        ----------
        elements : iterable of Element or str
            The elements.
        output_dir : str
            The folder for the files.

        Returns
        -------
        dict
            The path of the density for the symbol of each element.
        """

    @staticmethod
    def _destination(store=".", out_format=None):
        """Return the folder for the phase shift files."""
        dst = "."
        if out_format != "cleed":
            dst = FileUtils.expand_filepath(str(store))
        elif "CLEED_PHASE" in os.environ:
            return os.path.abspath(FileUtils.expand_filepath("$CLEED_PHASE"))
        return os.path.abspath(dst if os.path.isdir(dst) else ".")


class EEASiSSSWrapper(Wrapper):
    """Not offered since version 1.0, see :meth:`autogen_from_input`. The input files of the atoms still work."""

    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

    def autogen_atorbs(self, elements=None, output_dir="."):
        """
        Raise an error, because the atomic program of EEASiSSS is not a part of this package since version 1.0.

        Parameters
        ----------
        elements : iterable of Element or str
            The elements. Without one the result is an empty dictionary, as before.
        output_dir : str
            The folder for the files.

        Returns
        -------
        dict
            An empty dictionary, if there are no elements.
        """
        elements = elements or ()
        symbols = []
        for element in elements:
            symbol = getattr(element, "symbol", None)
            symbols.append(symbol if symbol is not None else str(element))
        EEASiSSSWrapper.calculate_Q_density(symbols, output_dir=output_dir)
        atomic_dict = {}
        for symbol in set(symbols):
            atomic_dict[symbol] = os.path.join(output_dir, "chgden%s" % symbol)
        return atomic_dict

    @staticmethod
    def calculate_Q_density(elements, output_dir="."):
        """Call the method of the same name in :class:`phaseshifts.atorb.EEASiSSSAtorb`."""
        return atorb.EEASiSSSAtorb.calculate_Q_density(elements=elements, output_dir=output_dir)

    def autogen_from_input(self, bulk_file, slab_file, tmp_dir=None, model_name=None, lmax=10, verbose=False, **kwargs):
        """Raise an error which names the two ways with EEASiSSS. The arguments are those of :class:`BVHWrapper`."""
        raise NotOffered(
            "The class EEASiSSSWrapper needs an EEASiSSS inside of phaseshifts, which version 1.0 does not have. "
            "For the version of 2021 use phaseshifts.eeasisss.calculate, see: phaseshifts fetch-eeasisss. "
            "Or use an installed ViPErLEED with its files POSCAR and PARAMETERS: phaseshifts.backends.get_backend"
            "('viperleed').autogen_from_input(None, 'POSCAR', backend_params='PARAMETERS'). See " + CHANGES
        )


class BVHWrapper(Wrapper):
    """Phase shifts with the programs of Barbieri and Van Hove."""

    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

    def autogen_atorbs(self, elements=None, output_dir="."):
        """
        Calculate the densities of atoms with ``hartfock``. A file at_<symbol>.i which is there already is used.

        Parameters
        ----------
        elements : iterable of Element or str
            The elements.
        output_dir : str
            The folder for the files.

        Returns
        -------
        dict
            The path of the density for the symbol of each element.
        """
        elements = elements or []
        symbols = []
        for element in elements:
            symbol = getattr(element, "symbol", None)
            symbols.append(symbol if symbol is not None else str(element))
        atomic_dict = {}
        for elem in set(symbols):
            at_file = atorb.find_density(elem, output_dir)
            if at_file is None:
                print("\nCalculating atomic charge density for %s..." % elem)
                atomic_dict[elem] = atorb.Atorb.calculate_Q_density(element=elem, output_dir=output_dir)
            else:
                atomic_dict[elem] = at_file
        return atomic_dict

    def autogen_from_input(self, bulk_file, slab_file, tmp_dir=None, model_name=None, lmax=10, verbose=False, **kwargs):
        """
        Generate phase shifts from a slab/cluster input file.

        Parameters
        ----------
        slab_file : str
            Path to the cluster slab MTZ input file.
        bulk_file : str
            Path to the cluster bulk MTZ input file.
        tmp_dir : str
            Folder for the intermediate files. They stay there, and densities ``at_*.i`` in it are used again. Two
            runs cannot use it at the same time. Without it each run has a new folder, which is deleted at the end.
        store : bool or int
            Specify whether to keep generated files.
        format : str
            Specify formatting of generated phase shift files
        range : tuple(float, float, float)
            Specify the energy of the start, stop and step in eV.
        model_name : str
            Name of model.

        Returns
        -------
        output_files : list(str)
            A list of phase shift output filenames, in the folder `tmp_dir`. Without this folder they are the names of
            the copies.
        """
        _ = model_name
        with work_folder(tmp_dir) as folder:
            phsh_files, destination = self._calculate(bulk_file, slab_file, folder, lmax, verbose, **kwargs)
        return phsh_files if tmp_dir else [os.path.join(destination, os.path.basename(name)) for name in phsh_files]

    def _calculate(self, bulk_file, slab_file, tmp_dir, lmax, verbose, **kwargs):
        """Do the work of autogen_from_input. Return the names of the files and the folder of their copies."""
        out_format = (kwargs.pop("format", None) or "").lower() or None
        store = self._destination(kwargs.pop("store", "."), out_format)
        lmax = lmax if isinstance(lmax, int) else 10
        return phsh.Wrapper._calculate(
            bulk_file, slab_file, tmp_dir, store=store, format=out_format, lmax=lmax, verbose=verbose, **kwargs
        )
