#!/usr/bin/env python

##############################################################################
# Author: Liam Deacon                                                        #
#                                                                            #
# Contact: liam.deacon@diamond.ac.uk                                         #
#                                                                            #
# Copyright: Copyright (C) 2014-2015 Liam Deacon                                  #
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

"""Provides an abstract factory class for phase shift calculations."""

import sys

from .backends import CoreBackend
from .wrappers import BVHWrapper, EEASiSSSWrapper


class PhaseshiftFactory:
    """
    Class for backend selection: "core", "bvh" or "eeasisss".

    Another name gives a message and the default. This is "core" since version 2.0, and was "bvh" before.
    """

    backend = None  # type: object

    def __init__(self, backend, **kwargs):
        """Initialize the factory with a backend identifier."""
        package = str(backend).lower()
        self.__dict__.update(kwargs)
        self.phsh_files = []
        if package in ("vht", "bvh", "van hove", "barbieri", "bvt"):
            self.backend = BVHWrapper()
        elif package in ("eeasisss", "rundgren", "viperleed", "viper"):
            self.backend = EEASiSSSWrapper()
        else:
            if package != "core":
                sys.stderr.write("Invalid package selected - using default (core, before version 2.0 it was BVH)\n")
                sys.stderr.flush()
            self.backend = CoreBackend()

    def _require_attrs(self, *names):
        missing = [name for name in names if not hasattr(self, name)]
        if missing:
            raise AttributeError("Missing required phaseshift inputs: {}".format(", ".join(missing)))

    def create_atorb_files(self):
        """Generate atomic orbital input files for the configured backend."""
        raise NotImplementedError("create_atorb_files is not implemented.")

    def get_phase_shift_files(self):
        """Return a list of generated phase shift files."""
        self._require_attrs(
            "bulk_file",
            "slab_file",
            "tmp_dir",
            "lmax",
            "format",
            "store",
            "range",
        )
        return self.backend.autogen_from_input(
            self.bulk_file,
            self.slab_file,
            tmp_dir=self.tmp_dir,
            lmax=self.lmax if self.lmax == "auto" else int(self.lmax),
            format=self.format,
            store=self.store,
            range=self.range,
        )
