#!/usr/bin/env python
"""
The settings of the user, which are kept in a file.

Created on 4th February 2014.

@author: Liam Deacon

@contact: liam.deacon@diamond.ac.uk

@copyright: Copyright 2014 Liam Deacon

@license: MIT License

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to
do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

import ast
import configparser
import contextlib
import json
import sys
from os.path import expandvars, join

ERROR_LOADING_CONFIG = "Error loading %s in config file - %s\n"


def read_config(filename):
    """
    Read a settings file.

    Parameters
    ----------
    filename : str
        The path of the file.

    Returns
    -------
    configparser.ConfigParser
        The sections of the file. The sign % has no meaning in a value, because paths can have it.

    Raises
    ------
    OSError
        If the file cannot be opened.
    configparser.Error, UnicodeError
        If it is not a settings file.
    """
    config = configparser.ConfigParser(interpolation=None)
    with open(filename, encoding="utf-8-sig") as handle:
        config.read_file(handle)
    return config


def text_for_file(text):
    """
    Return a text as :func:`load_options` needs it to give the same text back.

    Parameters
    ----------
    text : str
        Any text, for example a path.

    Returns
    -------
    str
        The same text, or a text of JSON if the file would lose something, for example a blank at the end.
    """
    same = text == text.strip() and text.isprintable() and not text.startswith('"')
    return text if same else json.dumps(text)


def _value(text, kind):
    """Return the value of this type for a text in the settings file. The text is never run as code."""
    if kind is str:
        with contextlib.suppress(ValueError):  # quotation marks from another source stay
            if text.startswith('"') and text_for_file(json.loads(text)) == text:
                return json.loads(text)
        return text
    value = ast.literal_eval(text)
    if kind is bool and value not in (0, 1):
        raise ValueError("%s is not True or False" % text)
    return kind(value)


def load_options(config, section, options):
    """
    Give the values in a section of the settings file to the window. The text is never run as code.

    Parameters
    ----------
    config : configparser.ConfigParser
        The settings file.
    section : str
        The name of the section.
    options : dict
        For each name the type of its value and a function which gets the value. A number or a truth value is a literal
        of Python, for example ``0.5`` or ``True``. A text is as it is in the file, see :func:`text_for_file`.

    Notes
    -----
    A missing or wrong value is a message on the standard error stream, and the other ones are still used.
    """
    for option, (kind, use) in options.items():
        try:
            use(_value(config.get(section, option), kind))
        except Exception as err:  # pylint: disable=broad-except
            sys.stderr.write(ERROR_LOADING_CONFIG % (option, err))
            sys.stderr.flush()


class Settings:
    """Class to hold settings."""

    if sys.platform == "win32":  # windows paths and environment variables
        DEFAULT_PATH = join(expandvars("%HOMEDRIVE%%HOMEPATH%"), ".phaseshifts")
    else:  # assume unix environment variables and paths
        DEFAULT_PATH = join(expandvars("${HOME}"), ".phaseshifts")
    DEFAULT_LOGFILE = join(DEFAULT_PATH, "log.txt")

    def __init__(
        self,
        grid=1000,
        mixing=0.5,
        tolerence=0.0005,
        ech=100,
        relic=0.0,
        atorb_exchange=0.0,
        relativistic_atorb=True,
        write_files=False,
        delete_files_after_use=False,
        filepath=DEFAULT_PATH,
        mufpot_exchange=0.0,
        mufpot_nh=10,
        phsh_method="Relativistic",
        phsh_format="CLEED",
        logfile=DEFAULT_LOGFILE,
        logging=True,
        **kwargs,
    ):
        """Set the default values."""
        self.members_dict = {
            "grid": "int",
            "mixing": "float",
            "tolerence": "float",
            "ech": "float",
            "relic": "float",
            "atorb_exchange": "float",
            "relativistic_atorb": "bool",
            "write_files": "bool",
            "delete_files_after_use": "bool",
            "filepath": "str",
            "mufpot_exchange": "float",
            "mufpot_nh": "int",
            "phsh_method": "str",
            "phsh_format": "str",
            "logfile": "str",
            "logging": "bool",
        }

        self.grid = grid
        self.mixing = mixing
        self.tolerence = tolerence
        self.ech = ech
        self.relic = relic
        self.atorb_exchange = atorb_exchange
        self.relativistic_atorb = relativistic_atorb
        self.write_files = write_files
        self.delete_files_after_use = delete_files_after_use
        self.filepath = filepath
        self.mufpot_exchange = mufpot_exchange
        self.mufpot_nh = mufpot_nh
        self.phsh_method = phsh_method
        self.phsh_format = phsh_format
        self.logfile = logfile
        self.logging = logging

        # add extra arguments
        for name, value in kwargs.items():
            self.members_dict[name] = type(value).__name__

        self.__dict__.update(kwargs)  # update class dictionary

    def update(self, **kwargs):
        """Set the values which have the type of the setting. A value of another type changes nothing."""
        for name, value in kwargs.items():
            if name not in self.members_dict:
                raise TypeError("There is no setting with the name '%s'" % name)
            if self.members_dict[name] in [kind.__name__ for kind in type(value).__mro__]:
                setattr(self, name, value)
