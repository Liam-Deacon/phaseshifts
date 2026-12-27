"""Module for phaseshifts config and settings, typically defined by environment variables.

Notes
-----
Environment variables will be prefixed with :code:`PHASESHIFTS_` to namespace them and
avoid conflicts with other packages.

"""

# cspell:ignore TESTRUN

import json
import os


def load_bool_env_var(var_name, default="0"):  # type: (str, str) -> bool
    """Load boolean value from environment variable.

    Parameters
    ----------
    env_var : str
        Environment variable name.
    default : str
        The default value if environment variable is not set.

    Returns
    -------
    bool
        Boolean value of environment variable.

    """
    return bool(json.loads((os.environ.get(var_name) or default).lower()))


#: Internal readthedocs check to help determine execution environment
_READTHEDOCS = load_bool_env_var("READTHEDOCS")

#: Old name. Since version 1.0 an import never compiles anything, also with PHASESHIFTS_COMPILE_MISSING=1.
#: The command ``phaseshifts fetch-bvh`` fetches and compiles the programs.
COMPILE_MISSING = False

#: Whether to show debug messages
DEBUG = load_bool_env_var("PHASESHIFTS_DEBUG")

#: Controls whether to do a test execution run of phsh.py
TESTRUN = load_bool_env_var("PHASESHIFTS_TESTRUN")

#: Controls whether to profile phsh.py using cProfile when executing to understand performance
PROFILE = load_bool_env_var("PHASESHIFTS_PROFILE")
