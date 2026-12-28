"""The command ``python -m phaseshifts.eeasisss``."""

import sys

from ..bvh.__main__ import main as _main
from . import programs


def main(arguments=None):
    """Run the command. Its options are those of ``python -m phaseshifts.bvh``."""
    return _main(arguments, programs)


if __name__ == "__main__":
    sys.exit(main())
