"""
The corrections for EEASiSSS of 2021.

As in :mod:`phaseshifts.bvh.corrections`, this file has no text of the program: only places, check sums and new
characters. The reasons and the size of each fault are in ``docs/eeasisss_package.rst``.
"""

import hashlib
import sys

from ..bvh import corrections as _shared
from ..bvh.corrections import Characters, Correction

# the four parts of the supplement: first line, line behind the last one, and check sum with line ends "\n"
PARTS = {
    "main.f90": (32, 115, "40905f543135c0678883fa5e4a404bd7542d2c591b708149338908809c48b5bf"),
    "eeasisss.f90": (115, 761, "0b31f8cd5537de951c072422b96462186663ab1d2100ad72bdf0c59c5f9ed67b"),
    "init.f90": (761, 1974, "7e2716d6567cd27980ad4d7faa4fe4ce6082badfea3865a3fbb7ab1c428ee69f"),
    "eeas.f90": (1974, 3360, "31d85a21abd2ceac1573b5855abeda7e7dc7fb58b8fbc5dac0c6674a5be357aa"),
}
SOURCES = {name: check for name, (_, _, check) in PARTS.items()}
PROGRAMS = {"eeasisss": ("init.f90", "main.f90", "eeasisss.f90"), "eeas": ("eeas.f90",)}

# The first program starts the second one with commands of Windows, waits, and makes the tables. Now it ends as soon as
# its files for the second one are written. phaseshifts starts the second one itself and reads its files with all
# digits. So no command shell is used. This changes no number, so it is not one of the corrections.
ALWAYS = [Characters("eeasisss.f90", 194, "105bd42ca7df2d3d", 3, 8, "stop !")]

CORRECTIONS = [
    Correction(
        "self-energy",
        "eeas: right weights if the nearest point of the table of the self-energy is above the value",
        [
            Characters("eeas.f90", 294, "01d7db1f3fb48afe", 20, 20, "-"),
            Characters("eeas.f90", 308, "a374e7c003d9b6ea", 20, 20, "-"),
        ],
    ),
    Correction(
        "radii",
        "eeasisss: no random choice of the radii. We take the largest ones with one common potential",
        [],
    ),
]
NAMES = [correction.name for correction in CORRECTIONS]

FLAGS = ["-O2", "-w"]
WIDTH = 132  # columns of a line in the free form
OFFICIAL = "a part of the supplement of 2021"
_THIS = sys.modules[__name__]


def version():
    """Return a check sum of everything which changes the programs. Another value needs a new build."""
    parts = [[c.name, [tuple(edit) for edit in c.edits]] for c in CORRECTIONS]
    text = repr((sorted(SOURCES.items()), [tuple(edit) for edit in ALWAYS], parts, FLAGS))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def correct(part, text, names):
    """Return the text of one part with the corrections of the given names. Change everything or nothing."""
    return _shared.correct(part, text, names, _THIS)
