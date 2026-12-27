"""The icons of the folder ``res`` as a Qt resource, so that ``:/name.png`` works in the ``.ui`` files.

The list is ``res/res.qrc``. The resource is made at the import, no compiler for resources is needed.
"""

import os
import re
import struct

from qtpy import QtCore

FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "res")


def _hash(name):
    """Hash of a name in the version 1 of the format of Qt."""
    value = 0
    for letter in name:
        value = ((value << 4) + ord(letter)) & 0xFFFFFFFF
        value = (value ^ ((value & 0xF0000000) >> 23)) & 0x0FFFFFFF
    return value


def _build(folder):
    """Return the tree, the names and the data of all files in res.qrc."""
    with open(os.path.join(folder, "res.qrc")) as handle:
        files = re.findall("<file>(.*?)</file>", handle.read())
    tree, names, data = struct.pack(">IHII", 0, 2, len(files), 1), b"", b""
    for name in sorted(files, key=_hash):
        with open(os.path.join(folder, name), "rb") as handle:
            content = handle.read()
        tree += struct.pack(">IHHHI", len(names), 0, 0, 1, len(data))
        names += struct.pack(">HI", len(name), _hash(name)) + name.encode("utf-16-be")
        data += struct.pack(">I", len(content)) + content
    return tree, names, data


qt_resource_struct, qt_resource_name, qt_resource_data = _build(FOLDER)
RESOURCES = [0x01, qt_resource_struct, qt_resource_name, qt_resource_data]


def qInitResources():
    """Make the icons available."""
    QtCore.qRegisterResourceData(*RESOURCES)


def qCleanupResources():
    """Remove the icons."""
    QtCore.qUnregisterResourceData(*RESOURCES)


qInitResources()
