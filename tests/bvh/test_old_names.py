"""The names of older versions in phaseshifts.lib: they work, or they say what to do."""

import importlib
import inspect
import os
import shutil
import subprocess
import sys
from importlib.machinery import EXTENSION_SUFFIXES

import pytest

import phaseshifts.bvh

FIVE = {
    "hartfock": ["input_file"],
    "cavpot": [
        "mtz_string", "slab_flag", "atomic_file", "cluster_file", "mufftin_file", "output_file", "info_file",
    ],
    "phsh_cav": ["mufftin_file", "phasout_file", "dataph_file", "zph_file"],
    "phsh_wil": ["mufftin_file", "phasout_file", "dataph_file", "zph_file"],
    "phsh_rel": ["mufftin_file", "phasout_file", "dataph_file", "inpdat_file"],
}  # fmt: skip

NOT_OFFERED = [
    ("phaseshifts.lib", "FORTRAN_LIBS"),
    ("phaseshifts.lib", "compile_f2py_shared_library"),
    ("phaseshifts.lib.libphsh", "sumax"),
    ("phaseshifts.lib.libphsh", "hb"),
    ("phaseshifts.lib.hartfock", "hartfock"),
    ("phaseshifts.lib.hartfock", "abinitio"),
    ("phaseshifts.lib.phsh", "phsh_rel"),
    ("phaseshifts.lib.phsh", "calcbf"),
    ("phaseshifts.lib._fortran_lib", "LIBPHSH_MODULE"),
    ("phaseshifts.lib._distutils_compat", "ensure_distutils"),
    ("phaseshifts.lib._f2py_shim", "main"),
    ("phaseshifts.lib.helpers.split_ab", "split_ab"),
    ("phaseshifts.lib.EEASiSSS", "eeasisss"),
    ("phaseshifts.lib.EEASiSSS.EEASiSSS", "eeasisss"),
    ("phaseshifts.lib.EEASiSSS.hf", "main"),
]


@pytest.mark.parametrize("name", sorted(FIVE))
def test_the_five_functions_have_the_old_names_and_arguments(name):
    from phaseshifts.lib import libphsh

    function = getattr(libphsh, name)
    if name in ("hartfock", "cavpot"):
        assert function is getattr(phaseshifts.bvh, name)
    assert [n for n in inspect.signature(function).parameters if not n.startswith("_")] == FIVE[name]


@pytest.mark.parametrize("module, name", NOT_OFFERED)
def test_a_name_which_is_not_offered_says_why(module, name):
    module = importlib.import_module(module)
    with pytest.raises(NotImplementedError, match="not offered since version 1.0. .{30}"):
        getattr(module, name)
    assert not hasattr(module, "__no_such_name__")


def test_an_unknown_name_of_the_package_is_a_normal_error():
    import phaseshifts.lib

    with pytest.raises(AttributeError):
        phaseshifts.lib.nothing  # noqa: B018 - the name is the test
    with pytest.raises(ImportError):
        importlib.import_module("phaseshifts.lib.nothing")


@pytest.mark.parametrize("line", ["from phaseshifts.lib import libphsh", "import phaseshifts.lib.libphsh as libphsh"])
def test_a_compiled_library_of_an_old_version_is_not_used(tmp_path, line):
    """pip does not delete a library which an old version compiled at its first import."""
    folder = tmp_path / "phaseshifts"
    shutil.copytree(os.path.dirname(phaseshifts.__file__), str(folder), ignore=shutil.ignore_patterns("__pycache__"))
    old = folder / "lib" / ("libphsh" + EXTENSION_SUFFIXES[0])
    old.write_bytes(b"compiled by an old version")
    code = "import sys; sys.path.insert(0, %r); %s; print(libphsh.__file__, libphsh.cavpot.__module__)"
    result = subprocess.run(
        [sys.executable, "-c", code % (str(tmp_path), line)],
        check=False,
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.split()[0] == str(folder / "lib" / "libphsh.py")
    assert result.stderr.count("Please delete it") == 1 and str(old) in result.stderr
