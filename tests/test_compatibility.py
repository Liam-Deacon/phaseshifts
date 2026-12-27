"""
Every public name of the versions before 1.0 still has a clear meaning.

old_interface.txt has the 447 public names of 0.1.8, of the last development version and of its repair, and the 60 names
of the compiled library libphsh, with their arguments. Each name has one of four levels:

1. the same as before
2. the same from outside, with new work inside
3. an old name, which works and gives a DeprecationWarning with the new name
4. not offered any more for safety. The use of the name gives an error with the reason
"""

import ast
import hashlib
import importlib
import importlib.util
import inspect
import json
import os
import sys
import warnings
from unittest import mock

import pytest

import phaseshifts
from phaseshifts._compat import NotOffered

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES_SHA256 = "8131c9feebfb52fcb7194a9cc79d65916aa9579c384b674fecef28e9f6b8640e"
PACKAGE = os.path.dirname(os.path.abspath(phaseshifts.__file__))


def read_list():
    """Return {name: (level, [arguments of the versions])}."""
    names = {}
    with open(os.path.join(HERE, "old_interface.txt")) as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                level, name, arguments = line.rstrip("\n").split(" ", 2)
                assert name not in names
                names[name] = int(level), arguments.split(" | ")
    return names


OLD = read_list()


class Source(object):
    """The names of a module from its source. For the modules which need PyQt, if it is not installed."""

    def __init__(self, module):
        path = os.path.join(PACKAGE, *module.split(".")[1:])
        with open(
            os.path.join(path, "__init__.py") if os.path.isdir(path) else path + ".py", encoding="utf-8"
        ) as handle:
            self.names = self._names(ast.parse(handle.read()).body)

    @classmethod
    def _names(cls, body):
        names = {}
        for node in body:
            if isinstance(node, ast.ClassDef):
                names[node.name] = cls._names(node.body)
            elif isinstance(node, ast.FunctionDef):
                names[node.name] = node
            elif isinstance(node, ast.Assign):
                targets = [name for target in node.targets for name in getattr(target, "elts", [target])]
                names.update((target.id, node) for target in targets if isinstance(target, ast.Name))
            elif isinstance(node, (ast.Import, ast.ImportFrom)):
                names.update((alias.asname or alias.name, node) for alias in node.names)
            elif isinstance(node, (ast.Try, ast.If)):
                names.update(cls._names(node.body + node.orelse))
        return names

    def get(self, parts):
        value = self.names
        for part in parts:
            value = value[part]
        return value


def find_module(name):
    """Return the longest part of a dotted name which is a module, and the parts behind it."""
    parts = name.split(".")
    length = 1
    while length < len(parts) and hasattr(sys.modules.get(".".join(parts[:length])), "__path__"):
        if importlib.util.find_spec(".".join(parts[: length + 1])) is None:
            break
        length += 1
        if importlib.util.find_spec(".".join(parts[:length])).submodule_search_locations:
            importlib.import_module(".".join(parts[:length]))
    return ".".join(parts[:length]), parts[length:]


def find(name):
    """Return the object with this name, or its source."""
    module, parts = find_module(name)
    try:
        value = importlib.import_module(module)
    except ImportError as error:
        assert ".gui" in module, error  # needs PyQt
        return Source(module).get(parts)
    for part in parts:
        static = inspect.getattr_static(value, part, None) if inspect.isclass(value) else None
        value = getattr(value, part) if static is None or callable(static) or is_method(static) else static
    return value


def is_method(value):
    return isinstance(value, (classmethod, staticmethod))


def signature(value):
    """Return the arguments as inspect.Signature."""
    if not isinstance(value, ast.FunctionDef):
        return inspect.signature(value)
    value.decorator_list, value.returns, value.body = [], None, [ast.Pass()]
    for argument in value.args.args + value.args.kwonlyargs:
        argument.annotation = None
    value.args.defaults = [ast.Constant(None) for _ in value.args.defaults]
    space = {}
    exec(compile(ast.fix_missing_locations(ast.Module([value], [])), "<source>", "exec"), space)  # nosec
    return inspect.signature(space[value.name])


def old_calls(arguments, keywords):
    """
    Return the calls (args, kwargs) which fit to a list as "(self, one, two=, *args, **kwargs)".

    Only the keywords of the last version count, because some arguments had other names in 0.1.8.
    """
    names = [name.strip() for name in arguments.strip("()").split(",") if name.strip()]
    needed = [name for name in names if "=" not in name and "*" not in name]
    known = [name.rstrip("=") for name in names if "*" not in name]
    more = [0] if any(name.startswith("*") and not name.startswith("**") for name in names) else []
    any_name = {"a_name_of_the_user": 0} if any(name.startswith("**") for name in names) else {}
    yield needed, {}
    yield known + more, {}
    if set(known) <= set(name.rstrip("=") for name in keywords.strip("()").split(", ")):
        yield known[:1], dict(dict.fromkeys(known[1:], 0), **any_name)


def check_arguments(name, value, arguments, keywords):
    """The object accepts each old call."""
    if arguments == "class":
        assert isinstance(value, (type, dict)), name
    elif arguments != "value" and (callable(value) or is_method(value) or isinstance(value, ast.FunctionDef)):
        new = signature(value)
        method = name.split(".")[-2][0].isupper()
        for args, kwargs in old_calls(arguments, keywords):
            if method and args[:1] in (["self"], ["cls"]) and list(new.parameters)[:1] != args[:1]:
                args = args[1:]  # a class method or static method, or a method of a class with the instance
            new.bind(*args, **kwargs)


def test_list_is_complete():
    """No name was taken out of the list or changed. The sum is from the inventory, see the next test."""
    library = [name for name in OLD if name.startswith("phaseshifts.lib.libphsh.")]
    assert (len(OLD), len(library)) == (447 + 60, 60)
    names = "\n".join(sorted(set(OLD) - set(library)))
    assert hashlib.sha256(names.encode()).hexdigest() == NAMES_SHA256
    assert {level for level, _ in OLD.values()} == {1, 2, 3, 4}


@pytest.mark.skipif(not os.environ.get("PHASESHIFTS_OLD_INTERFACE"), reason="needs the inventory of the old versions")
def test_each_name_of_the_inventory_is_in_the_list():
    """PHASESHIFTS_OLD_INTERFACE is the file old-interface.json, which a program made from the old versions."""
    with open(os.environ["PHASESHIFTS_OLD_INTERFACE"]) as handle:
        inventory = json.load(handle)
    names = "\n".join(sorted(set().union(*[version["api"] for version in inventory.values()])))
    assert hashlib.sha256(names.encode()).hexdigest() == NAMES_SHA256
    for version in inventory.values():
        for name, arguments in version["api"].items():
            assert name in OLD
            # the names of the arguments of the old routines are not in this repository
            assert arguments in OLD[name][1] or OLD[name] == (4, ["value"]), name


@pytest.mark.parametrize("name", [name for name in OLD if OLD[name][0] in (1, 2)])
def test_name_is_the_same(name):
    """The name is there without a warning, and accepts all old arguments."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        value = find(name)
    for arguments in OLD[name][1]:
        check_arguments(name, value, arguments, OLD[name][1][-1])


USE = {  # calls of the old names. The names of the periodic table and of the window need PyQt
    "phaseshifts.leed.CLEED_validator": lambda value: value(),
    "phaseshifts.leed.CLEED_validator.is_CLEED_file": lambda value: value(__file__),
    "phaseshifts.leed.CLEED_validator.validate": lambda _: find("phaseshifts.leed.CLEED_validator")(),
    "phaseshifts.gui.PeriodicTable.determineGuiFrontend": lambda value: value(),
    "phaseshifts.gui.PeriodicTable.elements_dict": len,
}


@pytest.mark.parametrize("name", [name for name in OLD if OLD[name][0] == 3])
def test_old_name_has_a_hint(name, monkeypatch):
    """The name works, and the warning has the new one."""
    module, _ = find_module(name)
    try:
        importlib.import_module(module)
    except ImportError as error:
        pytest.skip(str(error))
    if name.endswith(".main"):
        monkeypatch.setattr("phaseshifts.gui.__main__.main", lambda argv: 0)
        monkeypatch.setattr("phaseshifts.gui.PeriodicTable.PeriodicTableDialog", lambda: None)
        monkeypatch.setattr("qtpy.QtWidgets.QApplication", mock.MagicMock())
    with pytest.warns(DeprecationWarning, match="is an old name, use "):
        value = find(name)
        USE.get(name, lambda function: function())(value)
    for arguments in OLD[name][1]:
        check_arguments(name, value, arguments, OLD[name][1][-1])


@pytest.mark.parametrize("name", [name for name in OLD if OLD[name][0] == 4])
def test_name_which_is_not_offered_says_why(name, tmp_path, monkeypatch):
    """The module can be imported. The name or its use is an error with the reason, and nothing is written."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("ATLIB", str(tmp_path))
    module, parts = find_module(name)
    importlib.import_module(module)
    if parts[0] == "ProxyTransport":
        name = ".".join([module, parts[0]])  # its methods need an object of the class
    calls = list(old_calls(OLD[name][1][-1], "")) if "(" in OLD[name][1][-1] else [([], {})]
    with pytest.raises(NotOffered) as error:
        find(name)(*[["Ni"] if argument == "elements" else argument for argument in calls[-1][0]])
    text = str(error.value)
    assert "version 1.0" in text and len(text) > 80
    assert os.listdir(str(tmp_path)) == []
