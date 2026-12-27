"""Help for names of older versions. The list of all of them is in docs/changes_in_version_1.rst."""

import warnings

CHANGES = "https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html"


class NotOffered(NotImplementedError):
    """A name of an older version which version 1 does not offer. The text says why and what to do."""


def warn_renamed(old, new, stacklevel=3):
    """Tell the user the new name."""
    warnings.warn("%s is an old name, use %s" % (old, new), DeprecationWarning, stacklevel=stacklevel)


def renamed(module, names):
    """Return a function ``__getattr__`` for a module with old names: {old name: (new name, function which gives it)}."""

    def __getattr__(name):
        if name in names:
            new, value = names[name]
            warn_renamed("%s.%s" % (module, name), new)
            return value()
        raise AttributeError("module %r has no attribute %r" % (module, name))

    return __getattr__


def not_offered(name, reason):
    """Return a function in place of an old one. The import works, but each call gives an error with the reason."""

    def function(*args, **kwargs):
        raise NotOffered("%s is not offered since version 1.0. %s See %s" % (name, reason, CHANGES))

    function.__name__ = name.split(".")[-1]
    function.__doc__ = "Not offered since version 1.0. " + reason
    return function
