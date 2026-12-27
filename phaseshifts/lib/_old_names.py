"""Clear errors for the names of older versions which version 1 does not offer."""

from phaseshifts._compat import NotOffered


def not_offered(module, reason, names=None):
    """
    Return a function ``__getattr__`` for a module. Use of an old name gives an error with the reason.

    Without ``names`` this is each public name. A package needs the names, or the import of its modules would fail.
    """

    def __getattr__(name):
        if name.startswith("_") or (names is not None and name not in names):
            raise AttributeError("module '%s' has no attribute '%s'" % (module, name))
        raise NotOffered("%s.%s is not offered since version 1.0. %s" % (module, name, reason))

    return __getattr__
