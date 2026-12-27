"""Before 1.0 this module called the library EEASiSSS of J. Rundgren. Version 1 does not have it."""

from . import NOT_HERE
from .._old_names import not_offered

__getattr__ = not_offered(__name__, NOT_HERE)
