"""Before 1.0 this package had a library of the program EEASiSSS of J. Rundgren. Version 1 does not have it."""

from .._old_names import not_offered

NOT_HERE = (
    "The program EEASiSSS of J. Rundgren is not a part of this package. phaseshifts.eeasisss.calculate(input_file, "
    "output_file) runs the version of 2021 in its own process, see: phaseshifts fetch-eeasisss. With an installed "
    "ViPErLEED you can use the backend 'viperleed' instead, see phaseshifts.backends."
)

__getattr__ = not_offered(__name__, NOT_HERE, ("eeasisss",))
