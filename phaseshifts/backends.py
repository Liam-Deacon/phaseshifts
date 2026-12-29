"""The programs which can calculate phase shifts, and the choice of one of them by its name."""

import glob
import importlib.util
import os
import re
import shutil
import subprocess  # nosec B404
import sys
import tempfile

from phaseshifts.utils import check_writable, replace_file, same_file

EEASISSS_VIPERLEED_REQUIRED = (
    "This backend starts the program ViPErLEED, which has EEASiSSS and is not a part of phaseshifts. "
    "Install it with: pip install viperleed. EEASiSSS itself comes with 'viperleed-tensorleed', see "
    "https://www.viperleed.org. Then set the environment variable VIPERLEED_TENSORLEED to the folder of it."
)
TWO_WAYS = (
    "EEASiSSS is not a part of phaseshifts. There are two ways, and they give different numbers:\n"
    "The version of 2021 with an input file inputX. To see how to get it, type:\n  phaseshifts fetch-eeasisss\n"
    "The version of 2006 through an installed ViPErLEED with the files POSCAR and PARAMETERS:\n  pip install viperleed"
)


class BackendError(Exception):
    """Error raised when backend selection or execution fails. The command phsh ends with the exit status `status`."""

    status = 2


class PhaseShiftBackend:
    """Base interface for phase shift backends."""

    name = None

    def __init__(self, **kwargs):
        _ = kwargs

    def autogen_from_input(self, bulk_file, slab_file, tmp_dir=None, **kwargs):
        """Calculate phase shifts from the input files. Each backend has its own way."""
        raise NotImplementedError


class BVHBackend(PhaseShiftBackend):
    """
    The programs of Barbieri and Van Hove, which the command ``phaseshifts fetch-bvh`` installs.

    They were the default before version 2.0.
    """

    name = "bvh"

    def autogen_from_input(self, bulk_file, slab_file, tmp_dir=None, **kwargs):
        """Calculate phase shifts, see :meth:`phaseshifts.phsh.Wrapper.autogen_from_input`."""
        from phaseshifts.phsh import Wrapper

        return Wrapper.autogen_from_input(bulk_file, slab_file, tmp_dir=tmp_dir, **kwargs)


class CoreBackend(PhaseShiftBackend):
    """
    The library ``phaseshifts_core``, see :mod:`phaseshifts.core`. This is the default since version 2.0.

    It needs no Fortran and no other program.
    """

    name = "core"

    def autogen_from_input(self, bulk_file, slab_file, tmp_dir=None, **kwargs):
        """Calculate phase shifts, see :func:`phaseshifts.core.run`."""
        from phaseshifts import core
        from phaseshifts.model import CoordinatesError

        try:
            return core.run(bulk_file, slab_file, tmp_dir=tmp_dir, **kwargs)
        except (ImportError, CoordinatesError, NameError, ValueError) as error:  # PyYAML is optional too
            wrong = BackendError(str(error))
            wrong.status = getattr(error, "status", 2)
            raise wrong from error


def _viperleed_command():
    """Return the command of ViPErLEED, or None. The package is only looked up, not imported."""
    if importlib.util.find_spec("viperleed") is not None:
        return [sys.executable, "-m", "viperleed.calc"]
    program = shutil.which("viperleed")  # it can have its own environment
    return [program, "calc"] if program else None


def _write_viperleed_input(parameters_file, slab_file, folder):
    """
    Write the input files of ViPErLEED for its first section only, which calculates the phase shifts.

    This section also asks for the vibrations of the atoms and for the beams. The phase shifts do not depend on them.
    So if the user has no file for them beside the input files, any values will do.
    """
    shutil.copyfile(slab_file, os.path.join(folder, "POSCAR"))
    for source in (parameters_file, slab_file):
        for name in ("VIBROCC", "IVBEAMS", "EXPBEAMS.csv", "EXPBEAMS"):
            path = os.path.join(os.path.dirname(os.path.abspath(source)), name)
            if os.path.isfile(path):
                shutil.copyfile(path, os.path.join(folder, name))

    with open(parameters_file, encoding="utf-8") as handle:
        lines = [line.rstrip("\n") for line in handle if not re.match(r"\s*RUN\s*=", line)]
    lines.append("RUN = 0")
    if not os.path.isfile(os.path.join(folder, "VIBROCC")):
        for name in ("T_DEBYE", "T_EXPERIMENT"):
            if not any(re.match(r"\s*%s\s*=" % name, line) for line in lines):
                lines.append(name + " = 300")
    with open(os.path.join(folder, "PARAMETERS"), "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")

    if not glob.glob(os.path.join(folder, "*BEAMS*")):
        with open(os.path.join(folder, "IVBEAMS"), "w", encoding="utf-8") as handle:
            handle.write("h k\n1 0\n")


def _viperleed_errors(text):
    """Return the errors in the output of ViPErLEED, or its last lines if there are none."""
    lines = text.splitlines()
    errors = [new for old, new in zip(lines, lines[1:]) if old.startswith("### ERROR ###")]
    errors += [line for line in lines if re.match(r"[\w.]*(Error|Exception)\b", line)]
    return "\n".join("  " + line.lstrip("# ") for line in errors or lines[-15:])


def _run_viperleed(parameters_file, slab_file, workdir, output_file, verbose=False):
    """
    Let ViPErLEED calculate the phase shifts, and copy its file PHASESHIFTS to the output file.

    ViPErLEED is a separate program with its own licence. It runs in its own process with its normal command, and gets
    and gives files.
    """
    command = _viperleed_command()
    if command is None:
        raise BackendError(EEASISSS_VIPERLEED_REQUIRED)
    for name in (parameters_file, slab_file):
        if not os.path.isfile(name):
            raise BackendError("There is no input file '{}' for ViPErLEED.".format(name))

    output_path = os.path.join(workdir, output_file)
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    os.makedirs(workdir, exist_ok=True)
    if same_file(output_path, parameters_file) or same_file(output_path, slab_file):
        raise BackendError("The output file '{}' is also an input file. No file was written.".format(output_path))
    check_writable(output_path)
    folder = tempfile.mkdtemp(prefix="viperleed_", dir=os.path.abspath(workdir))
    _write_viperleed_input(parameters_file, slab_file, folder)

    environment = dict(os.environ)
    if environment.get("VIPERLEED_TENSORLEED"):  # ViPErLEED looks for a relative name in its own work folder
        environment["VIPERLEED_TENSORLEED"] = os.path.abspath(environment["VIPERLEED_TENSORLEED"])
    process = subprocess.run(  # nosec B603
        command + ["-y"],
        cwd=folder,
        env=environment,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        errors="replace",
        check=False,
    )
    if verbose:
        print(process.stdout)

    result = os.path.join(folder, "PHASESHIFTS")
    if process.returncode != 0 or not os.path.isfile(result):
        raise BackendError(
            "ViPErLEED (exit status {}) made no phase shifts. Its files are in '{}'. It says:\n{}{}".format(
                process.returncode,
                folder,
                _viperleed_errors(process.stdout),
                (
                    ""
                    if environment.get("VIPERLEED_TENSORLEED")
                    else "\nVIPERLEED_TENSORLEED is not set. It must be the "
                    "folder with EEASiSSS, see https://www.viperleed.org."
                ),
            )
        )
    replace_file(output_path, lambda name: shutil.copyfile(result, name))
    shutil.rmtree(folder, ignore_errors=True)
    return [output_path]


def _run_native_eeasisss(parameters_file, workdir, output_file, verbose=False, formatting=None):
    """
    Calculate with EEASiSSS of 2021. The log is ``logX`` beside the phase shifts.

    The result is one file for ViPErLEED, or one file for each type of atom with the formats "cleed" and "curve".
    """
    from phaseshifts import eeasisss

    formatting = str(formatting or "viperleed").lower()
    if formatting not in ("viper", "viperleed", "cleed", "curve"):
        raise BackendError("EEASiSSS has no format '{}'. Use viperleed, cleed or curve.".format(formatting))
    try:
        eeasisss.programs.require()
    except eeasisss.ProgramsNotInstalled as error:
        raise BackendError(str(error)) from error
    if not os.path.isfile(parameters_file):
        raise BackendError("There is no input file '{}' for EEASiSSS.".format(parameters_file))
    output_path = os.path.join(workdir, output_file)
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    log_path = os.path.join(os.path.dirname(output_path), "logX")
    try:
        result = eeasisss.calculate(parameters_file, output_path if formatting[:5] == "viper" else None, log_path)
    except (eeasisss.ProgramError, ValueError) as error:
        raise BackendError(str(error)) from error
    paths = [output_path]
    if formatting[:5] != "viper":
        try:
            paths = eeasisss.run.write_phases(result, os.path.dirname(output_path), formatting, [parameters_file])
        except ValueError as error:
            raise BackendError(str(error)) from error
    print("Phase shifts of {} (not of the version in ViPErLEED): '{}'".format(result.program, "', '".join(paths)))
    if formatting[:5] == "viper":
        print("Order of the atoms: {}".format(eeasisss.run.order(result.atoms)))
        print("ViPErLEED needs the order of the elements in POSCAR, and of SITE_DEF for the types of one element.")
    if verbose:
        print(result.log)
    return paths


def _native_eeasisss_is_installed():
    from phaseshifts import eeasisss

    return eeasisss.installed() is not None


class EEASiSSSBackend(PhaseShiftBackend):
    """
    EEASiSSS by J. Rundgren.

    There are two versions with different numbers. The mode "viperleed" takes the version of 2006 through an installed
    ViPErLEED. The mode "native" takes the version of 2021, see :mod:`phaseshifts.eeasisss`. The mode "auto" takes
    ViPErLEED if there is a slab file and ViPErLEED is installed, and otherwise the version of 2021.
    """

    name = "eeasisss"
    _valid_modes = ("auto", "native", "viperleed")

    def __init__(self, mode="auto", **kwargs):
        _ = kwargs
        self.mode = mode or "auto"

    def autogen_from_input(self, bulk_file, slab_file, tmp_dir=None, **kwargs):
        """Calculate phase shifts with the version of 2021 or with ViPErLEED, as the mode or the input says."""
        _ = bulk_file
        parameters_file = kwargs.get("backend_params")
        workdir = kwargs.get("backend_workdir") or tmp_dir or os.getcwd()
        output_file = kwargs.get("output_file") or "PHASESHIFTS"
        mode = str(self.mode or "auto").lower()

        if mode not in self._valid_modes:
            raise BackendError("eeasisss backend mode must be one of: {}.".format(", ".join(sorted(self._valid_modes))))
        if not parameters_file:
            raise BackendError(
                "eeasisss backend requires --backend-params <PARAMETERS> of ViPErLEED, or <inputX> of EEASiSSS of 2021."
            )
        viperleed = mode == "viperleed" or (mode == "auto" and slab_file and _viperleed_command() is not None)
        if mode == "auto" and not viperleed and not _native_eeasisss_is_installed():
            raise BackendError(TWO_WAYS)
        if not viperleed:
            return _run_native_eeasisss(
                parameters_file, workdir, output_file, kwargs.get("verbose"), kwargs.get("format")
            )
        if not slab_file:
            raise BackendError("eeasisss backend requires --slab <POSCAR>, the file of ViPErLEED.")
        return _run_viperleed(parameters_file, slab_file, workdir, output_file, verbose=kwargs.get("verbose"))


DEFAULT_NAME = CoreBackend.name  # without a name. It was "bvh" before version 2.0
DEFAULT_BACKENDS = {
    BVHBackend.name: BVHBackend,
    CoreBackend.name: CoreBackend,
    EEASiSSSBackend.name: EEASiSSSBackend,
}

ALIASES = {
    "vht": "bvh",
    "vanhove": "bvh",
    "barbieri": "bvh",
    "bvt": "bvh",
    "easisss": "eeasisss",
    "easiss": "eeasisss",
    "viperleed": ("eeasisss", {"mode": "viperleed"}),
    "viper": ("eeasisss", {"mode": "viperleed"}),
}


def register_backend(name, backend_cls, registry=None):
    """Register a backend class in the provided registry."""
    registry = registry or DEFAULT_BACKENDS
    registry[str(name).lower()] = backend_cls


def get_backend(name, registry=None, aliases=None):
    """Return a backend instance by name. None is the default, ``core``. Before version 2.0 it was ``bvh``."""
    registry = registry or DEFAULT_BACKENDS
    aliases = aliases or ALIASES
    key = str(name or DEFAULT_NAME).lower()
    init_kwargs = {}
    alias = aliases.get(key)
    if alias is not None:
        if isinstance(alias, tuple):
            key = alias[0]
            if len(alias) > 1 and alias[1]:
                init_kwargs = alias[1]
        else:
            key = alias
    backend_cls = registry.get(key)
    if backend_cls is None:
        available = ", ".join(sorted(registry.keys()))
        raise BackendError("Unknown backend '{}'. Available: {}.".format(name, available))
    if init_kwargs:
        return backend_cls(**init_kwargs)
    return backend_cls()
