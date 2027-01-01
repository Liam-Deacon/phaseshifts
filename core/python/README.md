# phaseshifts-core for Python

The three parts of [phaseshifts-core](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/README.md) from Python: free atoms, potentials of the atoms in a
crystal or slab from the densities of free atoms, and the phase shifts of these potentials for low-energy
electron diffraction. [The guide](https://liam-deacon.github.io/phaseshifts/library/) has lessons, a calculator for the
browser and the [detailed reference](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/docs/details.md) with the method, the input and all warnings. This page
describes only what is different in Python.

    pip install phaseshifts-core

There are wheels for Python 3.9 or newer on Linux, macOS and Windows with a 64 bit Intel or Arm processor. For the
command `phsh`, with the files of LEED programs like CLEED and ViPErLEED, install the package
[phaseshifts](https://pypi.org/project/phaseshifts/). It installs this library too.

This is the first version of a new library. It was compared with published values and with one other program for phase
shifts, not with experiments. It does not calculate spot intensities, magnetism or self-consistent crystals. Large parts of the library, its tests and its texts were made with AI tools.
[The sources](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/PROVENANCE.md) say how it was written, and what was not used.

```python
import numpy as np
from phaseshifts_core import Site, crystal, free_atom, phases

nickel = free_atom(28).atom()  # or Atom(r, density, ...) with a density from another program
cell = 3.52 / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])  # one vector in each row
result = crystal([nickel], cell, [Site([0, 0, 0], kind=0)], length_unit="angstrom")
energies = result.energies_hartree([50, 100, 200], energy_unit="ev")  # from the vacuum into the crystal
print(phases(result.potential(0), energies, l_max=5, energy_unit="hartree").mean_rad.round(3))
```

One row for each energy, one column for each l:

```text
[[-1.354 -0.412 -0.102  0.411  0.079  0.014]
 [ 1.302 -0.768 -0.114  0.821  0.278  0.09 ]
 [ 0.709 -1.217 -0.195  1.234  0.555  0.277]]
```

## Functions

| | |
| --- | --- |
| `free_atom(protons, charge=0.0, shells=None, *, model="relativistic", sphere_bohr=None, ...)` | A free atom or ion. `shells`: list of (n, l, electrons). `result.atom()` is the `Atom` for `crystal`. Also `summary` (energies, estimated errors), `levels`, `r_bohr`, `density_per_bohr3`. `model="hartree_fock"`: exact exchange in the free atom, another model and not a better one in every case, see the [detailed reference](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/docs/details.md#another-model-hartree-fock) |
| `configuration(protons, charge=0)` | The shells which `free_atom` takes without `shells`, to change them. None if the table does not contain the ion |
| `Atom(r, density, protons, electrons, *, length_unit)` | A kind of free atom. The density has the same unit of length: electrons per cubic Bohr or per cubic Angstrom |
| `Site(position, kind, radius=0.0)` | An atom of the cell. `kind` is the index in the list of atoms. Lengths have the unit which is given to `crystal`. Radius 0 is the default radius |
| `crystal(atoms, cell, sites, *, length_unit, bulk=None, ...)` | The potentials. `cell` has three rows for a crystal and two for a slab. `bulk` is the result for the bulk of a slab |
| `result.summary`, `result.spheres[i]`, `result.warnings` | Constants and errors, values for site i (look at the radii), and the warnings as numbers and texts |
| `result.curves(i)` | Radii, potential, Coulomb part and density of site i |
| `result.potential(i)`, `result.energies_hartree(vacuum, *, energy_unit)` | The potential of site i and the energies for `phases`. The energies in the crystal are the ones in the vacuum minus the constant. Make this shift once |
| `Potential(r, v, radius, *, charge, length_unit, energy_unit, extend=False)` | A potential from another program |
| `phases(potential, energies, l_max, *, energy_unit, ...)` | `up_rad`, `down_rad`, `mean_rad`, `coherence`, `error_rad`, `mesh_error_rad`, each with the shape (energies, l_max + 1) |
| `make_continuous(phases)` | New `Phases` with multiples of pi added, and the largest change which is left |

`help(phaseshifts_core)` shows all options. They have the names and defaults of the core.

**Units.** `length_unit` is `"bohr"` or `"angstrom"`, `energy_unit` is `"hartree"`, `"rydberg"` or `"ev"`.
There is no default: without them there is a `TypeError`. The options `first_radius_bohr`,
`max_error_hartree` and `sphere_bohr` (charge and radius) have their unit in the name. **All results are in Bohr, Hartree and radian**, for all
units of the input, and their names say so. Conversion: CODATA 2022, 0.529177210544 Angstrom,
27.211386245981 eV, 2 Rydberg.

**Arrays.** NumPy arrays or lists of numbers, of any order, step and type which NumPy converts without
loss of the kind (integers yes, complex numbers and text no). They are copied. An array with masked entries
and a masked number are a `ValueError`. Units of other packages are not read. The arrays of the results are read-only:
`np.degrees(p.mean_rad)` makes a new array.

**Errors.** `PhaseShiftError` is a `ValueError` with the text of the core and `code` (the number in
[phaseshifts.h](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/include/phaseshifts.h)), `which` (for example the site) and `value`, see
`help(phaseshifts_core.PhaseShiftError)`. Other mistakes are
a `TypeError`, a `ValueError` (for example a wrong shape) or an `IndexError`. Too little memory is a
`MemoryError`, for the atoms (number 34) with the text of the core. What to do for the errors of
`free_atom` is in the [detailed reference](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/docs/details.md#errors). The numbers 12, 13 and 32 of the header do not
occur: 12 is about pointers, and an internal error would be a `PanicException` of PyO3 (or number 44).

**Warnings.** `PhaseShiftWarning` with `code`. Python shows the same warning from the same line only once, so in a loop
look at `result.warnings`. To stop at each one: `warnings.simplefilter("error", PhaseShiftWarning)`. The
result is lost then.

**Threads and Ctrl-C.** `free_atom`, `crystal` and `phases` release the lock of the interpreter. Several threads calculate
at the same time and can use the same objects. Another thread must not change an array while it is given to a
function, because the copy could contain old and new values. Python sees Ctrl-C only after the calculation, so a long
one runs to its end (minutes for a cell with a thousand atoms), and then its result is lost. For very many
energies call `phases` in parts. The objects cannot be pickled, so use threads and not processes, or make
the objects in each process.

## Tables for one surface (experimental)

Not in version 2.0.0, only in a build of this source. `Surface` takes the bytes of a request, and
`evaluate(positions)` gives the tables of one structure from the positions of its overlayer rows, in Angstrom.
The bytes are described in
[phsh_job.h](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/job-c/include/phsh_job.h).

A refusal is a `SurfaceError`, a `ValueError` with `code`, `stage`, `ids`, `core_code` and `forbidden`. A wrong type is a
`TypeError`, and a value which cannot be converted is a plain `ValueError`. Check `bulk_warnings` and `slab_warnings`
of each result, `Surface` does not raise `PhaseShiftWarning` for them. The warnings `slab_not_bulk`, `thin_slab` and
`inner_error` stop the calculation. A deeper slab may not clear `slab_not_bulk`.

Rust, C, WebAssembly and Python were compared byte for byte on seven invented surfaces on one Mac. Four of them give
tables and three stop, as expected. The program `phsh` was compared with the Rust tables only for the four which
succeed, and for the three stops only by its exit code and message. WebAssembly was run in Node, not in a browser and not
from a packed package. This says nothing about accuracy or convergence.

## Build

In the folder `core` of the [repository](https://github.com/Liam-Deacon/phaseshifts):

    pip install maturin
    python/build.sh folder       # makes the wheel, needs also cargo with Rust 1.85
    pip install folder/*.whl

On a system without a wheel, pip builds one from the archive of the source (`.tar.gz`). This needs cargo with Rust 1.85
and the internet: pip loads maturin, and cargo loads the crates with the versions of `Cargo.lock`.

One wheel for each platform is enough for all versions of Python from 3.9 (stable interface, abi3). This is
the lowest one of PyO3 0.30. Python 3.8 is not possible with it. It cannot be loaded into Python without
the global lock (3.13t, 3.14t). NumPy is needed, from 1.21.

`cargo build` in the folder `core` builds the library without PyO3. The core does not know about Python.
[src/lib.rs](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/python/src/lib.rs) only converts. NumPy is called through its Python functions. The crate `numpy` is
not used, because it would be more code (and the crates `ndarray` and others) for a few small arrays, and
the buffer protocol is not in the stable interface before Python 3.11.

## Tests

    python/check.sh python3.9 python3.15    # all bits equal to Rust, C and WebAssembly, and all tests
    python3 python/tests/can_fail.py folder python3.15    # each test fails after a change of the bindings

`check.sh` builds the wheel and installs it into new environments outside of the repository. The type stub
[phaseshifts_core.pyi](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/python/phaseshifts_core.pyi) is written by hand. `python -m mypy.stubtest phaseshifts_core
--ignore-missing-stub` compares it with the installed module.

Each change is tested on Linux (glibc and musl), Windows and macOS, on Intel and Arm processors, with Python 3.15 and a
current NumPy, and on Linux also with Python 3.9 and NumPy 1.21. The results must have the same bits everywhere. Not tested:
other interpreters like PyPy.
