# Changes of phaseshifts-core

The library and the Python package `phaseshifts` have the same version and one changelog. It is the
[changelog of the package](https://github.com/Liam-Deacon/phaseshifts/blob/master/CHANGELOG.md). It has the dates, says
if you have to calculate again, and what changed in the command `phsh`.

This page is only for people who used version 1 from their own programs and now want to use the library itself.

## From version 1 to the library

Version 2.0 is the first one with this library. It was written from publications. Version 1 calculated with the programs of
A. Barbieri and M. A. Van Hove, and the package can still do so.

|                           | 1.x                                                                         | 2.0                                                                     |
| ------------------------- | --------------------------------------------------------------------------- | ----------------------------------------------------------------------- |
| Calculation               | Fortran programs from the 1990s, which you download and compile once        | new library in Rust, included                                           |
| Fortran compiler          | needed                                                                      | not needed                                                              |
| Languages                 | Python                                                                      | Python, Rust, C and C++, JavaScript and TypeScript, also in the browser |
| Free atom                 | Hartree-Fock                                                                | local density. Hartree-Fock is an option                                |
| Exchange in the crystal   | 0.72, if the input has no other value                                       | 2/3, if you give no other value                                         |
| Ions in a crystal         | density of the neutral atom, and the charge as point charges of the crystal | density of the ion itself                                               |
| Estimated numerical error | no                                                                          | with every potential and phase                                          |
| Python                    | 3.9 or newer from 1.1 on                                                    | 3.9 or newer                                                            |

**Do not mix** phases from 1.x and from the library in one calculation. The constant between the spheres is different.

### How much changes?

The largest difference of any phase, for l = 0 to 8 and 20 to 300 eV. The radii of the spheres are the same in all columns.

| Crystal | The corrected original programs and 2.0, same settings (rad) | Old and new default for atom and exchange, both in 2.0 (rad) | The constant changes by (eV) |
| ------- | -----------------------------------------------------------: | -----------------------------------------------------------: | ---------------------------: |
| Al      |                                                       0.0020 |                                                        0.028 |                         +0.8 |
| Ni      |                                                       0.0017 |                                                        0.011 |                         +2.5 |
| Cu      |                                                       0.0018 |                                                        0.018 |                         +1.3 |
| W       |                                                       0.0026 |                                                        0.040 |                         +1.8 |
| Pt      |                                                       0.0022 |                                                        0.025 |                         +0.8 |
| MgO     |                                                       0.0015 |                                                        0.021 |                         +1.1 |

These crystals are examples and no upper limits. [The comparison](notebooks/6_compare_with_the_original_programs.ipynb) shows how they
were calculated. The page about [the library in the command `phsh`](https://liam-deacon.github.io/phaseshifts/new_library.html#how-large-the-differences-are)
has such a comparison for input files of the package. Its numbers are a little different, because it has other radii and
goes up to l = 10.

**Keep your radii.** If you give none, 2.0 takes touching spheres and divides the space between different atoms by itself. For MgO it
takes 2.36 and 1.62 Bohr. With the 1.89 and 2.09 of the table above the change is 0.021 rad, with the new ones 0.090 rad.

A LEED fit with a free inner potential absorbs a change of the constant. If you fixed the inner potential at the calculated constant,
take the new constant.

### From the old names to the new ones

This table is for Python programs. With equal settings the results agree as in the table above, but not for ions.

| 1.x                                                                                           | 2.0                                                            | What to know                                                                                                    |
| --------------------------------------------------------------------------------------------- | -------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------- |
| `Atorb.gen_input("Ni")` and `hartfock(file)`                                                  | `free_atom(28, model="hartree_fock")`                          | no files. The shells of the ground state are built in, `configuration(28)` shows them                           |
| neutral density, and a valence in the cluster file. It counts added electrons, so Mg²⁺ has −2 | `free_atom(12, charge=2)` with the usual sign                  | another model, so expect other phases. Negative ions often need a Watson sphere, `sphere_bohr=(charge, radius)` |
| `cavpot(...)` for a bulk crystal                                                              | `crystal(atoms, cell, sites, length_unit=...)`                 | three lattice vectors. A radius of 0 means touching spheres                                                     |
| `cavpot(...)` for a slab with the zero of its bulk                                            | `crystal(..., bulk=bulk)`                                      | two lattice vectors. Give the calculated bulk, not a number                                                     |
| `alpha` in the cluster file                                                                   | `exchange=0.72` in `crystal`                                   | in `free_atom` there is a second `exchange`, only for the local models                                          |
| the returned muffin-tin zero                                                                  | `solid.summary.constant_hartree`                               | Hartree, before Rydberg: multiply by 2                                                                          |
| `phsh_rel(...)`                                                                               | `phases(potential, energies, l_max, energy_unit=...).mean_rad` | also each spin channel: `up_rad`, `down_rad`                                                                    |
| `phsh_cav(...)`, `phsh_wil(...)`                                                              | `phases(..., speed_of_light=1e6)`                              | the wave without relativity. Leave the atom as it is, because 1.x also calculates it with relativity            |
| `Conphas`, only the part which removes jumps by π                                             | `make_continuous(phases)`                                      | it takes the result of `phases`, not a file, and also returns the largest step which is left, in rad            |

An example with the old default settings:

```python
import numpy as np
import phaseshifts_core as ps

nickel = ps.free_atom(28, model="hartree_fock").atom()
half = 3.524 / 2
cell = [[0, half, half], [half, 0, half], [half, half, 0]]
solid = ps.crystal([nickel], cell, [ps.Site([0, 0, 0], kind=0)], length_unit="angstrom", exchange=0.72)
table = ps.phases(solid.potential(0), np.arange(20, 301, 5), 10, energy_unit="ev")
print(f"{solid.summary.constant_hartree * 27.2114:.2f} eV", table.mean_rad[0, :3].round(3))
```

### Units

2.0 has no unit without a name. Lengths need `length_unit`, energies `energy_unit`, and results have the unit in their name, for example
`constant_hartree`, `r_bohr` and `mean_rad`. The original programs use 13.6 eV for one Rydberg. 2.0 uses 13.605693. For equal files this
changes the phases by less than 0.001 rad.

### What the library cannot do

- Potentials which change with the energy of the electron. EEASiSSS has them, and the package `phaseshifts` can start it.
- Spheres which the program chooses by itself for the best fit. Touching spheres are the default.
- A Hartree-Fock atom in a Watson sphere with a radius above 5 Bohr. The
  [reasons](docs/models.rst) are in the guide.
- Self-consistent potentials of crystals. Give one from another program to `Potential`.

## Tables for one surface

The crate `phsh-job` in `core/job` is new, version 0.1.0, and is not published. From the positions of one surface it gives one
table of phases for each atom row, or a refusal with a code. It changes nothing in the library, so no result of it changes.
[Its documentation](job/src/lib.rs) has the units and the bytes of a request and of a response.

## The program phsh (not released)

A first Rust program `phsh` in `cli/`. It can be the LEED program of CLEED's `csearch` and calculates the phase shifts of each
trial structure from its positions. It is only built, it is not installed. The command `phsh` of the Python package and
`phsh.py` are unchanged, and a fit with fixed phase shifts is unchanged.

**Note.** New phase shifts for each trial follow the geometry of frozen atomic densities. That can lower R without improving
the structure, because it neither relaxes bonding charge nor measures the error of the potential model.
