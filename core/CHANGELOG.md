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

The plan of `phsh seal` must stay byte for byte as it was written, so do not edit or reformat it. Its SHA-256 has no key:
it finds a damaged or accidentally edited plan, not a change made on purpose.

While one evaluation runs, the folder `<result>.phsh` is beside its result, and a second run for the same result ends with
code 5 and leaves the result alone.

`PHSH_RECORD` names a file which gets one numbered line for each evaluation. An existing file must be such a record. An
empty file, a link, a file with a second name and an input are refused. A run writes its line before it puts the result at
`-o`. These are two steps, so a line can be left without a result. If the last step fails with an error, the message names
the line, and `phsh` removes `<result>.phsh` with the result in it. Run that trial again. `phsh` never repairs a record. A
run which was stopped can leave the folder `<record>.lock`. Remove it when no `phsh` runs. If the last line is not
complete, keep a copy of the file and remove that line. The record needs Linux or macOS, a local disk and no other program
which writes to it. Only macOS was tested.

**After a run was stopped from outside.** The folder `<result>.phsh` can stay, and the next run is refused. Wait until no
`phsh` and no LEED program of that run still runs. Then move the folder to another name. Do not just delete it. Look for a
file `result` in it, which may be missing, and for the file at `-o`. Compare their SHA-256 (`shasum -a 256 FILE` or
`sha256sum FILE`) with the values `result_sha256` in the record.

A matching SHA-256 shows which bytes a file has. It does not show which run wrote them, because another run of the same
trial can give the same bytes. Keep the folder, the file at `-o` and the record as evidence. Treat the link between a line
and the stopped run as unresolved, unless something else shows that this run wrote that line. For example, you noted the
last line number before the run, and no other run has used the record since.

| The run was stopped | What that stop can leave                                        | What to do                               |
| ------------------- | --------------------------------------------------------------- | ---------------------------------------- |
| before its line     | No new line. `result` is missing, or may be partial             | Do not use `result`. Run the trial again |
| before the rename   | A line, and `result` with the SHA-256 of that line. No new `-o` | Keep both. Copy `result` if you need it  |
| after the rename    | A line, and the file at `-o` with its SHA-256. No `result`      | Keep both                                |

A file at `-o` is not always new: a run which was stopped very early leaves the old result there. If no line has the
SHA-256 of a file, or there was no record, `phsh` cannot tell you that the file is complete. Keep it if you want, but run
the trial again.

**Superstructure vectors.** If a bulk file gives `b1:` and `b2:`, each of their four coefficients in `a1` and `a2` must be
within 0.001 of a whole number. This is how `phsh` reads the manual, which names no unit. The evidence is limited: the
manual, and one probe of the input check of one `cleed_nsym` build with artificial input. There 0.0009 passed and 0.0011
was refused, for one orthogonal and one oblique cell. Exactly 0.001 was not tested. No results of the two programs were
compared for this, so it shows nothing about the physics. The plan holds `b1` and `b2` as read, and a trial must have the
same ones, bit for bit.

**Numbers in `.bul` and `.inp` files.** In the lines which `phsh` reads, a number which is missing or not complete, such as
`1.d-4` or `0,1`, is refused with code 2. The message says bulk or overlayer file, the line number and the line. The z of
`a1:` and `a2:` can be left out: then the line ends there, or a comment follows (`#`, `!` or `;`, after a blank). Anything
else there must be a finite number. A further number behind `vr:` is refused, also after a word (`vr: -8 eV 5`). A word
alone is ignored (`vr: -8.0 eV`).

**Atom names and bytes.** An atom name in `pb:` or `po:` is 1 to 24 ASCII letters, digits or `_`. This is the rule of
`phsh-job`, which `phsh` keeps on purpose. Letters with accents and other scripts are not supported in names. Such a name is
refused, with file and line, before `phsh seal` writes a plan. The plan and `atoms.json` are UTF-8. In `.bul` and `.inp`
files only ASCII is read as syntax. Any bytes can stand in comments and in words which `phsh` does not read, and they reach
the LEED program unchanged. A keyword which `phsh` reads with a byte above 127 in or before it, such as a byte order mark,
is refused.

**One evaluation without files.** The function `trial` of the library in `cli/` takes the text of the plan and the bytes of
the two files and gives the tables and the renamed files. `phsh` uses it. The library compiles for `wasm32-unknown-unknown`.
There is no web page and no browser interface yet, and nothing of it was run in a browser.

**Known fault, to be settled before a release.** Five tests of `phsh-job` fail (`rows` 1, `surface` 1, `symmetry` 3).
Their slabs give the warning `slab_not_bulk`, which now stops the calculation. The tests and the limit are unchanged.

**Wrong arguments keep all files.** Nothing shows that a file at `-o` was written by `phsh`, so a call with wrong
arguments removes nothing, also not an old result. It ends with a code which is not 0 and says `NOT CURRENT`: **a file at
`-o` is then not the result of this call. Do not use it.** A program which starts `phsh` must look at the exit code first.

A well-formed call (`-b`, `-i` and `-o` with values, nothing unknown and no further word) works as before: **it removes
the file at `-o` first**, and any later failure leaves none. It does not ask who wrote that file. It keeps it if it is also
an input, the plan, the record or the LEED program, or if the claim fails. So never give a file of your own to `-o`.
Refused, with all files kept, are two different values of `-o`, a value of `-o` which begins with `-`, and `-o` where
another option expects its value.

**Warnings of the core.** Three of them stop `phsh` with code 4, and there is no result. They are failures, not forbidden
structures. After a change of `depth_A` run `phsh seal` again.

- `slab_not_bulk`: the potential at the sphere radius of a compared atom differs from the bulk by more than 0.001 Hartree.
  Compared are the atoms of the bulk elements nearest to the middle of the slab. An overlayer atom of such an element can be
  one of them. Check `depth_A`, and check that both files have the structure which you mean. A larger depth may not clear it:
  in two of four invented test slabs one more repeat of the bulk did not.
- `thin_slab`: fewer than two interior layers. These are the layers of the bulk elements without the lowest and the highest
  one. Take a larger `depth_A`.
- `inner_error`: the estimated numerical error of the potential, here also near the nucleus, is above 0.01 Hartree. This is
  not the inner potential `vr`. No input was found which gives it, so there is no tested advice.

`phsh seal` and `phsh run` print all other warnings once, with "bulk" or "slab". An evaluation of a search does not print
them. Its line in the record has `"warnings": {"bulk": 8, "slab": 0}`, the sums of the numbers of the core, here 8 for empty
space. A line without this field is from before 1st January 2027, and its warnings are not known.

`response.bin` has these two numbers as its last 8 bytes, and all bytes before them are as they were. So `response_sha256`
of the same trial is another one than before. `phsh check` also reads a folder without these 8 bytes. A `phsh` from before
this change refuses a new folder.

**Note.** New phase shifts for each trial follow the geometry of frozen atomic densities. That can lower R without improving
the structure, because it neither relaxes bonding charge nor measures the error of the potential model.
