# Changelog

All versions of phaseshifts, the newest first. The form is that of [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

| You have a result from     | Calculate again?                                                                                     | Read                                             |
| -------------------------- | ---------------------------------------------------------------------------------------------------- | ------------------------------------------------ |
| 1.0.1 or newer             | No. But yes, if you gave it a density `at_*.i` or a potential from an older version                  | [Old densities][old-densities]                   |
| 1.0.0                      | Yes, if one atom of the structure has a partly filled shell. In two rare cases also with full shells | [1.0.1](#101---2026-12-28)                       |
| 0.1.2-dev to 0.1.9         | **Yes, always.** [Issue 1](https://github.com/Liam-Deacon/phaseshifts/issues/1) says why             | [1.0.0](#100---2026-12-27)                       |
| 0.1.0-dev, 0.1.1-dev       | Yes. The two largest faults came with 0.1.2-dev, but those of the original programs are in them      | [Before version 1](#versions-before-1)           |
| You do not know with which | The files can show it                                                                                | [How to see the version of a file][file-version] |

Do you still use a version below 1? [The page for the upgrade][upgrade] has a recipe to copy, and a table "I used this, now I type that".

## [1.1.0] - not released yet

A version for people who read, check or extend the code: complete descriptions, complete types, and small repairs outside of the calculations. If you only calculate phase shifts, you do not notice it.

> **Do I have to calculate again?** No. No phase shift, density or potential changes, compared with version 1.0.1. You do not have to type `phaseshifts fetch-bvh` again if you did it with version 1.0.1.

### Breaking changes

| Before                                                    | Now                                                                 | What to do                                            |
| --------------------------------------------------------- | ------------------------------------------------------------------- | ----------------------------------------------------- |
| Python 3.8                                                | Python 3.9 is the oldest one. With Python 3.8, `pip` takes 1.0.1    | Use a newer Python. 3.8 has had no updates since 2024 |
| `Element.validate()` raised an `AssertionError`           | It raises a `ValueError` for a wrong place in the table             | `except ValueError:`                                  |
| `Atorb.get_conf_parameters()` returned a list             | It returns a dictionary, and a given file which exists counts alone | Use the names, and not the places in the list         |
| `EEASiSSSAtorb.gen_input()` had another order in each run | The elements have your order                                        | Nothing                                               |

### Added

- Python interface: [the descriptions of all public functions and classes](https://phaseshifts.readthedocs.io/en/latest/modules.html) have their arguments, results, errors and units. They also say what has no effect, for example `MTZ_model.set_slab_c()` on the input file.
- Python interface: the `.pyi` files have all public names. About 30 were missing or had a wrong type.
- Python interface: `Atorb` and `EEASiSSSAtorb` accept the objects of `phaseshifts.elements`. Before, this was a `LookupError`.
- Documentation: this changelog, [the page for the upgrade][upgrade], and [the list of all corrected faults with their size][faults].
- Development: Ruff, Bandit, mypy and the formatters run for each change. `CONTRIBUTING.md` says how.

### Fixed

- Atoms: `Atorb.update_config()` had no effect, and a file `hf.conf` in the usual folders replaced the values of the file which was given. No calculation used these settings.
- Atoms: the description of the element Cn, and so `elements.sqlite_script()`, ended with a `RecursionError`.
- Atoms: `ELEMENTS[1:4]` was a `TypeError` before Python 3.12.
- Crystals: atoms which were made without coordinates shared one list of coordinates.
- Crystals: two equal `Unitcell` or `Model` objects were never equal.
- Files: `PHASESHIFTS_PROFILE` writes its file.
- Python interface: an error which comes from another error names it, and a warning shows the line of the caller.
- Unfinished windows (`phaseshifts.gui`): they can open and save a settings file. Before, saving made a folder with this name.

### Security

- Unfinished windows (`phaseshifts.gui`): the text of a settings file and the entries of a tree went through `eval` and `exec`, so a file from another person could have run its own code. With Qt 5 and 6 another fault stopped the window before. Now they are read as values.

## [1.0.1] - 2026-12-28

One more fault of the original program for atoms is corrected. It matters for everybody whose structure has an atom with a partly filled shell, and these are most elements.

> **Do I have to calculate again?** This is for all versions up to 1.0.0, and for the default exchange of Hartree and Fock in `phsh0` (`phsh`, `hartfock`). **Yes**, if
>
> - one atom of your structure has a partly filled shell. Then calculate **all** atoms of this structure again. In our examples the phases change by up to 0.17 rad in a crystal and 0.42 rad for an atom on a surface. These are not upper limits, see [the table][open-shells].
> - it has an ion with a heavy nucleus and very few electrons, also with full shells.
> - you wrote an input file for `hartfock` in which an atom has a smaller mesh than one before it, also with full shells. In 1.0.0, He behind Zn had -3.546288 and not -2.861761 Hartree.
>
> **Make the old densities `at_*.i` and the old potentials again too.** If you give them to the new version, the result has the old fault, by up to 0.11 rad for Cu on Ni(111). There is only a warning and a note in the title, and the exit status is 0. For an old potential there is no warning.
>
> **No**, for all other structures with only full shells (Mg, Ca, Zn, Pd, noble gases) and for densities with a local exchange. A structure which was already fitted with a free inner potential often stays: in ten examples its distances changed by at most 0.006 Angstrom.

### Breaking changes

| Before                                                | Now                                                                                                                                                                              | What to do                                                |
| ----------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------- |
| Programs which version 1.0.0 built                    | Each calculation is an error: "The phase shift programs in '...' were built with other corrections than those of this version of phaseshifts. To build them again, type: ..."    | `phaseshifts fetch-bvh`, once                             |
| Old densities `at_*.i` in the folder of `phsh -t DIR` | They are used, with a warning: "The density of Cu in '...' does not say if it has the correction open-shells." The results have a note in a title line, and the exit status is 0 | Delete those of an older `phsh0`, and the old potentials  |
| `hartfock` stopped after 1000 / ratio rounds          | It stops after 500 rounds, or 100 / ratio for a ratio below 0.2. The message says what helps                                                                                     | Another number of points (`ngrid`), or a larger tolerance |

### Added

- Atoms: Sc, Y, La, Ce, Pr, Nd, Pm, Sm, Gd, Lu, Hf, Ac, Pa, U, Np, Pu, Am, Cm, Lr and Rf have a solution with the default input.
- Files: the second line of a density names its program, `(phsh0 with open-shells)`. Without this note, the results which use it say so in a title line.
- Command line: `phaseshifts fetch-bvh` also tests boron.

### Changed

- Python interface: `cavpot` gives its warnings on the screen also if it writes a log.
- Python interface: `phaseshifts.phshift2007` does not copy programs which an older version built, and names all missing corrections.
- Files: the densities in `examples/input_files` are calculated again.

### Fixed

- Atoms, `open-shells`: each electron of a partly filled shell also repelled itself, so the atom was too large.
- Atoms, `old-tail`: a wave function kept old values behind its end, also those of the atom before it in the same input. [Details][settling].
- Atoms, `moving-nodes`: some heavy atoms did not settle. With the default input `phsh0` of our build of 1.0.0 needed 627 rounds for Ra, and it stopped for U and Lr with "MIXING TOO STRONG" and without a density. Version 1.0.1 needs 111, 115 and 135 rounds. This depends on the build and on the mesh.
- Files: the warning about an old density names the joined file of `MTZ_model.gen_atomic` if a density was replaced after it.
- Installation: the message for older programs is `phaseshifts fetch-bvh`, without `--without` and the name of a new correction.

## [1.0.0] - 2026-12-27

The first version without the faults of [issue 1](https://github.com/Liam-Deacon/phaseshifts/issues/1). The programs of A. Barbieri and M. A. Van Hove are not in the package any more: one command gets them from the page of their authors, corrects known faults and compiles them on your computer.

> **Do I have to calculate again?** **Yes, all phase shifts from 0.1.2-dev to 0.1.9**, for all atoms, structures and options, see [issue 1](https://github.com/Liam-Deacon/phaseshifts/issues/1).
>
> - With relativity (the default) all phases except l = 1 are wrong, by up to 1.57 rad (pi / 2). This is the largest difference which phases can have, because they are only known up to a multiple of pi.
> - For Cu on Ni(111), l = 0 to 8 and all energies, the root mean square of the difference between 0.1.8 and 1.1.0 is 0.97 rad for Cu and 0.94 rad for Ni.
> - Ions, models from CLEED files and models with two or more types of atoms have more faults. [The complete list with sizes][faults] says who is affected.

### Breaking changes

These are the most important ones. [The page for the upgrade][upgrade] has all of them, the names which are gone, and three complete examples. "0.1" means 0.1.8 and 0.1.9.

#### Installation

| Before (0.1)                                                         | Now                                                                                   | What to do                                         |
| -------------------------------------------------------------------- | ------------------------------------------------------------------------------------- | -------------------------------------------------- |
| `pip install phaseshifts` was all                                    | `phsh: The phase shift programs of A. Barbieri and M. A. Van Hove are not installed.` | `phaseshifts fetch-bvh`, once. It needs `gfortran` |
| Python 2.7, 3.5 and newer                                            | Python 3.8 or newer (3.9 since 1.1.0)                                                 | A new environment                                  |
| `scipy`, `periodictable` and `typing_extensions` were also installed | Only NumPy is installed                                                               | Install what your own script imports               |
| `pip install "phaseshifts[doc]"`                                     | The name is `docs`                                                                    | `pip install "phaseshifts[docs]>=1.0.1"`           |

#### Command line

| Before (0.1)                                          | Now                                                                                                                                             | What to do                         |
| ----------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------- |
| `phsh.py -i slab.inp -b bulk.bul`                     | It works, and says `phsh: -i was the option for the slab file in version 0.1.8, use -s now`                                                     | `phsh -s slab.inp -b bulk.bul`     |
| A wrong input ended with a traceback and the status 1 | Mostly one line and the status 2: `phsh: 'filename 'slab.i' not found'`. A cell which does not fit still ends with a traceback and the status 1 | Test for any status which is not 0 |
| Intermediate files stayed in the temporary folder     | Each run has its own folder, which is deleted at the end                                                                                        | `phsh -t DIR` keeps them           |
| `--range 20 600 1` ended at 269 eV without a message  | `The energy range 20 to 600 eV in steps of 1 eV has 581 energies, the maximum is 250.`                                                          | Step 4, or three runs              |
| Impossible input gave `nan`, an empty or a wrong file | An error with the reason, and the old results stay                                                                                              | Correct the input                  |

#### Python interface

| Before (0.1)                                                                                       | Now                                                                                    | What to do                                             |
| -------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------- | ------------------------------------------------------ |
| `model.create_atorbs(output_dir="atoms")` left Python in the folder of the densities               | The current folder stays. `gen_atomic(input_dir=".")` after it does not find the files | `gen_atomic(input_dir="atoms/Atorb")`                  |
| `libphsh.sbfit` and 47 other inner routines                                                        | `NotOffered: phaseshifts.lib.libphsh.sbfit is not offered since version 1.0. ...`      | `bvh.phsh_rel(...)` and the other four functions       |
| `libphsh.hartfock()` returned `None`, and `cavpot()` returned the zero of the bulk also for a slab | They return 0, and the slab's own zero                                                 | Keep the number of the bulk call                       |
| `from phaseshifts.phsh import CLEED_validator`                                                     | An error, only `phaseshifts.leed` has this name                                        | `from phaseshifts.leed import CLEEDInputValidator`     |
| A model from `load_from_file` had units of a and Bohr radii                                        | All lengths are in Angstroms                                                           | Take out your own factors                              |
| `Conphas` joined several inputs into one file for CLEED                                            | `ValueError: CLEED reads one site from a file ...`                                     | One `Conphas` for each input                           |
| `Conphas.load_data` gave the numbers of the file, for `phsh_cav` `(1.0, 0.25, 45, 12)` in Hartree  | `(27.21, 6.8025, 45, 11)`: always eV, and the highest l counted from 0                 | Take out your own factor 27.21                         |
| `Conphas(lmax=7.9)` took 7, and a table could have `2.0E+01`                                       | `ValueError` for both                                                                  | `lmax=7`, and `20.0`                                   |
| Two atoms with other tags were equal, `Atom("Ni", tag="a") == Atom("Ni", tag="b")`                 | They are different, also for `atom in list`                                            | Compare `atom.name`                                    |
| `phsh_rel`, `phsh_cav` and `phsh_wil` in `phaseshifts.phsh` returned `None`                        | They return the phase shifts                                                           | Nothing, or use them                                   |
| `phaseshifts.lib.is_module_importable` and `phaseshifts.lib.settings`                              | `NotOffered`, and an `AttributeError`                                                  | `importlib.util.find_spec`, and `phaseshifts.settings` |
| `PHASESHIFTS_DEBUG` and `PHASESHIFTS_PROFILE` worked in the installed `phsh.py` of 0.1.8           | Only in `python -m phaseshifts.phsh`, the profile since 1.1.0                          | `phsh -v`                                              |

#### Input and output files

| Before (0.1)                                                  | Now                                                              | What to do                                  |
| ------------------------------------------------------------- | ---------------------------------------------------------------- | ------------------------------------------- |
| `O_-2` had two electrons **less** than neutral oxygen         | It has two more. `cluster*.i` files keep the sign of the program | If you had changed the sign, change it back |
| `*_info.txt` and `*_inpdat.txt` had lines of the changed copy | They have the lines of the official program                      | Look at a script which reads them           |
| On macOS results had names like `\Users\me\Cu.phs`            | `Cu.phs` in the current folder                                   | Take out the repair of the names            |
| The matrix in a CLEED file was ignored                        | It is used. A matrix which does not fit to the bulk is an error  | Check the matrix                            |

### Added

- Installation: `phaseshifts fetch-bvh` shows the terms, asks, gets the official archive, corrects it, compiles it and tests it. [What it corrects](https://phaseshifts.readthedocs.io/en/latest/fetching_the_programs.html).
- Installation: `phaseshifts fetch-eeasisss --from FILE` compiles EEASiSSS of 2021 by J. Rundgren. You save this file by hand from the page of the publisher, which does not allow programs to fetch it. Without `--from` the command says where it is. [What it corrects](https://phaseshifts.readthedocs.io/en/latest/eeasisss_package.html).
- Command line: `--input` for JSON and YAML, `--backend`, `--backend-mode`, `--backend-params`, `--backend-workdir`, `--package`, `--atorbs-only`, and the formats `viperleed` and `none`.
- Command line: `phsh`, `phsh.py` and `phaseshifts` are all installed. Version 0.1.8 had only `phsh.py`, and 0.1.9 only `phaseshifts`.
- Crystals: larger cells with `phaseshifts fetch-bvh --with larger-cells`, up to 1000 atoms of 99 types.
- Python interface: `phaseshifts.bvh` returns the phase shifts as NumPy arrays.
- Checks: warnings for overlapping spheres, a charged cell, a narrow resonance and unused lines `rm:`. Atoms closer than 1 Angstrom are an error.

### Changed

- Installation: the package is pure Python and needs only NumPy. The MIT License is only for this package, and `ORIGIN.md` says where each file is from.
- Atoms: densities can be calculated in several threads.
- Files: a result file is only replaced after the calculation. A result which would replace an input file is an error.
- Files: an edited `atorb_<element>.txt` in the current folder stays as it is.
- Command line: `phsh -t DIR` makes the folder, and a second run in it at the same time is an error.

### Deprecated

- `phaseshifts.leed.CLEED_validator` is an old name of `CLEEDInputValidator`, and `is_CLEED_file` of `is_cleed_file`. Both work, with a `DeprecationWarning`.
- Four names in `phaseshifts.gui` have new names, see [the table](https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html#old-names-with-a-hint).

### Removed

- The Fortran source and the compiled library, and the translations `phaseshifts.lib.hartfock` and `phaseshifts.lib.phsh`. The five functions `hartfock`, `cavpot`, `phsh_cav`, `phsh_wil` and `phsh_rel` stay.
- The build at the first import, with `PHASESHIFTS_COMPILE_MISSING`.
- 13 examples from the official archive, for Rh and for molecules on Ni and Rh, and `examples/CLEED/rubenz`. The others are made new, with the same names. The icon and resource files for Windows, and two files of `phaseshifts.gui`, are also gone. [The list with all names](https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html#files-which-are-not-in-the-package-any-more).
- `phaseshifts.contrib.xmlrpc_urllib2_transport`, which needed Python 2.

### Fixed

[The complete list][faults] has more than 100 faults with their sizes. The largest are:

- Scattering: `phsh_rel` used the Bessel functions of l = 1 for all l. Up to 1.57 rad, all relativistic phases.
- Scattering: `phsh_rel` made a potential above the muffin-tin zero negative. Up to 0.87 rad for Na on Ni(100).
- Scattering: the sphere ended up to 3.0 % below or 4.5 % above its radius. Mostly 0.001 to 0.05 rad.
- Crystals: too few neighbours for the second and all later types of atoms.
- Crystals: only one atom of each type was used in models from CLEED files. With Python 3 the potential was NaN.
- Crystals: ions had the wrong sign. Up to 1.57 rad for NiO.
- Crystals: an atom could get the density of another element, different from run to run.
- Files: the energy range was used only for the first type. The others had 20 to 300 eV.
- Files: two runs at the same time could give each other's results.
- Command line: `phsh` 0.1.8 and 0.1.9 ended with a `NameError` or `TypeError` for every calculation which we tried with Python 3.11 on macOS. [What we tried](https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html#old-commands-and-scripts-tried-with-three-versions).

## Versions before 1

These are not maintained. The dates are those of PyPI. 0.1.7 and 0.1.9 were only at GitHub, in the old repository, which is not public any more. There was no release 0.1.6.

| Version   | Date               | What was new                                                                                                                                                                                                                                                                       |
| --------- | ------------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 0.1.9     | 28th July 2025     | The command `phaseshifts`, the module `phshift2007`, `qtpy` and not `PyQt4`. The package calls itself 0.1.8                                                                                                                                                                        |
| 0.1.8     | 21st January 2024  | Wheels for Python 2.7 to 3.11. It compiles its library at the first import if that is missing                                                                                                                                                                                      |
| 0.1.7     | 15th January 2024  | The first version which can be built for Python 3                                                                                                                                                                                                                                  |
| 0.1.5-dev | 4th September 2014 | Repair for several atoms of one element with other tags and coordinates. More versions of NumPy and SciPy are accepted, and `--verbose` prints more                                                                                                                                |
| 0.1.4-dev | 23rd July 2014     | `--range`, the line `erg: <initial_energy> <energy_step> <final_energy>` in CLEED files, the format `curve`, an own lmax for each phase shift (`<name>_<oxidation>_lmax<int>` or `lmax: <tag> <int>`). `-g` needs no argument any more, and a try to repair paths with `/cygdrive` |
| 0.1.3-dev | 5th June 2014      | The option `-g`, which does not start a LEED program after the calculation                                                                                                                                                                                                         |
| 0.1.2-dev | 3rd April 2014     | `phsh.py` calculates, CLEED files are read (`leed.py`), and a tool for Debye temperatures. **The first version with the wrong phase shifts**                                                                                                                                       |
| 0.1.1-dev | 24th February 2014 | `phsh.py`, without options for a calculation                                                                                                                                                                                                                                       |
| 0.1.0-dev | 25th October 2013  | The library, `atorb`, `conphas`, `elements` and `model`                                                                                                                                                                                                                            |

After 0.1.9 there was a development version at GitHub until 27th December 2026. It called itself 0.1.9 too, and had the options `--input` and `--backend`. It was never a release, and its phase shifts are wrong as well.

**Which version has which fault?** "Yes" and "no" are from the source of each version, from runs of 0.1.8, 0.1.9 and newer, or from the old list of changes. "?" was not checked, and "-" means that this version has no such function.

| Fault                                                                | 0.1.0, 0.1.1 | 0.1.2, 0.1.3 | 0.1.4 | 0.1.5 | 0.1.7 to 0.1.9 | 1.0.0 | 1.0.1 and newer |
| -------------------------------------------------------------------- | ------------ | ------------ | ----- | ----- | -------------- | ----- | --------------- |
| Wrong Bessel functions for all l except 1                            | no           | yes          | yes   | yes   | yes            | no    | no              |
| Too few neighbours for the second and later types                    | no           | yes          | yes   | yes   | yes            | no    | no              |
| The density of another element, by chance                            | -            | yes          | yes   | yes   | yes            | no    | no              |
| Results of another run at the same time                              | -            | yes          | yes   | yes   | yes            | no    | no              |
| Ions with the wrong sign                                             | ?            | yes          | yes   | yes   | yes            | no    | no              |
| Energy range only for the first type                                 | -            | ?            | ?     | yes   | yes            | no    | no              |
| Only one atom of each type from CLEED files                          | -            | ?            | ?     | yes   | yes            | no    | no              |
| CLEED files with Python 3 give NaN                                   | -            | ?            | ?     | ?     | yes            | no    | no              |
| Original program: wrong weights in the integral over a neighbour     | yes          | yes          | yes   | yes   | yes            | no    | no              |
| Original program: an electron of a partly filled shell repels itself | yes          | yes          | yes   | yes   | yes            | yes   | no              |

[1.1.0]: https://github.com/Liam-Deacon/phaseshifts/compare/v1.0.1...HEAD
[1.0.1]: https://github.com/Liam-Deacon/phaseshifts/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/Liam-Deacon/phaseshifts/releases/tag/v1.0.0
[upgrade]: https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html
[faults]: https://phaseshifts.readthedocs.io/en/latest/corrected_faults.html
[file-version]: https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html#with-which-version-was-a-file-made
[old-densities]: https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html#old-densities-and-potentials
[open-shells]: https://phaseshifts.readthedocs.io/en/latest/corrected_faults.html#the-corrections-of-version-1-0-1
[settling]: https://phaseshifts.readthedocs.io/en/latest/fetching_the_programs.html#atoms-which-do-not-settle
