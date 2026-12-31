# Changelog

All versions of phaseshifts, the newest first. The form is that of [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

**Version 2.0.0 of the package `phaseshifts` is not released.** PyPI refused it. State on 2026-12-31:

| You type                       | You get from PyPI                                         |
| ------------------------------ | --------------------------------------------------------- |
| `pip install phaseshifts`      | Version 1.1.0, which does not use the new library         |
| `pip install phaseshifts-core` | Version 2.0.0 of the library alone, without `phsh`        |
| `pip install "phaseshifts>=2"` | An error, because PyPI has no such version of the package |

The `phsh` of version 2.0 is only in the source of this repository. The README and the documentation say how to install
it from there. Notebooks and older pages which still say `pip install "phaseshifts>=2.0"` do not work yet.

| You have a result from                                                                                                                            | Calculate again?                                                                                     | Read                                             |
| ------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------- | ------------------------------------------------ |
| Any version with the original programs (the default before 2.0, now `--backend bvh`), and you gave a charge to an atom (`O_-2`, `ox:`, `valence`) | **Yes, without the charge.** The original programs put it on the nucleus                             | [Charged atoms][charged]                         |
| 1.0.1 or newer                                                                                                                                    | No. But yes, if you gave it a density `at_*.i` or a potential from an older version                  | [Old densities][old-densities]                   |
| 1.0.0                                                                                                                                             | Yes, if one atom of the structure has a partly filled shell. In two rare cases also with full shells | [1.0.1](#101---2026-12-28)                       |
| 0.1.2-dev to 0.1.9                                                                                                                                | **Yes, always.** [Issue 1](https://github.com/Liam-Deacon/phaseshifts/issues/1) says why             | [1.0.0](#100---2026-12-27)                       |
| 0.1.0-dev, 0.1.1-dev                                                                                                                              | Yes. The two largest faults came with 0.1.2-dev, but those of the original programs are in them      | [Before version 1](#versions-before-1)           |
| You do not know with which                                                                                                                        | The files can show it                                                                                | [How to see the version of a file][file-version] |

Do you still use a version below 1? [The page for the upgrade][upgrade] has a recipe to copy, and a table "I used this, now I type that".

## [Unreleased]

None of this is in a release. Numbers in brackets are pull requests. No change of the calculation of phase shifts is
among them.

### Added

- `phaseshifts check-density` names in one pass what a free atom from a DFT program does not yet say, and where to find
  it. Then the existing reader decides. It cannot detect a wrong name, such as another correlation model called VWN.
  `renew_digests` renews the checksums of a completed record.
  [The sources page][density-sources] has the states. ([#42])
- `phaseshifts check-order` checks the blocks of a ViPErLEED `PHASESHIFTS` file against named sources without changing
  it. ([#39])
- The [browser calculator][calculator] can save the inputs and a receipt with the library version and checksums of the
  calculation files. ([#38])
- [Calculate phases for a crystal, an isolated slab or a surface on a substrate][phase-origin]. Choose the same
  free-atom models as `phsh`. One record covers the set of files and gives the largest phase difference for each group
  sharing a file. The optional cache reuses the whole set and repeats its warnings. The cache key contains all inputs,
  the package version and the library build. The dftatom adapter checks the radial density, electron count and
  near-nucleus slope without running the driver. ([#36])
- `phaseshifts.record_diff.compare_records` lists the inputs and warnings which differ between two of these sets. A new
  page compares [the sources of atomic densities and potentials][density-sources], with units and limits. ([#37])
- An example, [`channel_audit`][channel-audit], shows the largest phase above a highest l at all energies of a table.
  `phsh -l auto` chooses with the highest energy. ([#41])

## [2.0.0] - not released yet

**Only the library is public.** `phaseshifts-core` 2.0.0 is on PyPI since 2026-12-29. PyPI refused the package
`phaseshifts` 2.0.0, so the newest `phaseshifts` there is 1.1.0. Everything below about `phsh` and the package is in the
source of this repository (pull request [#34]) and in no release.

`phsh` calculates with a new library, [`phaseshifts-core`][library]. It was written from publications, and `pip` installs it together with this package. This needs no Fortran compiler and no download of other programs. The programs of Barbieri and Van Hove are still there with `--backend bvh`.

> **Do I have to calculate again?**
>
> - **No, if your phase shifts are from version 1.0.1 or newer.** They stay good, except for [atoms with a charge][charged].
> - **But do not mix.** Without `--backend bvh` the same command gives other numbers now, because the default atoms and the default exchange are different. So calculate all atoms of one structure with the same version.
> - How large the difference is: [the page about the library][numbers] has it for the files of this package.

### Breaking changes

| Before                                                                                                             | Now                                                                                                                                                            | What to do                                              |
| ------------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------- |
| `phsh` calculated with the programs of Barbieri and Van Hove                                                       | With the library, also for JSON and YAML files. The first line on the screen says so                                                                           | For the old numbers `phsh --backend bvh`                |
| The highest l was 10                                                                                               | It is chosen for the highest energy, for example 15 for Cu on Ni(111) up to 600 eV                                                                             | For the old length `-l 10`                              |
| Atoms which are only in the bulk file had no result                                                                | They have a file too                                                                                                                                           | Nothing, if your program takes the files by their names |
| `-t DIR` had the files of all steps, and used the densities `at_*.i` in it                                         | It has only the phases before their format, and a note says that densities are not used                                                                        | `--backend bvh` for these files                         |
| `--atorbs-only`, `nform` 0 or 1, `phs: c`                                                                          | An error which names `--backend bvh`                                                                                                                           | `--backend bvh`                                         |
| `--backend-params`, `--backend-workdir`, `--backend-mode` without `--backend`                                      | An error which names `--backend eeasisss`                                                                                                                      | `--backend eeasisss` or `viperleed`                     |
| An option which `phsh` does not know, for example `--backed bvh`, was left out. Only with `-v` there was a message | An error with the exit code 2, which names the nearest option. If `PHASESHIFTS_LEED` starts a LEED program, it gets the option as before, and one line says so | Correct the name of the option, or remove it            |
| The same for `phaseshifts atorb`: it wrote the files of all elements with the default values                       | An error with the exit code 2                                                                                                                                  | Correct the option                                      |
| `--package` with an unknown name, or with another program than `--backend`                                         | An error. Before, there was no message. `-p VHT` and `-p Rundgren` alone still choose their programs                                                           | Only `--backend`                                        |
| `get_backend(None)` was `bvh`, and so was a wrong name for `PhaseshiftFactory`                                     | Both are `core`. The factory writes a message, as before                                                                                                       | `get_backend("bvh")`, `PhaseshiftFactory("bvh")`        |
| `CSEARCH_LEED` is `phsh.py`, for a search with CLEED                                                               | The search calculates with the library                                                                                                                         | [A script with two lines][search] for the old numbers   |
| The package needed only NumPy                                                                                      | It also needs `phaseshifts-core`, on Linux, macOS and Windows with a 64 bit Intel or Arm processor                                                             | [Other systems][systems]                                |

These calculate with the programs of Barbieri and Van Hove as before: `phaseshifts.phsh.Wrapper`, `BVHWrapper`, `phaseshifts.bvh`, `libphsh`, `Atorb` and `calculate_MTZ`.

### Added

- Backend: `phsh --backend core` calculates with the library, for the same input files and formats. It has no limit of 40 atoms, 250 energies or l = 12. [What is different and by how much][library-page].
- Backend `core`, charges: the ions are calculated with their own electrons, and the screen says so. With `--backend bvh` charges still give [wrong phase shifts][charged] and a warning.
- Backend `core`, options: `--atom-model`, `--exchange`, `--lmax-tolerance` and `--lmax auto`. They are an error with another backend.
- Command line: the first line of `phsh` names the backend. Without `--backend` it also says how large the difference to version 1 can be, and where to read about it.
- Backend `core`: the tables `*.ph` in the folder of `--tmpdir` have the version of the library and the settings in their title. `Conphas` writes them into the header of the formats `cleed`, `curve` and `viperleed`.
- Python interface: `PhaseshiftFactory("core")`.

- The library can be used without this package too: `pip install phaseshifts-core`. Its source for Rust, C, C++ and JavaScript is in the folder `core/`. No release at GitHub has files of it yet. It has [its own guide][guide] with six lessons, and [a calculator for the browser][calculator]. If you used version 1 from your own Python programs, see [the new names][new-names].
- The source of the library is in the folder `core/` of this repository. Large parts of it, and of version 2.0 of this package, were made with AI tools. [Its sources][sources] say how the library was written.

### Changed

- Command line: the LEED program in `PHASESHIFTS_LEED` does not get the option `--backend`, because CLEED does not know it.
- Command line: `phsh.main([...])` in Python reads only the arguments which it gets. Before, it added them to `sys.argv`.
- Installation: on a system without the library the package still installs, and `phsh` says what is missing.

### Fixed

- Search with CLEED: `phsh.py` as `CSEARCH_LEED` works. Before, it ended with an error, because it did not know the endings `.par` and `.bsr` of the files which `csearch` writes. It also gave its own name to the LEED program as an argument, and CLEED stops there.

## [1.1.0] - 2026-12-29

Phase shifts for atoms with a charge were always wrong, and now a warning says so. New pages explain how phase shifts are calculated. The other changes are for people who write programs with this package. No phase shift of version 1.0.1 changes. ([#29])

> **Do I have to calculate again?**
>
> - **Yes, if you gave a charge to an atom**, for example with the name `O_-2`, a line `ox:`, `val:` or `phs:`, or the field `valence`. Leave out the charges, and calculate with neutral atoms. The original program keeps the electrons of the neutral atom and puts the charge on the nucleus. For MgO with the charges +2 and -2 this changes the phases by up to 1.56 rad. It is so in all versions of this package, also in this one. [Read more][charged].
> - **Only one file, if you used the table of the potential in the details of `cavpot`** (`info_file`, `*_info.txt`). Make this file again. The potential, the muffin-tin zero and the phases were right.
> - **No, for everything else**, compared with version 1.0.1. You do not have to type `phaseshifts fetch-bvh` again if you did it with version 1.0.1.

### Breaking changes

| Before                                                                                              | Now                                                              | What to do                                                    |
| --------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------- | ------------------------------------------------------------- |
| Python 3.8                                                                                          | Python 3.9 is the oldest one. With Python 3.8, `pip` takes 1.0.1 | Use a newer Python. 3.8 has had no updates since October 2024 |
| Some modules also had names which they only imported, such as `phaseshifts.phsh.open` or `atorb.io` | These names are gone. They were never described                  | Import them from their own module, for example `import io`    |
| `Atorb.update_config({"relic": "x"})` had no effect                                                 | It is a `ValueError`. Other wrong values change nothing          | A whole number                                                |

### Added

- Charges: each calculation with a charged atom has a warning, on the screen and in the details file. It names the atoms and says what to do. This is for `phsh` with all kinds of input, `MTZ_model.calculate_MTZ` and `cavpot`. The results are the same as before, and the exit status is 0.
- Documentation: [how phase shifts are calculated](https://liam-deacon.github.io/phaseshifts/how_it_works.html), with pictures, equations and sources, from the free atom to the CLEED file.
- Documentation: [a tutorial](https://github.com/Liam-Deacon/phaseshifts/blob/master/tutorial.ipynb) with aluminium, which also runs in the browser with Binder.
- Documentation: this changelog, [the page for the upgrade][upgrade], and [the list of all corrected faults with their size][faults].
- Python interface: [the descriptions of all public functions and classes](https://liam-deacon.github.io/phaseshifts/modules.html) have their arguments, results, errors and units. They also say what has no effect, for example `MTZ_model.set_slab_c()` on the input file.
- Python interface: `Atorb` and `EEASiSSSAtorb` accept the objects of `phaseshifts.elements`. This was a `LookupError`.
- Python interface: `atorb.get_element()` accepts the names `mendeleev` and `periodictable` for these libraries. The old names with a mistake, `mandeleev` and `periodtable`, still work.
- Python interface: an atom has the attribute `symbol`.
- Development: Ruff, Bandit, mypy and the formatters run for each change. `CONTRIBUTING.md` says how.

### Changed

- Crystals: atoms are compared with their numbers and not with a text of them. So the valences 2 and 2.0 are one atom type now. They were two types with the same numbers in the input file.
- Python interface: `Element.validate()` raises an `ElementError` with a text for a wrong place in the periodic table. It is an `AssertionError`, as before, and also a `ValueError`.
- Python interface: `EEASiSSSAtorb.gen_input()` writes the elements in your order. It was another order in each run.
- Python interface: the attribute `Atorb.mixing_SCF` is always a number. It kept each text, also a wrong one.

### Fixed

- Files, the table of the potential in the details of `cavpot`:
  - For a crystal with one atom type it was too high by a constant, about 0.9 Ry for Al and for Cu.
  - For a slab it was relative to the zero of the slab, and the potential file to the zero of the bulk. Now both have the zero of the bulk, and the header says it.
  - With charges, their part was wrong by up to 0.5 % below 0.01 Bohr.
- Files: `PHASESHIFTS_PROFILE=1` with `python -m phaseshifts.phsh` writes its file. It was a `TypeError`. The exit status is the one of the command.
- Atoms: `Atorb.update_config()` had no effect.
- Atoms: `Atorb.get_conf_parameters()` uses only the file which you give, if it exists. A file `hf.conf` in the usual folders replaced its values. For `EEASiSSSAtorb`, a file without its own section was an error. No calculation used these settings.
- Atoms: the description of the element Cn, and so `elements.sqlite_script()`, ended with a `RecursionError`.
- Atoms: in a slice of `ELEMENTS` the numbers are atomic numbers. `ELEMENTS[:]` was empty, and `ELEMENTS[1:]` ended before Cn. Before Python 3.12 each slice was a `TypeError`.
- Crystals: an atom has its own copy of its coordinates, and a unit cell of its vectors. A later change of your list changed `atom.coordinates`, but not the values in Bohr radii, and atoms without coordinates shared one list.
- Crystals: a `Unitcell` or `MTZ_model` object is equal to itself, and a dictionary finds it after a change. Two objects with the same values are still not equal.
- Crystals: `MTZ_model.gen_input(nineq_atoms=None)` counts the atom types. It was an `AttributeError`.
- Python interface: the `.pyi` files have all public names, also those which were missing, and the right types.
- Python interface: an error which comes from another error names it, and a warning shows the line of the caller.
- Unfinished windows (`phaseshifts.gui`): they can open and save a settings file. Before, saving made a folder with this name. All values come back as they were saved, and a damaged file is a message.

### Security

- Unfinished windows (`phaseshifts.gui`): the text of a settings file and the entries of a tree went through `eval` and `exec`, so a file from another person could have run its own code. With Qt 5 and 6 another fault stopped the window before. Now they are read as values.

## [1.0.1] - 2026-12-28

One more fault of the original program for atoms is corrected. It matters for everybody whose structure has an atom with a partly filled shell, and these are most elements. ([#28])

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

| Before (0.1)                                                  | Now                                                              | What to do                                                   |
| ------------------------------------------------------------- | ---------------------------------------------------------------- | ------------------------------------------------------------ |
| `O_-2` had two electrons **less** than neutral oxygen         | It has two more. `cluster*.i` files keep the sign of the program | Leave out the charge, it gives [wrong phase shifts][charged] |
| `*_info.txt` and `*_inpdat.txt` had lines of the changed copy | They have the lines of the official program                      | Look at a script which reads them                            |
| On macOS results had names like `\Users\me\Cu.phs`            | `Cu.phs` in the current folder                                   | Take out the repair of the names                             |
| The matrix in a CLEED file was ignored                        | It is used. A matrix which does not fit to the bulk is an error  | Check the matrix                                             |

### Added

- Installation: `phaseshifts fetch-bvh` shows the terms, asks, gets the official archive, corrects it, compiles it and tests it. [What it corrects](https://liam-deacon.github.io/phaseshifts/fetching_the_programs.html).
- Installation: `phaseshifts fetch-eeasisss --from FILE` compiles EEASiSSS of 2021 by J. Rundgren. You save this file by hand from the page of the publisher, which does not allow programs to fetch it. Without `--from` the command says where it is. [What it corrects](https://liam-deacon.github.io/phaseshifts/eeasisss_package.html).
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
- Four names in `phaseshifts.gui` have new names, see [the table](https://liam-deacon.github.io/phaseshifts/changes_in_version_1.html#old-names-with-a-hint).

### Removed

- The Fortran source and the compiled library, and the translations `phaseshifts.lib.hartfock` and `phaseshifts.lib.phsh`. The five functions `hartfock`, `cavpot`, `phsh_cav`, `phsh_wil` and `phsh_rel` stay.
- The build at the first import, with `PHASESHIFTS_COMPILE_MISSING`.
- 13 examples from the official archive, for Rh and for molecules on Ni and Rh, and `examples/CLEED/rubenz`. The others are made new, with the same names. The icon and resource files for Windows, and two files of `phaseshifts.gui`, are also gone. [The list with all names](https://liam-deacon.github.io/phaseshifts/changes_in_version_1.html#files-which-are-not-in-the-package-any-more).
- `phaseshifts.contrib.xmlrpc_urllib2_transport`, which needed Python 2.

### Fixed

[The complete list][faults] has more than 100 faults with their sizes. The largest are:

- Scattering: `phsh_rel` used the Bessel functions of l = 1 for all l. Up to 1.57 rad, all relativistic phases.
- Scattering: `phsh_rel` made a potential above the muffin-tin zero negative. Up to 0.87 rad for Na on Ni(100).
- Scattering: the sphere ended up to 3.0 % below or 4.5 % above its radius. Mostly 0.001 to 0.05 rad.
- Crystals: too few neighbours for the second and all later types of atoms.
- Crystals: only one atom of each type was used in models from CLEED files. With Python 3 the potential was NaN.
- Crystals: ions had the wrong sign. Up to 1.57 rad for NiO. With the right sign the phase shifts of [charged atoms][charged] are still wrong.
- Crystals: an atom could get the density of another element, different from run to run.
- Files: the energy range was used only for the first type. The others had 20 to 300 eV.
- Files: two runs at the same time could give each other's results.
- Command line: `phsh` 0.1.8 and 0.1.9 ended with a `NameError` or `TypeError` for every calculation which we tried with Python 3.11 on macOS. [What we tried](https://liam-deacon.github.io/phaseshifts/changes_in_version_1.html#old-commands-and-scripts-tried-with-three-versions).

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
| Original program: [a charge is put on the nucleus][charged]          | yes          | yes          | yes   | yes   | yes            | yes   | **yes**         |

[Unreleased]: https://github.com/Liam-Deacon/phaseshifts/compare/v1.1.0...HEAD
[2.0.0]: https://github.com/Liam-Deacon/phaseshifts/compare/v1.1.0...HEAD
[1.1.0]: https://github.com/Liam-Deacon/phaseshifts/compare/v1.0.1...v1.1.0
[1.0.1]: https://github.com/Liam-Deacon/phaseshifts/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/Liam-Deacon/phaseshifts/releases/tag/v1.0.0
[#28]: https://github.com/Liam-Deacon/phaseshifts/pull/28
[#29]: https://github.com/Liam-Deacon/phaseshifts/pull/29
[#34]: https://github.com/Liam-Deacon/phaseshifts/pull/34
[#36]: https://github.com/Liam-Deacon/phaseshifts/pull/36
[#37]: https://github.com/Liam-Deacon/phaseshifts/pull/37
[#38]: https://github.com/Liam-Deacon/phaseshifts/pull/38
[#39]: https://github.com/Liam-Deacon/phaseshifts/pull/39
[#41]: https://github.com/Liam-Deacon/phaseshifts/pull/41
[#42]: https://github.com/Liam-Deacon/phaseshifts/pull/42
[phase-origin]: https://liam-deacon.github.io/phaseshifts/phase_origin.html
[channel-audit]: https://github.com/Liam-Deacon/phaseshifts/tree/master/core/docs/examples/channel_audit
[density-sources]: https://liam-deacon.github.io/phaseshifts/density_sources.html
[upgrade]: https://liam-deacon.github.io/phaseshifts/changes_in_version_1.html
[faults]: https://liam-deacon.github.io/phaseshifts/corrected_faults.html
[file-version]: https://liam-deacon.github.io/phaseshifts/changes_in_version_1.html#with-which-version-was-a-file-made
[old-densities]: https://liam-deacon.github.io/phaseshifts/changes_in_version_1.html#old-densities-and-potentials
[open-shells]: https://liam-deacon.github.io/phaseshifts/corrected_faults.html#the-corrections-of-version-1-0-1
[library]: https://pypi.org/project/phaseshifts-core/
[guide]: https://liam-deacon.github.io/phaseshifts/library/
[calculator]: https://liam-deacon.github.io/phaseshifts/library/try.html
[new-names]: https://github.com/Liam-Deacon/phaseshifts/blob/master/core/CHANGELOG.md
[sources]: https://github.com/Liam-Deacon/phaseshifts/blob/master/core/PROVENANCE.md
[library-page]: https://liam-deacon.github.io/phaseshifts/new_library.html
[numbers]: https://liam-deacon.github.io/phaseshifts/new_library.html#new-library-numbers
[search]: https://liam-deacon.github.io/phaseshifts/scripts.html#cleed-search
[systems]: https://liam-deacon.github.io/phaseshifts/installing_phaseshifts.html#other-systems
[charged]: https://liam-deacon.github.io/phaseshifts/fetching_the_programs.html#charged-atoms
[settling]: https://liam-deacon.github.io/phaseshifts/fetching_the_programs.html#atoms-which-do-not-settle
