# Where each file is from

This package contains only own work and files with a free licence. The programs of A. Barbieri and M. A. Van Hove
(with those of E. L. Shirley and W. Moritz), EEASiSSS of J. Rundgren and ViPErLEED are not in it. The first table has
every file of this repository, and `tests/test_origin.py` checks this. If you add a file, please add it here.

"Own" is the work of Liam Deacon and of the contributors of this package, under the MIT License (`LICENSE.txt`).

## Files in this repository

| Files | Origin | Licence, and where its notice is |
|---|---|---|
| `phaseshifts/*.py` `phaseshifts/*.pyi` `phaseshifts/main.pyw` `phaseshifts/py.typed` `phaseshifts/cli/*` `phaseshifts/doc/*` `phaseshifts/io/*` `phaseshifts/plugins/*` `phaseshifts/tools/*` `phaseshifts/validation/*` `phaseshifts/wasm/*` | own, except `phaseshifts/elements.py` | MIT |
| `phaseshifts/elements.py` | Christoph Gohlke, changed by Liam Deacon | BSD-3-Clause, in the file and in `LICENSE-THIRD-PARTY.txt` |
| `phaseshifts/gui/elements_gui.py` | Christoph Gohlke | BSD-3-Clause, in the file and in `LICENSE-THIRD-PARTY.txt` |
| `phaseshifts/contrib/*` | own. The module of another author in version 0.1.8 is not here, only its names | MIT |
| `phaseshifts/bvh/*` `phaseshifts/eeasisss/*` `phaseshifts/lib/*` `tests/bvh/*` `tests/eeasisss/*` `docs/fetching_the_programs.rst` | own, written new. The corrections have line numbers, check sums and own new text, and no text of the programs. `tests/eeasisss/own_calculation.py` has the layout of the two files between the programs of EEASiSSS (order, size and type of the numbers). This is a fact which each reader of these files needs, written in own words | MIT |
| `phaseshifts/conphas.py` `phaseshifts/conphas.pyi` `tests/test_conphas.py` `tests/test_conphas_details.py` `tests/test_conphas_readers.py` | own, written new from a description of the behaviour, without the old module | MIT |
| `tests/conphas_examples/*` | own input for S on Ag(100), the tables which the programs calculated with it, and the files which the older version of this package made from these tables. `by_hand` is written by hand. The headings are the ones which `conphas.py` needs | MIT |
| `phaseshifts/gui/*.py` `phaseshifts/gui/*.pyi` `phaseshifts/gui/*.ui` `phaseshifts/gui/res/res.qrc` `phaseshifts/gui/res/README.txt` | own, except `elements_gui.py` | MIT |
| `phaseshifts/gui/res/a?.svg` `phaseshifts/gui/res/atoms.svg` `phaseshifts/gui/res/unitcell.svg` `phaseshifts/gui/res/blocks.png` `phaseshifts/gui/res/periodictable_32x32.png` | own pictures | MIT |
| `phaseshifts/gui/res/*_??x*.png` `phaseshifts/gui/res/clock.svg` `phaseshifts/gui/res/export.svg` `phaseshifts/gui/res/import.svg` | icons "Iconic" by P. J. Onori, some of them changed | CC BY-SA 3.0 US, in `phaseshifts/gui/res/README.txt` and in `LICENSE-THIRD-PARTY.txt` |
| `phaseshifts/examples/make_input_files.py` `phaseshifts/examples/input_files/*` | own. The program writes the input files from lattice constants and radii, and the densities are results of a calculation with this input. The names are those of the older versions | MIT |
| `phaseshifts/examples/CLEED/*` | own | MIT |
| `tests/*.py` `tests/old_interface.txt` | own. The list of old names has no argument names of the inner routines of the programs | MIT |
| `tests/Re0001/*` | own input for Re(0001), and results which were calculated with it. The headings in the result files are the ones which a program for LEED needs to read them | MIT |
| `docs/*.rst` `docs/included/*` `docs/extra/*` `docs/_static/*` `README.md` `ChangeLog` `TODO.rst` `AGENTS.md` `ORIGIN.md` `wasm/README.md` | own | MIT |
| `docs/conf.py` `docs/Makefile` `docs/make.bat` | made by `sphinx-quickstart`, changed | own part MIT, template of Sphinx BSD-2-Clause |
| `phaseshifts.png` `docs/phaseshifts.png` | own logo | MIT |
| `tutorial.ipynb` `porting-phshift2007-notes.ipynb` `notebooks/*` | own, without the results of the cells | MIT |
| `CODE_OF_CONDUCT.md` | Contributor Covenant 2.1 | CC BY 4.0, in the file |
| `CONTRIBUTING.md` | own, some paragraphs follow a public template (see the questions below) | MIT |
| `tools/check_archives.py` | own | MIT |
| `tools/old_texts.sums` | check sums of short runs of words of the old texts, to find copies. The texts cannot be read from them | MIT |
| `LICENSE.txt` `LICENSE-THIRD-PARTY.txt` | texts of the licences | |
| `.*` `.github/*` `.settings/*` `.vscode/*` `phaseshifts/.gitignore` `phaseshifts/*/.gitignore` `Makefile` `bandit.yaml` `cspell.yaml` `dockerfiles/*` `environment.yml` `pyproject.toml` `requirements.txt` `requirements-doc.txt` | own settings | MIT |

## Files of the older versions which are not here any more

| Files | Origin | Now |
|---|---|---|
| `phaseshifts/lib/libphsh.f`, `libphsh.f90`, `libphsh.pyf`, `libphsh-f2pywrappers.f`, `libphshmodule.c`, `lib/.phsh.orig/*` | programs of Barbieri and Van Hove, changed, or made from them | `phaseshifts fetch-bvh` |
| `phaseshifts/lib/hartfock.py`, `lib/phsh.py`, old `conphas.py` | translations of these programs into Python | `phaseshifts.bvh`, and a new `conphas.py` |
| `phaseshifts/lib/EEASiSSS/*`, `tests/resources/eeasisss/*` | EEASiSSS of J. Rundgren, and input files from it | `phaseshifts fetch-eeasisss`, or an installed ViPErLEED |
| `docs/bvh_package.rst`, `docs/phshift2007.rst`, `docs/eeasisss_package.rst` | the guides of the authors | short own pages with the same names and a link |
| parts of `docs/introduction.rst` and `README.md` | quotes from the pages of the authors | own words with a link |
| `docs/phaseshifts_0.1.*.pdf` | made from these pages | on the page of the old releases |
| `wasm/*`, `phaseshifts/wasm/dist` | the programs, translated for the browser | returns with version 2.0 |
| most of `examples/input_files/*`, `tests/Re0001/test_cluster.i` | input files from the official archive, or changed from them | own files with the same names, for Au, Cl, I, Ni, O, Re and W |
| the examples for Rh(111), C2Rh, C6Ni6 and CONi | from the official archive or not known | gone |
| `examples/CLEED/nicu`, `examples/CLEED/rubenz` | CLEED, which is under the GPLv3 | an own example `nicu` |
| `tests/dftdata/*` | tables of the NIST, no program used them | gone |
| `docs/docscrape.py`, `docs/docscrape_sphinx.py`, `docs/apigen.py` | numpydoc and nipy, not used | the package `numpydoc` |
| `contrib/xmlrpc_urllib2_transport.py` | published on a web page without a licence | names with a message |
| logo of Qt, `phaseshifts/res/*`, `gui/res_rc.py` | trade mark, copies of the icons, made by a program | the icons are read by an own `gui/res_rc.py` |

## How the comparison was made

All files were compared with the official archive `phshift2007.zip` (SHA-256 `ffb21701...7d68`) and with the removed files
of the first five rows, by a program. It looks for runs of 8 or more equal words, names and numbers. Runs of numbers
alone are not counted, because lattice vectors are the same in every description of a crystal. What was left are
citations, names of files, lists of elements, the text of the MIT License, the vectors of a hexagonal cell and the quantum
numbers of levels. `tools/check_archives.py` repeats the comparison for the wheel and the source archive. With the
option `--texts phshift2007.zip` it compares each run of words. Without it, it has a list with only each fourth run,
because the texts could be read from a complete list.

This finds copies. It does not find a sentence with the same meaning in other words, or a translation.

## What must be equal to the programs

`phaseshifts/bvh/crystal.py` reads the same input files as the program for the potentials and writes files which the
next program reads. So a part of it can only have one form:

* The potentials are on the mesh `r = exp(-8.8 + 0.05 i)` of T. L. Loucks, with 250 points, and `phsh2rel` calculates on
  a mesh with steps of 0.03125 in `log r` up to 60 Bohr. Another mesh would give wrong numbers.
* The input format `HERM` has the orbitals of the tables of F. Herman and S. Skillman, *Atomic Structure Calculations*
  (1963), also without radii. Their mesh starts at zero, has steps of 0.01 Thomas-Fermi lengths, and the steps double
  after each block of points. The length `(3 pi / 4)^(2/3) / 2 = 0.8853` Bohr is physics and not a choice of the
  program.
* The columns of the numbers, the four letters for the kind of a density, and the names in a namelist are the format.
* Lines which another program looks for are written by the programs themselves, not by us.

The order of the steps in this module is own: it makes tables for all atoms first, adds the neighbours by a search in
the cell, and gets the zero from random points. Its report in the details of `cavpot` has own headings.

## Questions for the owner

* `CONTRIBUTING.md` has paragraphs which are also in templates of other projects, probably the open source template of
  Auth0 (MIT). Its origin is not written down.
* The icons "Iconic" have a licence with the condition to share changes in the same way. It is respected, but a set of
  icons under the MIT License would be simpler.
* `docs/porting_phshift2007_notes.rst` and the notebook with the same name describe changes to the programs. They have no
  text of them, but the names of their routines.
