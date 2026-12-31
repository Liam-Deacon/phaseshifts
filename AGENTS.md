# AGENTS.md

phaseshifts calculates how electrons scatter from the atoms of crystals and surfaces, for low-energy electron diffraction
(LEED). `phaseshifts/` is the Python package with the commands `phsh` and `phaseshifts`. `core/` is `phaseshifts-core`, the
Rust library which calculates for it.

## Four rules which never bend

1. **Work on the library in `core/` uses only publications and the library itself.** Whoever changes its numerical code must
   not read programs of other authors, or notes about how they work. This repository has such notes. So if the cause of a
   wrong number can be in `core/`, read [core/AGENTS.md](core/AGENTS.md) first, and search only in `core/src` and `core/tests`,
   never in the whole repository. A session which has read such notes may describe the fault. A new session makes the change.
2. **The programs of Barbieri and Van Hove and EEASiSSS are not a part of this repository.** Never add their code, their
   comments, their guide, a translation of them or a program made from them. Do not quote them, also not in a test or a
   commit message.
3. **Correct numbers come first.** Never change a tolerance, a limit, a recorded result or a reference file to make a
   test pass, and never change a calculation only to please a tool. If a limit is not met, report the number and keep the result.
4. **Nothing gets public without a clear yes of the owner.** This means a release, a tag, an upload, a start of the
   workflow `publish-to-pypi.yaml`, and a merge or push to `master`, because each push to `master` also deploys the website.

## If you change X, read Y first

Some agents load only the files between the root and the folder in which they started. So open the file yourself.

| You work on                                           | Read first                                                                                          |
| ----------------------------------------------------- | --------------------------------------------------------------------------------------------------- |
| anything in `core/`, also its guide and its notebooks | [core/AGENTS.md](core/AGENTS.md)                                                                    |
| a wrong phase shift, or a change of a result          | "Results" below, and only the table and "Unreleased" at the top of [CHANGELOG.md](CHANGELOG.md)     |
| `phaseshifts/bvh/`, `phaseshifts/eeasisss/`           | "Programs of other authors" below, and [ORIGIN.md](ORIGIN.md)                                       |
| other files in `phaseshifts/`                         | "Python package" below                                                                              |
| `docs/`                                               | "Documentation" below                                                                               |
| `tests/`                                              | the first lines of `tests/conftest.py` and `tests/stand_in.py`                                      |
| a new file in any folder                              | [ORIGIN.md](ORIGIN.md). Each file needs a row with its origin and licence                           |
| a workflow in `.github/workflows/`                    | the comment at the top of the file                                                                  |
| a version or a release                                | "A New Release" in [CONTRIBUTING.md](CONTRIBUTING.md), [core/docs/release.md](core/docs/release.md) |

## Commands

Make a worktree of your own for a change (`git worktree add -b <type>/<name> <folder> origin/master`), with a virtual
environment of its own (`uv` or `venv`). Never install into the Python of the system.

```bash
pip install -e '.[dev,test,docs,input]'  # takes the library from PyPI. For the one in core: pip install ./core/python
pre-commit run --all-files               # no hook says "Failed"
pytest tests/                            # ends with code 0. Read how many were skipped, and why
pytest tests/test_origin.py::test_every_file_has_an_origin      # one test: "1 passed", not "skipped"
python -m sphinx -W --keep-going -b html docs docs/_build/html  # "build succeeded."
make check-archives                      # builds the wheel and the source archive, last line "0 problems"
python core/packaging/release.py         # all versions agree, last line "publish=no". Needs Python 3.11
```

Run lint and tests after each change of code, and before each commit. `Makefile` has more targets, each with a comment.
What can surprise you:

- The tests check the installed package. If this is an editable install of another worktree, they check that one without a
  word. `PHASESHIFTS_TEST_USE_SOURCE=1` takes the source of this folder.
- Black formats Python, with 120 characters. Do not run `ruff format`, it formats some files in another way. mypy always
  checks the whole package.
- The hooks leave out `core/`, `notebooks/data/`, `phaseshifts/examples/`, `docs/extra/` and all files in `tests/` which are not
  Python. Each character matters there, so do not format them.
- `tests/test_origin.py` sees only files which git knows. Run it after `git add`.

## Results

- `phaseshifts/core.py` is the only module which imports the library. It has the units, the files and the messages, but no
  physics. Correct wrong physics in `core/`.
- First write a test which shows the fault, with a formula or a published value. Then correct the cause.
- If a result changes, write into "Unreleased" of `CHANGELOG.md` how large the change is and who has to calculate again. Say
  it in the pull request too. If no result changes, say that.
- No option and no missing library changes the backend without a word. An error names the backend which can do it.
- Tests without the old programs take the recorded results of `tests/stand_in.py`. They check files and messages, and
  prove nothing about physics. Tests which need the library are skipped without it, so read the number of skipped tests.

## Python package

- Python 3.9 and later, with only NumPy and the library. All other packages are optional.
- `tests/old_interface.txt` has each public name of the older versions. A name works, or it gives a clear warning or error.
  `tests/test_compatibility.py` has the check sum of this list, so do not edit it.
- The types are in the files `*.pyi`. Change them together with the code, and use a new name in `tests/test_types.py`.
- Everything on the page `docs/modules.rst` needs a complete NumPy docstring with units. The build of the documentation
  stops if a section is missing. Other functions need one line.
- Errors are explicit exceptions, and the commands have their own ones. [CONTRIBUTING.md](CONTRIBUTING.md) has the style.

## Documentation

- `docs/` has the pages of the Python package. The guide of the library is in `core/docs/`, with its own rules.
- Each Markdown file in `docs/` becomes a page of the website, without a warning. So put notes for developers somewhere
  else.
- `make html` in `docs/` does not stop at a warning, GitHub does. Take the command above. `make help` there shows other
  formats.
- `CHANGELOG.md`, `CONTRIBUTING.md` and `CODE_OF_CONDUCT.md` are pages of the website too.

## Programs of other authors

- `phaseshifts fetch-bvh` fetches the programs on the computer of the user. Run it only if the user asks for it. Nothing is
  fetched at an installation, at an import or in the CI. With `PHASESHIFTS_REQUIRE_PROGRAMS=1` a test without them is an error.
- `phaseshifts.bvh` starts these programs. Corrections have line numbers, check sums and new text of our own, never a line
  of the programs.
- `phaseshifts.eeasisss` starts EEASiSSS of 2021. The user saves its file by hand, because the publisher does not allow
  programs to fetch it. The version of 2006 is used only through an installed ViPErLEED. Always say which one made a result.

## Before a pull request

- One concern, small commits which can be reverted, a branch and not `master`. Update the texts which your change makes wrong,
  also this file.
- Commit with the identity which the owner expects. Look at `git config user.name` and `user.email` before the first commit.
- Say in the text what changed, which commands ran with which result, and what you could not run.
