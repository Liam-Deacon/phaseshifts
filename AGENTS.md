# AGENTS.md

## Build, Lint, and Test Commands

- **Install dependencies:** `pip install -e '.[dev,test,input]'`
- **Best practices:**
  Always use a Python virtual environment (venv, conda, etc.) for development and installs.
  Prefer `uv` for managing virtual environments & packages.
- **Never:**
  Use `--break-system-packages` or install packages into the system Python unless absolutely necessary and explicitly confirmed by user. This prevents system breakage and ensures reproducible builds.
- **Run all tests:** `pytest tests/ --verbose`. The tests which need the programs of Barbieri and Van Hove are
  skipped if the programs are not installed. With `PHASESHIFTS_REQUIRE_PROGRAMS=1` they are errors.
- **Run a single test:** `pytest tests/test_phshift2007.py::test_e2e`
- **Lint:** `pre-commit run --all-files`. It runs Ruff, Bandit, mypy and the formatters. The settings of Ruff and mypy are in
  `pyproject.toml`, with a reason for each rule which is switched off. The CI runs the same checks.
- **Build wheel:** `make wheel`
- **Build all:** `make build`
- **Check the archives:** `make check-archives`, see `tools/check_archives.py`
- **Clean artifacts:** `make clean`
- **Docker build:** `make docker`
- **Test coverage:** `pytest --cov=phaseshifts`

## Documentation Build Notes

- **Documentation is generated using Sphinx**. All source files are in the `docs/` directory.
- **Build HTML docs:**
  Run `make html` from the `docs/` directory. Output will be in `docs/_build/html`.
- **Build PDF docs:**
  Run `make latexpdf` from the `docs/` directory. Output will be in `docs/_build/latex`.
- **Clean build artifacts:**
  Run `make clean` in `docs/` to remove all generated files.
- **Other formats:**
  The `docs/Makefile` supports many targets (see `make help`), including `epub`, `man`, `text`, `json`, etc.
- **Prerequisites:**
  Sphinx must be installed (`pip install sphinx`). If `sphinx-build` is not found, follow the error message in the Makefile to install or set your PATH.
- **Troubleshooting:**
  If you see "The 'sphinx-build' command was not found", ensure Sphinx is installed and available in your PATH.
- **Advanced usage:**
  See `docs/Makefile` for all supported build targets and options.

## Documentation Tests

- **Test documentation build:**
  Run `pytest tests/test_docs_build.py` to verify that documentation builds successfully.
- The test will run `make html` in the `docs/` directory and check for the output in `docs/_build/html/index.html`.
- If Sphinx is not installed, the test will be skipped.
- If the build fails, the test will fail and print the error output.
- This helps ensure documentation is always buildable and up-to-date.

## Code Style Guidelines

- **Imports:** Use absolute imports; group stdlib, third-party, and local imports separately.
- **Formatting:** Follow PEP8; max line length 120.
- **Types:** Use type hints where possible, especially for public APIs.
- **Naming:** Use snake_case for functions/variables, PascalCase for classes.
- **Error Handling:** Prefer explicit exceptions; use custom exceptions for CLI errors.
- **Tests:** Place in the `tests/` directory; use `pytest` or `unittest`.
- **Docstrings:** Use the NumPy style. Everything on the page `docs/modules.rst` needs complete sections, because the
  build of the documentation checks them with numpydoc and stops at a warning. Other functions need one line. The files
  `*.pyi` have only types. mypy compares them with `tests/test_types.py`, which uses the package as a user does.
- **Compatibility:** Support Python 3.9 and later with only NumPy. Every public name of the older versions is in
  `tests/old_interface.txt`, and `tests/test_compatibility.py` checks it.
- **Pre-commit:** Run `pre-commit` and `pytest` before commits.

## The library phaseshifts-core

- `phsh` calculates with it since version 2.0. Its source is in `core/`, with its own tests, checks and
  texts, and `pip` installs it from PyPI. `phaseshifts/core.py` is the only module which imports it. It has the units, the files and the messages, but no physics of its own.
- The tools of the Python package leave out `core/`. Do not format it with them. After a change there, run the checks of
  `core/docs/project.rst` and `.github/workflows/core-test.yml`. The results must have the same bits on all systems.
- Before uploading the guide, run the copper comparison in `.github/workflows/docs-build.yml` with Node 22.12
  and the Python environment containing the checked wheel. It compares all 228 phases in radians bit for bit.
- Both have the same version. `core/packaging/release.py` compares it in all files.
- `core/PROVENANCE.md` says what was not used for the library. Do not read the programs of other authors for a change in it.
- No option and no missing library changes the backend without a word. An error names the backend which can do it.
- Tests which need the library are skipped without it. `tests/test_installation.py` installs both wheels into an empty
  environment.

## The programs of Barbieri and Van Hove, and EEASiSSS

- The backends `bvh` and `eeasisss` use programs of other authors. They are not a part of this repository, everybody gets them from the authors. Never
  add their code, their comments, their guide, a translation of them or a program made from them, and do not quote them
  in a commit message. `ORIGIN.md` says where each file is from.
- The command `phaseshifts fetch-bvh` fetches the official package on the computer of the user. Nothing is fetched at
  an installation or at an import, and never in the CI.
- `phaseshifts.bvh` starts these programs. The rest of the package uses only the functions of this module.
- `phaseshifts.eeasisss` does the same for EEASiSSS of 2021. The user saves its file by hand, because the publisher
  does not allow programs to fetch it. The other version of EEASiSSS is used only through an installed ViPErLEED. Always
  say which version made a result.
- Tests without the programs take the recorded results of `tests/stand_in.py`.
- Correct numbers come first. Write down each correction which changes a result in `CHANGELOG.md`,
  with its size, and say there who has to calculate again.

## Agentic Coding Guidelines

- Always run lint and tests after code changes.
- Prefer small, incremental commits with clear messages.
- If modifying build/test infra, update this file.
- If Cursor or Copilot rules are added, include them here.
