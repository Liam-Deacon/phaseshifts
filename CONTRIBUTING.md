# Contributing to the phaseshifts project

A big welcome and thank you for considering contributing to this open source project! We all stand on the shoulders of giants - and with each new contribution we all stand a little taller.

Reading and following these guidelines will help us make the contribution process easy and effective for everyone involved. It also communicates that you agree to respect the time of the developers managing and developing these open source projects. In return, we will reciprocate that respect by addressing your issue, assessing changes, and helping you finalize your pull requests.

## Quick Links

- [Code of Conduct](#code-of-conduct)
- [Getting Started](#getting-started)
  - [Issues](#issues)
  - [Pull Requests](#pull-requests)
- [Checks and Tests](#checks-and-tests)
- [A New Release](#a-new-release)
- [Getting Help](#getting-help)

## Code of Conduct

We take our open-source community seriously and hold ourselves and other
contributors to high standards of communication. By participating and
contributing to this project, you agree to uphold our
[Code of Conduct][code-of-conduct].

## Getting Started

Contributions are made to this repo via Issues and Pull Requests (PRs). A few general guidelines that cover both:

- Search for existing Issues and PRs before creating your own.
- The maintainer(s) try to ensure issues are handled in a timely manner but, depending on the impact, it could take a while to investigate the root cause. A friendly ping in the comment thread to the submitter or a contributor can help draw attention if your issue is blocking.

### Issues

Issues should be used to report problems with the library, request a new feature, or to discuss potential changes before a PR is created. When you create a new Issue, a template will be loaded that will guide you through collecting and providing the information we need to investigate.

If you find an Issue that addresses the problem you're having, please add your own reproduction information to the existing issue rather than creating a new one. Adding a [reaction](https://github.blog/2016-03-10-add-reactions-to-pull-requests-issues-and-comments/) can also help be indicating to our maintainers that a particular problem is affecting more than just the reporter.

### Pull Requests

PRs are always welcome and can be a quick way to get your fix or improvement slated for the next release. In general, PRs should:

- Only fix/add the functionality in question **OR** address wide-spread whitespace/style issues, not both.
- Add unit or integration tests for fixed or changed functionality.
- Address a single concern in the least number of changed lines as possible.
- Include documentation in the repo by editing the `docs/` area.
- Be accompanied by a complete Pull Request template (loaded automatically when a PR is created).

For changes that address core functionality or would require breaking changes (e.g. a major release), it's best to open an Issue to discuss your proposal first. This is not required but can save time creating and reviewing changes.

In general, it is recommended to follow the ["fork-and-pull" Git workflow](https://github.com/susam/gitpr)

1. Fork the repository to your own Github account
2. Clone the project to your machine
3. Create a branch locally with a succinct but descriptive name
4. Commit changes to the branch
5. Follow any formatting and testing guidelines specific to this repo
6. Push changes to your fork
7. Open a PR in our repository and follow the PR template so that we can efficiently review the changes.

## Contribution Requirements

Please make sure your contribution meets these requirements before submitting:

- Follow the code style guidelines:
  - PEP8 with a max line length of 120 characters.
  - Use absolute imports and group stdlib, third-party, and local imports.
  - Add type hints for public APIs where possible.
  - Write NumPy-style docstrings for functions/classes, following the
    [numpydoc documentation style][numpydoc-style].
  - The [Google Python style guide][google-pyguide] is recommended but not
    enforced.
- Do not add code or text of the programs of Barbieri and Van Hove or of
  EEASiSSS. They are the work of other authors, and everybody gets them from the
  authors. `make check-archives` looks for copies, and `ORIGIN.md` says where each
  file is from.
- Run the checks and the tests, see below.
- Update documentation for user-visible changes (Sphinx sources live in
  `docs/`).
- Add a line to the section "Unreleased" of `CHANGELOG.md`. If something which
  worked before is different now, put it into the table "Breaking changes" with
  the real message. If a result changes, write the size and who has to calculate
  again.

## Checks and Tests

```bash
pip install -e '.[dev,test,docs,input]'
pre-commit run --all-files
pytest tests/ --verbose
```

`make lint` runs the hooks which only report: YAML, debug statements, Ruff, Bandit, mypy and markdownlint. The hooks for
trailing whitespace, ends of files, requirements, Black and Prettier correct files, so they are not part of it. CI runs all
hooks with `pre-commit run --all-files --show-diff-on-failure`, with Python 3.13 and pre-commit 4.7.0. For `core/`,
`make lint-core` checks the format and the versions, and `make clippy-core` runs Clippy. `make lint-core` needs Python
3.11 or newer, for example `make lint-core PYTHON=python3.11`.

- `pre-commit` runs Ruff, Bandit, mypy and the formatters with fixed versions.
  The same checks run for each pull request. For one of them, type for example
  `pre-commit run ruff-check --all-files`.
- Ruff looks for faults, Bandit for code which is not safe, and mypy checks the
  types of the public interface in the files `*.pyi`. If a rule is wrong for one
  line, write `# noqa: RULE - the reason` or `# nosec RULE` there. If it is wrong
  for the whole code, switch it off in `pyproject.toml` with the reason. Never
  change a calculation only to please a tool.
- The build of the documentation checks the docstrings of the public interface
  with numpydoc: each parameter, result and error needs a description, and
  numbers need their unit. For a private function one line is enough.
- If your change concerns the calculations with the older programs, type
  `phaseshifts fetch-bvh` and run the tests again. Without these programs the
  tests use recorded results.
- The library `phaseshifts-core` is in the folder `core/`. It is written in Rust,
  and it has its own tests and checks, see `core/README.md`. The commands above
  leave it out. `pip install -e .` takes the library from PyPI. If your change
  needs the one of your folder, install Rust and type `pip install ./core/python`
  first. For a pull request, GitHub builds the library and tests the Python
  package with it.

## A New Release

This package and the library in `core/` have the same version and one release.
`core/docs/release.md` explains the workflow, what to do once at PyPI, and how
to go on if a part fails.

1. Change `__version__` in `phaseshifts/__init__.py` and the version of the
   library. `python core/packaging/release.py 2.0.0` lists each file which still
   has another one. It needs Python 3.11 or newer.
2. In `CHANGELOG.md`, the section of this version has the heading "not released
   yet". Put the date there, and write `v2.0.0` in place of `HEAD` in its link at
   the end. Look at the box "Do I have to calculate again?". A test checks the
   versions, the dates and the links.
3. Start the workflow "Publish Package" with this version, first without
   `publish`. It tests and builds everything and keeps all files as `release`. Then
   start it with `publish`. It uploads `phaseshifts-core` to PyPI, looks if all
   files of it are public, and then uploads `phaseshifts`.
4. Make the release at GitHub by hand. Add the files in the folders `c`, `crate`
   and `npm` of the artefact `release`, and `SHA256SUMS`. Use the section of the
   changelog as its text. For example for 2.0.0:

   ```bash
   awk '/^## \[/ {p = index($0, "[2.0.0]")} /^\[.*\]: / {p = 1} p' CHANGELOG.md
   ```

   This prints the section and the addresses of its links.

5. For the first change after it, start a new section `## [Unreleased]`, with a
   link which compares the new version with `HEAD`. When the next number is
   certain, write it in place of "Unreleased", with "not released yet".

## Getting Help

Please reach out to the
[Q&A boards](https://github.com/Liam-Deacon/phaseshifts/discussions/categories/q-a)
and post your question there in the correct category with a descriptive tag.

[code-of-conduct]: https://github.com/Liam-Deacon/phaseshifts/blob/master/CODE_OF_CONDUCT.md
[google-pyguide]: https://google.github.io/styleguide/pyguide.html
[numpydoc-style]: https://numpydoc.readthedocs.io/en/latest/format.html
