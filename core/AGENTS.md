# AGENTS.md for the library phaseshifts-core

Free atoms, potentials of crystals and phase shifts, in Rust with interfaces for C, WebAssembly, JavaScript and Python.
The rules of [the root](../AGENTS.md) hold here too, read them: nothing gets public without a clear yes of the owner, and
numbers come first. Its commands for lint and tests do not cover this folder. The commands are below.

## Independence, before you open other files

- Work from publications and this library alone. Do not open or search the source of other programs for atoms or
  scattering, or notes about how they work. This holds for the internet too. "Not used" in
  [PROVENANCE.md](PROVENANCE.md) says what this means.
- This repository has such notes too. For a change here do not open `bvh/` and `eeasisss/` in `../phaseshifts/` and
  `../tests/`, `../notebooks/`, `../porting-phshift2007-notes.ipynb`, the parts of `../CHANGELOG.md` before 2.0.0, and in
  `../docs/` the pages `corrected_faults.rst`, `changes_in_version_1.rst`, `porting_phshift2007_notes.rst`,
  `fetching_the_programs.rst`, `bvh_package.rst` and `eeasisss_package.rst`.
- Search only in `src` and `tests` (`rg word src tests` here). A wider search prints parts of these notes. In this folder,
  `notebooks/6_compare_with_the_original_programs.ipynb` is one of them too.
- Did this session read a passage of them, or such a program? Then do not change numerical code. Tell the owner. The name of
  a file or of a test in a list does not count.
- The tables in `notebooks/original_programs/` are only for a comparison. Never choose a method or a parameter with them.
- Write each new source and each new package into `PROVENANCE.md`: what you used it for, and if you read all of it, only the
  abstract or nothing. Never cite what you did not check.

## The same bits everywhere

The same input gives the same bits on six systems, and in Rust, C, WebAssembly and Python. GitHub compares them.

- Take `sin`, `exp`, `log` and the like from `libm`, never the methods of `f64`. Those can differ between systems.
- `libm` is the only dependency, and there are no threads. Ask the owner before you change this.
- Never round, never compare with a tolerance and never leave out a system to make this check green.
- For a faster program, run `tests/interfaces/check.sh rust` before the change and keep a copy of
  `target/interfaces/rust.txt`. Run it again after the change and compare both with `cmp`. A different bit is a changed
  result, see "Results" in the root file.

## Commands, in this folder

```sh
cargo fmt --all --check                                         # prints nothing
cargo clippy --locked --workspace --all-targets -- -D warnings  # "Finished"
cargo test --locked --release                                   # each "test result" is "ok"
cargo test --locked --release -- --ignored                      # the slow ones
cargo test --locked -p phaseshifts-python                       # "test result: ok"
tests/interfaces/check.sh                                       # "Rust release = Rust debug = C = WebAssembly"
python/check.sh python3                                         # the wheel. Needs maturin and a network
```

- `tests/interfaces/check.sh` needs `cc`, `node` and the target `wasm32-unknown-unknown`. The error E0463 means that this
  `cargo` does not have the target. `rustup` adds it only to its own `cargo`, not to one of the system.
- For each new test add a change to the list in `tests/can_fail.py` which makes it fail. Run only this one with
  `python3 tests/can_fail.py folder first last`, two numbers in the list. If you edit a line of the source which the list
  names, correct the list too. `folder` is a new empty folder outside the checkout: the script deletes
  `phaseshifts-can-fail` and `phaseshifts-can-fail-build` in it.
- `include/phaseshifts.h` is written by hand. A change of the interface also belongs into `npm/src`, `python/src/lib.rs` and
  `python/phaseshifts_core.pyi`.
- After a change in `packaging/`, run `packaging/can_fail.py`. It needs all built packages, so take the whole list of commands
  from [docs/release.md](docs/release.md).
- [docs/project.rst](docs/project.rst) says how to build the guide. It runs all notebooks.
- Before any upload of the guide, whatever changed, the Chrome check of `../.github/workflows/docs-build.yml` must pass with
  `--python` of a wheel from the same checkout: all 228 copper phases have its bits. GitHub runs it in each build.
