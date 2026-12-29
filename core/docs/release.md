# How to make a release

The library phaseshifts-core and the Python package phaseshifts have the same version and one release. The workflow
[publish-to-pypi.yaml](../../.github/workflows/publish-to-pypi.yaml) does it. It is started by hand on GitHub: Actions,
Publish Package, Run workflow. Nothing else starts it.

| | Without `publish` (default) | With `publish` |
| --- | --- | --- |
| All tests, all packages, one look into each file | yes | yes |
| The files as artifact `release` of the run, for 30 days | yes | yes |
| Upload of `phaseshifts-core` to PyPI, and only if all its files are public, of `phaseshifts` | no | yes, this cannot be undone |

It never changes or deletes anything public, and it writes nothing into the repository. These parts you do by hand:

- The release at GitHub. It also has the files for C and C++, Rust and JavaScript.
- crates.io and npm. The library is not there. The crate and the package for JavaScript are files of the release at
  GitHub.

## Once, before the first release of phaseshifts-core

1. Tell PyPI who can upload the new project `phaseshifts-core` ("pending trusted publisher"): the owner and the name of
   this repository, the workflow `publish-to-pypi.yaml` and the environment `pypi`, the same as for `phaseshifts`. There
   is no password and no token. PyPI accepts this for a name which does not exist yet.
2. In the settings of the repository the environment `pypi` allows only the branch `master` and has a required
   reviewer. Then each of the two uploads waits for a click. Without this, everyone who can write into the repository can
   start a publication or repeat a failed one: no file can forbid it.

The names stand only in `Cargo.toml`, `python/pyproject.toml` and `npm/package.json`, and the address of the repository in
`Cargo.toml`. Only this repository can publish, and only its branch `master`. A fork cannot.

## Each release

1. Write the new version into `Cargo.toml`, `python/Cargo.toml` and `../phaseshifts/__init__.py`, run `cargo build` for
   `Cargo.lock`, and let `python3 packaging/release.py 2.0.0` say which other files still have the old one.
2. Do the steps for the changelog in [CONTRIBUTING.md](../../CONTRIBUTING.md), and merge all this into `master`.
3. Run the workflow without `publish`. Look at the artifact `release`.
4. Run it with `publish` for the same commit.
5. If the last job "Both are public" is green, all files at PyPI are equal to the tested ones. Then make the release
   at GitHub by hand, for the tag `v2.0.0` and the commit of the run. Its files are the ones in the folders `c`, `crate` and
   `npm` of the artifact `release` and `SHA256SUMS`. The text of `npm/README.md` tells people to install the package
   for JavaScript from there, so do not change its name.

`packaging/can_fail.py` proves that the checks of the packages and of the release work: it breaks one thing after the
other in copies and expects an error. Run it after a change in `packaging`. It needs the packages of your system,
and for npm the version of Rust in `.github/actions/rust/action.yml`:

```sh
tests/interfaces/check.sh rust
(cd npm && npm ci --ignore-scripts && npm test)
python/build.sh new && python3 packaging/licenses.py python/licenses python/Cargo.toml
maturin sdist --manifest-path python/Cargo.toml --out new
cargo package --locked --no-verify
packaging/archive.sh new/c linux-x86_64        # or macos-aarch64, or windows-x86_64
python3 -m build .. --outdir new/above
python3 packaging/can_fail.py /tmp new/*.whl new/*.tar.gz target/package/*.crate npm/*.tgz new/c/phaseshifts* \
    new/above/*.whl new/above/*.tar.gz
```

## A new version of Rust

Write it into `.github/actions/rust/action.yml`. The job `typescript` then fails until `npm/LICENSE-runtime.txt` is
right for this version:

1. The function names and source paths in `core.wasm` of this job tell which parts of Rust are inside.
2. Take their texts, years and versions from files of the same version on `static.rust-lang.org`:
   `COPYRIGHT-library.html` in `rustc`, and `library/Cargo.lock`, `library/vendor` and
   `library/compiler-builtins/LICENSE.txt` in `rust-src`. Do not only change the numbers.

The jobs for the wheels and for C also fail, until `packaging/rust-standard-library-more.txt` is right. It has the texts
which `COPYRIGHT-library.html` leaves out: of `compiler_builtins`, and of each crate in `library/vendor` which this page
does not name with its version. Compare them with the new files, then add the commit of Rust (`rustc -vV`, the first
nine characters) and the versions.

`packaging/system_libraries.py` compares the libraries of the system in the packages for CMake, Conan and vcpkg with the
ones which this Rust prints. Nobody has to write them by hand. If it fails, Rust or a package manager has changed the
form, then correct `packaging/cmake/phaseshifts-config.cmake` or `conanfile.py`.

## If a part of the publication failed

Do not start a new run. Open the failed run and choose **Re-run failed jobs**. It takes the same tested files again, as
long as GitHub keeps them (30 days). PyPI takes one file after the other, and the repeated job uploads the ones which are
missing.

- **The upload of phaseshifts-core failed.** `phaseshifts` is not public then, and nobody gets a package which cannot be
  installed.
- **"phaseshifts-core is public" failed.** It lists for each file if it is public and equal. If it says "not public yet",
  PyPI was only slow, repeat the job.
- **The upload of phaseshifts failed.** The library is public and complete. Of `phaseshifts` both files, one or none are
  public, and `pip` perhaps takes the new version already. Repeat the failed jobs at once. The release is only complete
  when the job "Both are public" is green, because it compares the checksums of all public files.
- **"No other file of this version is public" failed.** Nothing was uploaded. The version exists already with other
  files, so increase it.
- **It says "PUBLIC, BUT DIFFERENT" or "PUBLIC, BUT NOT IN THIS RELEASE" after the upload.** Someone uploaded other files. No version can
  be uploaded twice, so increase the version and make a new release. Mark the wrong one as yanked.

To see the state at any time: download the artifact `release` and run `python3 packaging/published.py folder`.
