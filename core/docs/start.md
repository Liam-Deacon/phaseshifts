# Install or use Binder

[Try a calculation in your browser](try.rst) without installing anything.
The notebook menus show results computed when the guide was built.
Install the Python package to edit the notebooks locally.

![Copper goes from one atom to a repeating cell and four partial waves.](notebooks/figures/1.svg)

I want to | Go to
--- | ---
Try the menus | [Metal notebook](notebooks/1_first_phase_shifts.ipynb)
Change a calculation | [Install locally](#install)
Check the numbers | [Worked example](method.rst)

For an editable copy, use **Open this notebook in Binder**. Choose **Run All Cells**. A new session may
take several minutes to build. Download your changes before leaving.

## Install

Use Python 3.9 or newer on Linux, macOS or Windows with a 64 bit Intel or
Arm processor.

```sh
pip install phaseshifts-core
```

<!-- until-release
For the command `phsh`, which reads and writes the files of LEED programs,
install the [Python package phaseshifts](https://liam-deacon.github.io/phaseshifts/).
It installs this library too.
-->
The command `phsh`, which reads and writes the files of LEED programs, is in the
[Python package phaseshifts](https://liam-deacon.github.io/phaseshifts/). Its version 2.0, which uses this library, is
[not out yet](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/README.md#not-out-yet).
<!-- /until-release -->
The library is also there for [Rust](rust.rst), [C and C++](use_from_c.md)
and [JavaScript](javascript.rst).

To change the notebooks on your computer, get the
[repository](https://github.com/Liam-Deacon/phaseshifts), run
`pip install phaseshifts-core jupyterlab ipywidgets` and open the folder
`core/notebooks`. Keep the notebooks and their helper together. The last
lesson also reads the numerical references under `core/tests/reference`.

## Install from source

Start in the folder `core` of the repository. Use a standard, lock-enabled
CPython 3.11, a C linker and Rust with Cargo. The bindings need Rust
1.85 or newer.

These commands use a shell on Linux or macOS.

```sh
python3.11 -m venv target/venv
. target/venv/bin/activate
python -m pip install maturin==1.17.1 numpy==2.4.3
python/build.sh target/wheels
python -m pip install --no-deps target/wheels/*.whl
```

Use an empty wheel directory. The first build can take longer than
five minutes.

## Check the installation on copper

Run this in the new environment. The 100 eV row should start at
1.41012 rad. The site index is zero.

```python
import phaseshifts_core as ps
a = 3.615 / 2
atom = ps.free_atom(29)
solid = ps.crystal([atom.atom()], [[0,a,a], [a,0,a], [a,a,0]],
                   [ps.Site([0,0,0], 0)], length_unit="angstrom")
inside = solid.energies_hartree([100], energy_unit="ev")
table = ps.phases(solid.potential(0), inside, 3, energy_unit="hartree")
print(table.mean_rad[0])
```

<details><summary>Check yourself. Is 100 eV above the constant?</summary>

It is the vacuum energy. After conversion and a single subtraction the energy is 4.16086 Hartree.

</details>

## Common mistakes

Symptom | Cause | Remedy
--- | --- | ---
Shifted curve | Double subtraction | Pass `solid.potential(0)` unchanged
Energy error | Wrong units | Pass positive `inside` in Hartree
Jump near π | Equivalent branches | Sample more finely and unwrap
Intensities still change | Too few waves | Increase `l_max` until stable

Next, [read across the copper table](notebooks/1_first_phase_shifts.ipynb).
