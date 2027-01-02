# phaseshifts-core

<!-- until-release
-->
<a name="not-out-yet"></a>

> [!IMPORTANT]
> **Only the Python library is out.** `pip install phaseshifts-core` gives 2.0.0. There is no GitHub release `v2.0.0`, so
> for Rust, JavaScript, C and C++ use a checkout of this repository. The package `phaseshifts` at PyPI is still 1.1.0, which
> does not use this library.

<!-- /until-release -->
Calculate how electrons scatter from atoms in metals, compounds and surfaces.
For researchers using low-energy electron diffraction (LEED). Start with an
element, an electron density or a radial potential. The result is a table of
phase shifts for a LEED intensity calculation.

**The first version of a new library.** It was compared with published
values and with one other program for phase shifts, not with experiments.
Large parts of the library, its tests and its texts were made with AI tools.
[The sources](PROVENANCE.md) say how it was written, and what was not used.

The library does not calculate spot intensities,
magnetism or self-consistent crystals. It adds fixed atomic densities,
so charge cannot move between atoms. See [what it cannot do](docs/details.md#what-it-cannot-do).
Hartree-Fock is an option for free atoms. For negative ions it
[limits the Watson sphere to 5 Bohr](docs/details.md#why-hartree-fock-stops-at-5-bohr).

[![Launch Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/Liam-Deacon/phaseshifts/HEAD?urlpath=lab/tree/core/notebooks/1_first_phase_shifts.ipynb)
[Read the first notebook](notebooks/1_first_phase_shifts.ipynb) ·
[All six lessons](notebooks/) ·
[Guide and calculator for the browser](https://liam-deacon.github.io/phaseshifts/library/)

The command `phsh`, which reads and writes the files of LEED programs, is in the Python package
[phaseshifts](https://liam-deacon.github.io/phaseshifts/). It uses this library.

## Install

Version 2.0.0.

<!-- until-release
| For | |
| --- | --- |
| Python 3.9 or newer | `pip install phaseshifts-core`. Linux, macOS and Windows with a 64 bit Intel or Arm processor |
| Rust | `cargo add phaseshifts-core --git https://github.com/Liam-Deacon/phaseshifts --tag v2.0.0` |
| JavaScript and TypeScript | `npm install https://github.com/Liam-Deacon/phaseshifts/releases/download/v2.0.0/phaseshifts-2.0.0.tgz` |
| C and C++ | an archive of [the release](https://github.com/Liam-Deacon/phaseshifts/releases), see [the guide](docs/use_from_c.md) |

The library is not at crates.io and not in the registry of npm. The crate and the package for JavaScript are files of the
release at GitHub.
-->
| For | |
| --- | --- |
| Python 3.9 or newer | `pip install phaseshifts-core`. Linux, macOS and Windows with a 64 bit Intel or Arm processor |
| Rust | [Not out yet](#not-out-yet). In the folder `core` of a checkout: `cargo build --release` |
| JavaScript and TypeScript | [Not out yet](#not-out-yet). Build it from a checkout, see [the guide](docs/javascript.rst) |
| C and C++ | [Not out yet](#not-out-yet). Build it from a checkout, see [the guide](docs/use_from_c.md) |

The library is not at crates.io and not in the registry of npm.
<!-- /until-release -->

From the source, in this folder: use Rust 1.85 or later for the
Python bindings. For just the Rust or C library, run `cargo build --release`.

```sh
python3.11 -m venv target/venv
. target/venv/bin/activate
python -m pip install maturin==1.17.1 numpy==2.4.3
python/build.sh target/wheels
python -m pip install --no-deps target/wheels/*.whl
```

## Python

Copper at 100 eV in vacuum. Convert the energy to the crystal reference once.

```python
import phaseshifts_core as ps

a = 3.615 / 2
cell = [[0, a, a], [a, 0, a], [a, a, 0]]
cu = ps.crystal([ps.free_atom(29).atom()], cell, [ps.Site([0, 0, 0], 0)],
                length_unit="angstrom")
energy = cu.energies_hartree([100], energy_unit="ev")
print(ps.phases(cu.potential(0), energy, 3, energy_unit="hartree").mean_rad)
```

## Rust

The core uses Bohr, Hartree and radians. This finite well has a depth of 0.1 Hartree.

```rust
use phaseshifts_core::{phases, Options, Potential};

fn main() -> Result<(), phaseshifts_core::Error> {
    let r = [1., 2., 3., 4., 5., 6., 7.];
    let well = Potential::new(&r, &[-0.1; 7], 0., 7., false)?;
    let table = phases(&well, &[1.], 0, &Options::default())?;
    println!("s phase {} rad", table[0].mean);
    Ok(())
}
```

## C

Link against the library of the archive, or the one built above. Use the [matching header](include/phaseshifts.h).
[The guide for C and C++](docs/use_from_c.md) shows CMake, pkg-config and a complete example with copper.

```c
#include <stdio.h>
#include "phaseshifts.h"

int main(void) {
    double r[] = {1, 2, 3, 4, 5, 6, 7}, e = 1;
    double v[] = {-.1, -.1, -.1, -.1, -.1, -.1, -.1};
    phaseshifts_phase s;
    if (phaseshifts_interface() != PHASESHIFTS_INTERFACE) return 1;
    int status = phaseshifts_solve(r, v, 7, 0, 7, &e, 1, 0, NULL, &s);
    if (!status) printf("s phase %.9f rad\n", s.mean);
    return status;
}
```

## TypeScript and JavaScript

The package in [npm](npm/README.md) runs the same library as WebAssembly, in Node and in a browser.
[Install or build it](docs/javascript.rst), then:

```typescript
import { init, freeAtom, Site, crystal, phases } from "phaseshifts";

await init();
const a = 3.615 / 2;
const cell = [[0, a, a], [a, 0, a], [a, a, 0]];
const cu = crystal([freeAtom(29).atom()], cell, [new Site([0, 0, 0], 0)], { lengthUnit: "angstrom" });
const energy = cu.energiesHartree([100], { energyUnit: "ev" });
console.log(phases(cu.potential(0), energy, 3, { energyUnit: "hartree" }).meanRad);
```

[Detailed conventions, errors and tests](docs/details.md) ·
[For users of version 1](CHANGELOG.md) ·
[Python](python/README.md) · [Build the guide](docs/project.rst) ·
[Sources](PROVENANCE.md) · [Cite](CITATION.cff) · [MIT licence](LICENSE)
