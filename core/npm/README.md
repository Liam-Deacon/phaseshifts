# LEED phase shifts in TypeScript

Calculate a free atom, the potential in a crystal or slab, and the phase shifts
of one atom in it. The ES module runs the Rust library
[phaseshifts-core](https://github.com/Liam-Deacon/phaseshifts/tree/master/core) in WebAssembly. It has
no runtime dependencies. [Try it in the browser](https://liam-deacon.github.io/phaseshifts/library/try.html).

## Install

<!-- until-release
The package is not in the registry of npm. It is a file of the release at GitHub:

```sh
npm install https://github.com/Liam-Deacon/phaseshifts/releases/download/v2.0.0/phaseshifts-2.0.0.tgz
```
-->

The package is not in the registry of npm. It will be a file of the release at GitHub, which is
[not out yet](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/README.md#not-out-yet).
Today, build it from a checkout, see
[Building and testing from source](#building-and-testing-from-source).

<!-- /until-release -->

This is the first version of a new library. It was compared with published values
and with one other program for phase shifts, not with experiments. Large parts of
the library, its tests and its texts were made with AI tools.
[The sources](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/PROVENANCE.md)
say how it was written, and what was not used.

## First calculation

With the package installed, save this as `nickel.mjs` and run
`node nickel.mjs`.

**Read `solid.warnings` after every crystal calculation.** A result can have
plausible numbers even with the wrong units or cell. The example prints all
warnings in one message. The library leaves logging to the caller so workers
and applications can show them where the user will see them, without duplicate
messages in the console.

```ts
import { init, freeAtom, Site, crystal, phases } from "phaseshifts";

await init();
const nickel = freeAtom(28).atom();
const h = 3.52 / 2;
const solid = crystal(
  [nickel],
  [
    [0, h, h],
    [h, 0, h],
    [h, h, 0],
  ],
  [new Site([0, 0, 0], 0)],
  { lengthUnit: "angstrom" },
);
const warnings = Array.from(solid.warnings.values());
if (warnings.length) console.warn(warnings.join("\n"));

const energies = solid.energiesHartree([50, 100, 200], { energyUnit: "ev" });
const p = phases(solid.potential(0), energies, 5, { energyUnit: "hartree" });
for (let i = 0; i < energies.length; i++) {
  const row = p.meanRad.subarray(i * 6, (i + 1) * 6);
  console.log(Array.from(row, (x) => x.toFixed(3)).join(" "));
}
```

Each row gives the mean phases in radians for l = 0 to 5 at one vacuum energy.

```text
-1.354 -0.412 -0.102 0.411 0.079 0.014
1.302 -0.768 -0.114 0.821 0.278 0.090
0.709 -1.217 -0.195 1.234 0.555 0.277
```

## Loading the module

Call `await init()` once in each page, worker or Node process. Use an ES module
in a modern browser or Node 22.12 or later. Without a bundler, serve the built
`dist/` directory over HTTP. Import from `"./dist/index.js"` in the example.
Keep the files together. The loader locates `core.wasm` relative to its own URL.

CommonJS can use `const { init, phases } = require("phaseshifts")` when Node
can load ES modules with `require`. Use Node 22.12 or later for this package.
Loading and calling `configuration` also worked on Node 20.19.5. Call
`await init()` inside an async function.

You can pass a URL object, a string, a Uint8Array or an ArrayBuffer.
Relative strings use the page or worker URL in a browser and the working
directory in Node. Use a trusted release built with the same interface.

## Bundlers

Use the following imports and initialisation at the top of a module. Keep the
rest of the calculation unchanged. Serve the emitted assets alongside the bundle.

**Vite 7.3.8, development server and production build.** Import the asset
explicitly. With dependency optimisation, the default URL can return HTML.

```ts
import { init } from "phaseshifts";
import url from "phaseshifts/core.wasm?url";
await init(url);
```

**webpack 5.101.3, web target.** webpack handles the package's
`new URL("./core.wasm", import.meta.url)` and emits the file.

```ts
import { init } from "phaseshifts";
await init();
```

**esbuild 0.28.2.** Use `esbuild main.ts --bundle --format=esm --loader:.wasm=file --outdir=dist`.
The file loader emits the module and returns its relative path.

```ts
import { init } from "phaseshifts";
import url from "phaseshifts/core.wasm";
await init(new URL(url, import.meta.url));
```

For a separate TypeScript check, use Vite's client types for `?url`.
For esbuild, add `declare module "*.wasm" { const url: string; export default url; }`
to a declaration file.

## Workers

All calculations are synchronous. For a page, run them in a module worker.
In the source tree, the example in `examples/browser/` sends the element
and lattice constant to `worker.ts`. Only the phase values,
energies and warnings come back. Cancel stops the worker. The example accepts
1.5 to 12 Å as a guard against unit mistakes. This limit applies only to the page.

For a smaller example, use a module worker next to the built `dist/` folder.
Save the following as `atom-worker.mjs`.

```ts
import { init, freeAtom } from "./dist/index.js";
await init();
self.onmessage = ({ data }) => self.postMessage(freeAtom(data).summary.totalHartree);
```

In the page's module, start it and request copper.

```ts
const worker = new Worker(new URL("./atom-worker.mjs", import.meta.url), { type: "module" });
worker.onmessage = ({ data }) => console.log(data, "Hartree");
worker.postMessage(29);
```

## Functions and results

| Call                                                                      | Result                                                                                                                                                                                |
| ------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `configuration(protons, charge = 0)`                                      | Ground-state shells as triples of n, l and electron count, or `null` if absent. The charge must be an integer.                                                                        |
| `freeAtom(protons, charge = 0, shells = null, options = {})`              | Density, `summary`, `levels` and `.atom()` for the next step. Give shells for a fractional charge. Models are `relativistic` (default), `local`, `exchange_only` and `hartree_fock`.  |
| `new Atom(r, density, protons, electrons, { lengthUnit })`                | An external density in electrons per cube of the chosen length unit. Give n(r) without a factor of 4πr².                                                                              |
| `new Site(position, kind, radius = 0)`                                    | Cartesian position, zero-based atom index and radius in the cell unit. Zero asks the core to choose the radius.                                                                       |
| `crystal(atoms, cell, sites, { lengthUnit, ...options })`                 | A neutral crystal with three lattice vectors or a slab with two. Read `summary`, `spheres` and `warnings` (a map from number to text).                                                |
| `solid.curves(i)`, `solid.potential(i)`                                   | Radii, potential, Coulomb part and electron density, or the potential for `phases` at site i.                                                                                         |
| `solid.energiesHartree(vacuum, { energyUnit })`                           | Convert to Hartree and subtract the crystal constant. Do this once.                                                                                                                   |
| `new Potential(r, v, radius, { charge, lengthUnit, energyUnit, extend })` | An external potential relative to the constant. Attraction is negative. Use the nuclear charge for a Coulomb singularity and zero for a finite potential. `extend` defaults to false. |
| `phases(potential, energies, lMax, { energyUnit, ...options })`           | Phases for positive energies above the constant, for l from 0 through `lMax` (at most 100).                                                                                           |
| `makeContinuous(p)`                                                       | A pair `[newTable, largestChangeRad]`. Adds multiples of π separately to each phase curve. The energies must increase.                                                                |

Use `"bohr"` or `"angstrom"` for lengths and `"hartree"`, `"rydberg"` or `"ev"`
for energies. These are required even in JavaScript. One Bohr is 0.529177210544 Å.
One Hartree is 27.211386245981 eV or 2 Rydberg. Options with a unit in the name,
such as `sphereBohr`, `firstRadiusBohr` and `maxErrorHartree`, always use that unit.

Site, atom and potential records are frozen.
To change a site, make a new one, for example `new Site(site.position, site.kind, 1)`.
The numerical tables are writable Float64Array copies. Reading a column again
returns the same array. Editing a density, curve or potential leaves the
solver's input unchanged. Use a new atom or potential to supply different data.
Phase tables belong to you. `makeContinuous(p)` reads your edits and returns
a separate table.

The index for energy i and angular momentum l is
`i * (p.lMax + 1) + l` in `upRad`, `downRad`, `meanRad`, `coherence`,
`errorRad` and `meshErrorRad`. Use the separate spin phases if coherence
is much less than one. A large remaining change near π/2 calls for a finer
energy grid. A narrow resonance between two energies can still be missed.

## Errors and limits

- Catch `PhaseShiftError` for calculation failures. Its `code` is the C status,
  `which` holds up to two indices or the n and l of a level, and `value` gives
  extra detail such as a distance in Bohr. Code 13 discards the stopped instance.
  The next calculation starts a fresh one. Code 34 means insufficient memory.
  Pass options as a plain object. Use camel case, for example `speedOfLight`.
  Unknown names throw TypeError and the message lists the allowed names.
  A wrong unit, type or shape can throw TypeError or RangeError. The core checks
  density and potential tables when they are used.
- Elements 1 to 103 are supported. Some ions need explicit shells or a Watson
  sphere. For a negative ion use `sphereBohr: [positiveCharge, radiusBohr]`.
  Hartree-Fock is another model. Neither model is always better. Hartree-Fock
  ignores `exchange` for the atomic density and limits the Watson sphere to
  5 Bohr. The crystal's exchange factor still applies to the scattered electron.
  The density model assumes spherical
  atoms and equal spin densities. The crystal does not redistribute the electrons.
- Use at least seven positive, increasing radii. All potential samples must
  belong to one smooth curve. The mesh error is an estimate. A coarse mesh can
  miss structure.
- For a slab, pass the matching crystal as `bulk` using the same list of atoms.
  Check the cell and radii yourself. The warnings cannot detect every wrong bulk
  or unit. For a single layer there is also `slab: "planes"`.
- WebAssembly needs a little-endian host. Each allocation must be smaller than
  2 GiB. Large calculations can exhaust available memory earlier. Split a long
  energy list into batches and apply continuity across the complete table.

## Building and testing from source

The source is the folder `core/npm` of the [repository](https://github.com/Liam-Deacon/phaseshifts). Use a shell with Node 22.12 or later, npm, Cargo, Rust with the
`wasm32-unknown-unknown` target, a C compiler and Clang. Run from `npm/`.

```sh
npm install --ignore-scripts
npm run build
npm pack --ignore-scripts
```

Install the resulting archive in your application with
`npm install --ignore-scripts ./path-to-archive.tgz`. Only edit TypeScript.
The build emits JavaScript and declarations, checks the wasm32 sizes and offsets
against the header, and copies the release module. Each instance checks the
interface number. TypeDoc can use `src/index.ts` as its entry point.

Run `npm test` for a fresh build, the Rust interface fixtures and all package
checks. With the build and fixtures already present, use `npm run check`. It packs
the archive once. All tests use the files of this archive, unpacked in `.work/package`,
and a release uploads exactly this one. Rust builds into `../target`, as for the other
packages, so nothing is built twice.
If your default Rust compiler lacks the target but rustup stable has it,
use `RUSTC="$(rustup which --toolchain stable rustc)" npm test`.
The tests compare the exact bits in every line of the Rust dump. They also
check invalid input, unit types, memory growth, recovery after a simulated trap
and the example above in a clean installation.

To try the page, run `python3 -m http.server 8000 --bind 127.0.0.1` here and
open [the example](http://127.0.0.1:8000/examples/browser/). Check that copper
at 3.615 Å gives 26 rows and four curves. The first mean phase at 50 eV should
round to -1.23506 rad. Change the element or lattice constant and press Enter.

The package and the Rust core use the [MIT licence](LICENSE).
See [the included notices](LICENSE-libm.txt) for libm 0.2.16.
The [runtime notices](LICENSE-runtime.txt) cover the linked Rust components,
Unicode tables, compiler routines and dlmalloc, for the version of Rust
which built the module.
