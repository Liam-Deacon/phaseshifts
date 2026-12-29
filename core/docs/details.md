# Detailed reference for phaseshifts-core

Start with a free atom or ion and calculate its density.
Repeat it in a crystal or slab to get a radial potential at each site.
Match a radial Dirac wave to get phase shifts for low-energy electron diffraction (LEED).

I want to | Go to
--- | ---
Calculate a density | [free_atom](#part-1-free-atoms)
Set up the structure | [crystal](#part-2-potential-of-a-crystal-or-slab)
Calculate the angles | [phases](#part-3-phase-shifts-of-one-sphere)
Check the implementation | [Method](#method) and [tests](#tests)

Version 2.0.0 uses Rust with a C interface and WebAssembly.
No other program is required. Each potential uses the constant between
the spheres as its zero. See the [equations](method.rst) and [sources](sources.rst).

From Python: [python/README.md](../python/README.md), with arrays of NumPy and the units Bohr, Angstrom, Hartree,
Rydberg and eV. This is a second crate in the same workspace. The library itself does not need it.

Each part can be used alone, with a density or a potential from another program. It is an independent
program. It reads and writes no files. The sources are listed in [PROVENANCE.md](../PROVENANCE.md).

## Example: from copper to its phases

```rust
use phaseshifts_core::{crystal, free_atom, phases, AtomOptions, CrystalOptions, Options, Site};
const ANGSTROM: f64 = 1.0 / 0.529177210544; // in Bohr
const EV: f64 = 1.0 / 27.211386245981; // in Hartree

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // 1. The free atom: nuclear charge 29, neutral, ground state
    let copper = free_atom(29, 0.0, None, &AtomOptions::default())?;

    // 2. The crystal: face-centred cubic, one atom in the smallest cell. Radius 0: the default radius
    let half = 0.5 * 3.615 * ANGSTROM;
    let cell = [[0.0, half, half], [half, 0.0, half], [half, half, 0.0]];
    let site = Site { position: [0.0; 3], radius: 0.0, kind: 0 };
    let solid = crystal(&[copper.atom()?], &cell, &[site], &CrystalOptions::default(), None)?;
    for warning in solid.warnings() {
        println!("warning: {warning}");
    }

    // 3. The phases for electrons with these energies in the vacuum
    println!("   eV      l = 0      l = 1      l = 2      l = 3   (rad)");
    for ev in [50.0, 100.0, 200.0, 300.0] {
        let energy = solid.energy(ev * EV); // the energy in the crystal
        let table = phases(&solid.potential(0)?, &[energy], 3, &Options::default())?;
        println!("{ev:5} {:10.5} {:10.5} {:10.5} {:10.5}", table[0].mean, table[1].mean, table[2].mean, table[3].mean);
    }
    Ok(())
}
```

```text
   eV      l = 0      l = 1      l = 2      l = 3   (rad)
   50   -1.23506   -0.32113   -0.08753    0.35051
  100    1.41012   -0.68180   -0.09110    0.74147
  200    0.80953   -1.13565   -0.16738    1.16902
  300    0.42404   -1.43308   -0.24595    1.37742
```

A phase is only defined up to multiples of π, so the jump for l = 0 is none. `make_continuous` removes it.
A compound needs one `free_atom` for each element, and `kind` in each `Site` is its number. A surface has
two cell vectors and needs its bulk too, see part 2. The same example in C is
[examples/c/main.c](../examples/c/main.c), and [this page](use_from_c.md) says how to use the library from C and C++.

<details><summary>Check yourself. Why keep a negative constant?</summary>

Subtracting it raises the energy inside the crystal.

</details>

## Part 1: free atoms

Each electron moves in the potential of the nucleus and of the mean density of all electrons, with local
exchange and correlation. The radial Dirac equation gives the levels, the levels give the density, and
this is repeated until nothing changes. [Hartree-Fock](#another-model-hartree-fock) is an option.

### Input and conventions

| Input | Convention |
| --- | --- |
| Element | Nuclear charge from 1 to 103 |
| Charge | Nuclear charge minus electrons, also a fraction if you give the shells |
| Shells | Default configuration or an explicit list of (n, l, electrons) |
| Model | `Relativistic` by default. See the [model comparison](models.rst) |
| Without relativity | A very large speed of light, and the model `Local` |
| [Watson sphere](sources.rst#ions-and-surfaces) | A charged shell to bind electrons. Valid only for negative ions |
| Density n(r) | Both spins, spherical average, electrons per cubic Bohr. Omit 4πr² |
| Energies | Hartree without rest energy. Avoid interpreting levels as ionisation energies |

<details><summary>Shells, models and other outputs</summary>

With no list, `configuration` selects shells for a free atom or a usual ion.
Negative ions have closed shells as in salts. Some entries are excited states.
You can supply fractions. Use n up to 8 and l up to 3.

Electrons stay in their shells, including any inner holes.
They fill j = l ± 1/2 in proportion to 2j + 1.
List order has no effect.

`Relativistic` uses [MacDonald and Vosko exchange and Vosko, Wilk and Nusair correlation](sources.rst#local-exchange-and-correlation).
`Local` drops the exchange correction for relativity. `ExchangeOnly` also drops correlation.
The exchange factor α defaults to 2/3 and can reach 1.5.

[HartreeFock](#another-model-hartree-fock) uses exact exchange without correlation and ignores α.
`FreeAtom::atom` passes n(r) to part 2. Other outputs include levels,
energy contributions, the sum of r² over electrons and estimated errors.

</details>

The result is tested before you get it: the number of electrons and the sum of r² with the interpolation
which part 2 uses, and the virial theorem for each level (with Hartree-Fock the change of the energy with a
coarser mesh) and for the atom. If a test fails, the calculation
is repeated with half of the step. This happens for excited atoms with a node outside of all other
electrons, where ln n has a deep and narrow minimum, never for the atoms and ions of the table. If the
density does not become self-consistent there is an error and no density.

### Errors

Each error has a text which says what is wrong. `Error` in Rust, the number is the status in C.

| Error | What to do |
| --- | --- |
| `NuclearCharge` (35), `Shell` (36), `ElectronCount` (37), `SpeedOfLight` (7), `AtomOptions` (41) | Correct the input. The value and the numbers say which shell, or how many electrons |
| `NoConfiguration` (38) | The table does not contain this ion: give the shells |
| `NegativeIon` (39) | Unbound ion. Try a neutral atom or a Watson sphere |
| `WatsonSphere` (45) | Remove for nonnegative charge. Check the [Hartree-Fock limit](#another-model-hartree-fock) for negative ions |
| `NotBound` (40) | Missing level. Try a configuration nearer the ground state |
| `OpenShells` (46) | Hartree-Fock only. Average densities for integer configurations |
| `NotConverged` (42) | Restore default iterations. Then follow `NotBound` guidance |
| `LongTail` (43) | Over about 1e-8 electrons beyond 200 Bohr. Reduce n |
| `NoResult` (11) | Nonfinite number or no Hartree-Fock trial energy. Check extreme settings |
| `SelfTest` (44) | Self-test failed even at smallest step. Report the fault |

A missing level cannot rule out a real atom. Hartree-Fock can fail to
converge when an electron enters an unintended orbital.
For 3d9.5 4s1.5, average equal parts 3d10 4s1 and 3d9 4s2.
Local density accepts all these shells.

Only in C: an array is too short (1), a wrong pointer (12), and a panic (13).

### The defaults and their reasons

The changes are the largest ones of any phase with l up to 8, for face-centred crystals at 2 Hartree.

| Default | Reason | Another choice changes the phases by |
| --- | --- | --- |
| Neutral atoms, even in oxides and salts | Neutral cell required | MgO with charges ±2, 0.08 rad. Changing radii, 0.11 rad |
| Free atom ground state as in [NIST](sources.rst#radial-equations-and-atomic-checks) | Reproducible choice | Move one electron between d and s, 0.05 to 0.07 rad |
| NIST local model | Reference energies for elements 1 to 92 | Another correlation, 0.0001 to 0.0003 rad |
| Relativistic | Needed for heavy atoms | 0.007 (Ni, Cu), 0.03 (Pd), 0.10 rad (Pt, Au) without |
| Electrons spread over j as 2j + 1 | As in the tables of NIST | 0.0005 (Ni), 0.002 (Pt), 0.012 rad (Pb) if the lower j is filled first |
| Step of ln r at most 0.0125 | Cu and Au, 0.5 to 10 Hartree | Halving the step, at most 1.3e-8 rad |

For Ca₁.₅Sr₀.₅RuO₄(001), replacing neutral atoms by ions left the fit unchanged.
See [Nascimento et al.](sources.rst#ions-and-surfaces), page 035408-7,
left column, cases 1(a) and 1(c).

A metal may favour another configuration, such as Ni 3d9 4s1 instead of 3d8 4s2.
The d to s tests covered Ni, Cu, Pd, Pt and Au.

Slater exchange alone (α = 1) changed phases by 0.2 rad.
Hartree-Fock changed them by 0.04 to 0.05 rad for Ni, Cu and Au.

For comparison: α = 1 instead of 2/3 for the *scattered* electron in part 2 changes them by 0.3 (Cu) and
0.4 rad (Au). So the choices about the physics count much more than the numbers. Try them, and let the
measured curves decide.

### Another model: Hartree-Fock

`AtomOptions { model: AtomModel::HartreeFock, ..Default::default() }`, in C `PHASESHIFTS_MODEL_HARTREE_FOCK`,
in Python `model="hartree_fock"`.

**What it changes: only the density of the free atom.** The exchange between its electrons is exact, so no
electron acts on itself. There is no correlation and no Breit interaction. It is relativistic, and the energy is
the mean over all states of the configuration. The potential of the crystal is made from the density as
before, and the exchange of the scattered electron stays the option of part 2.

**The default stays the local density.** Hartree-Fock is another model, not a better one in every case. It
is not known which of the two agrees better with measured LEED intensities: no R factor was calculated.

**How large the difference is.** Largest change of any phase with l up to 8 between both models, in rad:

| Energy above the constant (Hartree) | 1 | 2 | 4 | 8 | 14 |
| --- | --- | --- | --- | --- | --- |
| Cu | 0.061 | 0.053 | 0.043 | 0.042 | 0.031 |
| Ni | 0.042 | 0.040 | 0.033 | 0.031 | 0.023 |
| Au | 0.031 | 0.043 | 0.034 | 0.025 | 0.021 |
| K | 0.010 | 0.006 | 0.004 | 0.003 | 0.002 |
| Na | 0.023 | 0.020 | 0.018 | 0.014 | 0.010 |
| O in MgO, neutral atoms | 0.016 | 0.014 | 0.012 | 0.009 | 0.007 |
| Mg in MgO, neutral atoms | 0.009 | 0.009 | 0.007 | 0.007 | 0.005 |
| O2- in MgO, both with the sphere (2, 2.28) | 0.004 | 0.009 | 0.006 | 0.004 | 0.003 |
| Mg2+ in MgO | 0.005 | 0.005 | 0.004 | 0.004 | 0.003 |
| Cl- in NaCl, both with the sphere (1, 3.05) | 0.013 | 0.008 | 0.005 | 0.004 | 0.003 |
| Na+ in NaCl | 0.016 | 0.013 | 0.013 | 0.010 | 0.007 |

These are examples with one model of the crystal (spheres which touch or nearly touch, α = 2/3 for the scattered
electron), and no range for others. Compare both models for your crystal. With Hartree-Fock one electron between
d and s in Cu, Ni or Au changes the phases by up to 0.07 to 0.08 rad, more than the model.

**Negative ions.** H-, F-, Cl-, Br- and I- need no sphere, and with your own list of shells O-, S-, Cu-, Au- and
the ions of Li to Cs with the charge -1 too. O2-, S2-, Se2-, Te2-, N3-, He-, Mg- and Ca- are not held: error 39,
or give a sphere. A level below 0 is no proof that the ion holds its electron: H- has more energy here (-0.488) than
the atom H (-0.500). For LEED also try the neutral atoms, as with the default model.

#### Why Hartree-Fock stops at 5 Bohr

The radius of a Watson sphere can be at most 5 Bohr in Hartree-Fock. A wider sphere gives error 45.

*Crystals do not need more.* The usual rule is that the potential inside the sphere, charge / radius, is the
electrostatic potential at the ion in the crystal. With point charges this gives

| Ion | Radius (Bohr) | From | To |
| --- | --- | --- | --- |
| O2- | 2.3 to 3.4 | NiO, MgO, ZnO | Rb2O |
| S2-, Se2- | 3.5 to 3.7 | BaS | K2S |
| Te2- | 3.8 to 4.2 | BaTe | Rb2Te |
| N3- | 2.3 to 2.9 | TiN | LaN |
| I- | 3.8 to 4.2 | KI | CsI (it needs no sphere) |

20 crystals were calculated, others can be outside of these ranges. At a surface the potential is weaker and the
radius a little larger.

*Wider spheres have several solutions.* Without a crystal the second extra electron is not held. The wider the
sphere, the closer the ion comes to this, and then small changes of the start decide where the electron ends. In
O2- with the sphere (2, 6) the sum of r² is 41.9 or 68.6 Bohr², and both look like a finished calculation. We
looked for other solutions with 14 or 15 starts, for radii from 3 to 5.5 Bohr in steps of 0.05, and from 1.5 to 8 in
steps of 0.25:

| Ion | Charge of the sphere | Largest radius with one solution (Bohr) |
| --- | --- | --- |
| O2- | 1 | 4.1 |
| O2- | 2, 2.5 and 3 | 5.5, 5.75 and 6 |
| N2- | 1 | 4.4 |
| N3- | 2 | 3.55 |
| N3- | 3 | 4.6 |
| N3- | 3.75 and 4.5 | 4.75 and 5.2 |
| C4- | 3, 4 and 5 | 4.35, 5.2 and 4.9 |

No second one was found for B-, C-, N-, O-, C2-, C3-, N2-, Si4-, P3- and As3- with the charge of the ion up to 5.5
Bohr, and for S2-, Se2-, Te2-, H-, F- and Cl- up to 8.

*Below the limit* an ion in a sphere is calculated from three starts. If they do not agree, or one fails, there is
no result but an error (45, or 42 when the usual start does not converge). O2- with the charge 0.5 or 1.5 and N3-
with 2.25 or 2.5 never converge between 3 and 5.5 Bohr. **Give the sphere the charge of the ion:** then no second
solution was missed in these tests. With another charge you can get one of several solutions without an error. This
happened for N3- with the charge 2 from 3.85 Bohr on and with 3.75 from 4.8, and for C4- with the charge 3 from 4.6
and with 5 from 4.95.

*Who used wider ones:* [Guo and Whitehead](sources.rst#ions-and-surfaces) (Croatica Chemica Acta 64 (1991) 217) went up to 74 Bohr to find
out if doubly charged ions exist without a crystal. That is another question than the potential of a crystal. They used
a density functional, and had difficulties of the same kind: above 10 Bohr no calculation converged from the usual
start. This program is not made for that question.

*What to do instead:* the radius from the rule above, neutral atoms (the default for LEED), or the local density. The
local density takes wider spheres, but we did not look for several solutions there.

#### Hartree-Fock timings and other limits

**Time.** 0.006 s for H, 0.16 s for Cu, 0.39 s for Au and 0.56 s for U, about twice the default model for heavy
atoms. An ion in a sphere takes longer because of the three starts: 0.11 s for O2-, 0.6 s for Te2-.

**Limits.**

- At most one shell with a fraction of electrons, and at most one partly filled shell of each l. Otherwise the
  number of pairs of electrons is not known, or the density far away is wrong. This is error 46.
- A shell is full, or at least 0.1 electrons are missing. Between them the orbitals of this shell and of a full
  one with the same l change so slowly that the calculation can stop too early. With less than 1e-4 electrons missing it
  is treated as full, which changes the levels by less than 1e-9 Hartree for light atoms, and by 5e-7 for 1s of U.
  All between is error 46. Take the full shell, or the mean of the densities with the full shell and with one
  electron less.
- The speed of light is at least 1.1 times the nuclear charge, for all models. Nearer to it the density at the
  nucleus is too steep: with 1.0001 the energy in the field of the nucleus was wrong by 1.4e-6 of its value, with 1.1 it
  is right to 1e-9. This is error 7. Take the real value, or a very large one for a calculation without relativity.
- The step is at most 0.025.
- An electron in a free outer shell sometimes falls into a lower orbital with the same l, for example from 5d to
  4d in K. This is error 42 and not a result. An open f shell can have more than one solution. The program gives
  the one which it finds from its start, and for Ac 5f1 7s2 it finds none.

### What it cannot do

- **Self-consistent crystals.** Free atoms are a reproducible start which has worked for many metals.
  They are not always good enough: for TiO2(110) [Lindsay et al.](sources.rst#ions-and-surfaces) (Phys. Rev. Lett. 94, 246102 (2005),
  abstract) say that self-consistent phase shifts without adjustable parameters "provide a more reliable
  description of the electron scattering than traditional approaches". For oxides and other compounds with
  much charge between the atoms try a potential from a program for solids too, and give it to part 3.
- **Magnetism.** Both spins have the same density.
- **Negative ions without help in the local density.** The default model holds only a part of an extra electron: 0.7 for H,
  0.8 for O, 0.85 for F and 0.95 for Cl, Br and I. H-, O2-, F- and Cl- give the error `NegativeIon`. This is
  a limit of the model, not of nature. With `ExchangeOnly` and α = 1 F-, Cl-, Br- and I- are bound, and with Hartree-Fock
  H- too. The
  program never adds a sphere by itself. With a Watson sphere the density depends on its radius:

  | Ion and shell charge | Radius (Bohr) | Highest level (Hartree) | Sum of r² over all electrons (Bohr²) |
  | --- | --- | --- | --- |
  | O2-, charge 2 | 2.28 | -0.2545 | 23.7 |
  | O2-, charge 2 | 2.65 | -0.2151 | 26.3 |
  | F-, charge 1 | 2.50 | -0.2906 | 15.9 |
  | Cl-, charge 1 | 3.05 | -0.2739 | 36.2 |

  The first line is `AtomOptions { sphere: Some((2.0, 2.28)), ..Default::default() }` with the charge -2.
  `total` is the energy without the sphere. These are examples and no advice for a radius.
- Atoms which are not round, single terms of an open shell, and a nucleus with a size.
- Shells which are much larger than an atom: at most 200 Bohr.

### How good

The NIST and Visscher comparisons match each source's speed of light.
The latter compares total energies of He, O, Na, Cr, Ni, Cu, La, Au and U.
The second solver tested all 194 atoms and ions with steps differing by up to 0.1 %.
Its phase tests used Cu and NaCl.

| Compared with | Largest difference |
| --- | --- |
| [NIST](sources.rst#radial-equations-and-atomic-checks) default model, selected results for 29 atoms and ions, H to U | Total 8e-7 Hartree (Pt), level 1.1e-6 Hartree (W 1s) |
| The same for the model `Local` without the relativistic exchange | 1.0e-6 (Au+) and 1.2e-6 (Au+ 1s) |
| Values with 8 digits for uranium ([Čertík, Pask, Vackář](sources.rst#radial-equations-and-atomic-checks)), both models | 5e-8 |
| Exact levels of one electron, n up to 7, Z = 29, 79, 92 | 1.4e-15, relative |
| A second solver in Python, written separately from the same text | Total 4e-9 Hartree, levels 3e-9 Hartree, phases 5e-9 rad |
| Hartree-Fock, [Visscher and Dyall](sources.rst#configuration-averages) (1997), point nucleus | 5e-11, relative. Single levels and mean radii of Ni and Au 2e-8, relative |
| Hartree-Fock: H-, F- and Cl- without relativity ([Lehtola](sources.rst#configuration-averages)) | 1.4e-8 Hartree |
| Hartree-Fock: the densities of an own program in Python for 37 atoms and ions | 1.5e-9, relative, where n is above 1e-6 electrons per cubic Bohr, 6e-9 everywhere |

All 103 neutral atoms and 91 positive ions of the table converge, in 13 to 20 iterations. For 21 elements
from H to U one of the outer electrons was moved to each free level with n up to 8 and l up to 3: all 807
excited atoms have a result, one in six of them with a smaller step.

With Hartree-Fock these 194 and H-, F-, Cl-, Br- and I- converge in 8 to 30 iterations. Of the 807 excited atoms
245 have shells which it does not take. Of the other 562 it calculates 477. 64 with n = 8 are too large, and in 21
the electron fell into another orbital or nothing converged.

**The estimated errors are no limits.** What was measured against the step 0.00625 (0.003125 for the second
line), without differences below 2e-11 Hartree, which come from rounding:

| Test | `total_error` | `level_error` |
| --- | --- | --- |
| Atoms and positive ions of the table, steps 0.0125, 0.025 and 0.05 | never smaller than the real error | never smaller |
| The 807 excited atoms, step 0.0125 | never smaller | up to 118 times too small, the largest real error was 1.1e-6 Hartree |
| The same, step 0.05 | 3 of them up to 1.2 times too small | up to 23 times too small, the largest real error was 6.6e-6 Hartree |

For Hartree-Fock (the 199 atoms and ions, step 0.025 against 0.0125, and 0.0125 against 0.00625) `total_error` was
never smaller than the change, and `level_error` up to 1.1 times too small.

Z above 92, the Watson sphere and `ExchangeOnly` were only compared with the second solver, because there
are no tables. No R factor was calculated with these atoms yet.

<details><summary>Check yourself. Is a converged free atom a model of the whole solid?</summary>

No. Its neighbours enter at the next step.

</details>

## Part 2: potential of a crystal or slab

The densities and Coulomb potentials of free atoms are added, and averaged over the spheres around
each atom. Exchange is the local one of the averaged density. The result is not self-consistent:
charge does not move between the atoms, except for whole ions if you give them.

### Input and conventions

| Input | Convention |
| --- | --- |
| Units | Bohr, Hartree, electrons per cubic Bohr. Attraction is negative, vacuum zero |
| Atom | Seven or more increasing positive radii, density n, nuclear charge and electron count |
| Table | `FreeAtom::atom` or a logarithmic table. See sampling below |
| Noise in the table | Inspect `table_end` for truncation |
| Ion | Fewer or more electrons than the nuclear charge. The cell must be neutral |
| Empty sphere | Charge 0, no electrons, density 0, and a radius |
| Cell | Three vectors in bulk, two for slabs. Cartesian positions can lie outside |
| Radius | Give each radius or use 0 for automatic boundaries |
| Overlap | Error unless accepted with warning. Never enclose another centre |
| Exchange | -3/2 α (3n/π)^(1/3), α = 2/3 by default, up to 1.5. No correlation |
| Constant between the spheres | A averages V_C + V_x(n). B evaluates exchange at the mean density |
| Constant of a slab | Matching bulk by default. For one layer, average between outer planes |

<details><summary>Sampling, noise, radii and averages</summary>

Supply the volume density. The code rescales it to the electron count
and warns above a change of 1e-3 electrons. A separate table should
start at 1e-6 Bohr or earlier if the result starts earlier.
Use steps of 0.0125 in ln r (0.025 for light atoms).

Aim for fewer than 1e-7 electrons beyond the table. Interpolation uses
a cubic spline of ln n in ln r. Beyond the table the tail is exponential.
Noise can have either sign or give zeros.

The table stops before the first nonpositive sample, where density
decreases even with alternate samples. At most 1e-5 electrons may
remain outside, counting absolute values. More gives an error.

Cells can have any shape and no fixed site limit. See [time](#time).
Automatic spheres touch at equal free Coulomb potential. Equal atoms
share the distance equally. The closest constraint wins.

For ions use neutral potentials with the same densities. Both constant
estimates are returned, with mean V_C and n. A is the default.
The bulk calculation for a slab needs matching atoms and radii.

</details>

The potential of a sphere is relative to the constant. **An electron with the energy E above the
vacuum has E - constant in the crystal** (`Crystal::energy`, the constant is negative). This shift is
made once, in the energies. `Crystal::potential` hands V over to part 3 without any conversion.

### Errors and warnings

`error` is an estimate for the numerical error of the constant and of all potentials beyond 0.5 Bohr.
Above `max_error` (1e-5 Hartree by default) there is no result. It has five parts, which are also given:

| Part | From |
| --- | --- |
| `table_error` | Rounding plus alternate-point sampling, including checks between the points |
| `cutoff_error` | more neighbours, and a limit for all others |
| `integral_error` | more points in the integral between the spheres |
| `check_error` | the mean values from two different ways (spheres that do not overlap) |
| `ends_error` | Missing or truncated electrons and density beyond both ends |

`inner_error` is the same estimate for all radii. It has no limit, only a warning above 1e-2 Hartree,
because an electron near the nucleus is fast: in models with Z = 13 and 79 an error of 0.01 Hartree
everywhere inside of 0.5 Bohr changes the phases from 20 to 600 eV by at most 0.002 rad, as much as
0.001 Hartree beyond 0.5 Bohr.

**At a narrow resonance a phase can be wrong by more.** It changes there by π within a very small range
of energy, and a small error of the potential moves this range a little. In a model with a resonance
0.003 eV wide at 5.44 eV (l = 2) an `error` of 2e-6 Hartree gave a phase which was wrong by 0.0105 rad.
This is the right phase for an energy which is 0.00002 eV different. At 2, 8 and 20 eV the phase was
right within 2e-8 rad.

In 240 runs with tables which were coarse, too short, rounded or without some electrons both estimates
were always larger than the real errors, at least 1.1 times. It is no proof of a limit.
**They do not contain** the free atoms themselves, the choice of radii and exchange, the effect of the
table on *default* radii (the estimate is for the radii in the result), and `slab_error`.

**The atoms of part 1 with the default step need no other `max_error`.** For Cu, Au and NaCl `error` was 3e-7 to
1e-6 Hartree. Coarser atoms can need a larger one: for Cu it is 4e-6 with the step 0.025, but 6e-5 with 0.05,
which is error 29, and Ag has this error already at 0.025.
**Tables of other programs need a larger one**, about 3e-3. With tables from another program for 12
elements `error` was 2e-4 to 1.7e-3 Hartree, the largest for tungsten. Two things count:

- Digits. The exchange potential takes a third of the relative error of the density at each point.
  Largest `error` for models of atoms, and `inner_error` in brackets:

  | Digits | Z = 1 | Z = 4 | Z = 13 | Z = 79 |
  | --- | --- | --- | --- | --- |
  | 5 | 3e-5 (3e-5) | 4e-5 (1e-4) | 7e-5 (9e-4) | 4e-4 (4e-3) |
  | 6 | 3e-6 (4e-6) | 3e-6 (2e-5) | 9e-6 (8e-5) | 4e-5 (3e-4) |
  | 7 | 5e-7 (5e-7) | 2e-6 (3e-6) | 4e-6 (1e-5) | 4e-5 (5e-5) |

- Electrons. The potential of missing electrons, which may have been far outside, is at most twice
  their number beyond 0.5 Bohr. For 5e-4 electrons `error` is 7e-4 (Z = 13) to 9e-4 Hartree (Z = 79),
  and `inner_error` 2e-3 to 3e-3. The warning starts at 1e-3 electrons.

**The bulk of a slab.** Its exchange must be the same. `slab_error` says how well both agree: the
largest difference of the potential at the radius between the atoms of the two deepest layers of each
kind and the same atoms in the bulk (only the deepest layer, if the next one is the surface). It is
always given, and is a warning above 1e-3 Hartree: the slab is too thin, or its structure is not the one
of the bulk. **Add layers until the warning is gone.** For nickel (100), without and with sodium or
oxygen on it, `slab_error` is 2e-3 to 4e-3 Hartree with four to six layers, 2e-5 to 6e-4 with seven, and
less than 6e-5 with nine. For a thin slab with the right structure the constant is still right. With
only one layer below the surface there is another warning, because this comparison cannot show that more
layers would change nothing.

The comparison cannot find every wrong bulk. Atoms with very few electrons hardly feel the next layer: for
neutral hydrogen with a distance of 5.5 instead of 6.5 Bohr between the layers of the bulk, `slab_error` is
only 8e-4 Hartree, without a warning, but the constant is wrong by 0.011 Hartree. Check the cell of the bulk
yourself.

Without ions the orientation of the bulk does not matter, but each of its kinds of atoms must be among
these deepest layers with the same radius, and below the surface, otherwise there is an error. The
surface is the lowest and the highest layer of these kinds, so at least three layers are needed. If a
crystal has more different layers than the ones which are compared, give the bulk in the orientation of
the slab. Then a complete repeat of it is enough, as for ions.

**Ions.** The zero of a crystal of ions is the mean of the ionic potential (the point charges) over
the cell. Other programs may count from another zero, for example one that depends on the radii. So
constants of ionic crystals cannot be compared between programs without this.

The zero of a slab is the vacuum. So the constant of a bulk needs a shift, the mean of the ionic
potential over one repeat of the bulk. This is 2π/Ω Σ Q z² for whole repeats without another surface,
and 0 if each plane is neutral, also for planes of ions on a metal. **So a slab of ions must contain in
its middle one complete repeat of the cell of its bulk, and the next plane above or below it**, in the
same orientation: each atom with the same kind, radius and place, and no other atom between them. After
one common shift, each atom can be up to 0.01 Bohr away from its place. Otherwise there is an error
(status 33).

If the surfaces of a slab are relaxed, take the shortest cell for the bulk, its third vector can be
oblique, or more layers. The best cell has the same surface vectors as the slab. The usual cube of a
face centred crystal is also accepted for a slab with the smallest surface vectors, but its repeat is
longer: whole multiples of the vectors of the slab, up to 6, must be lattice vectors of the bulk.

A slab with a dipole above 0.1 Hartree is refused, above 1e-6 there is a warning, and the zero is then
the middle between both sides. `dipole` is the energy of an electron above the slab minus the one below,
so it is positive if the negative ions are above the positive ones. Above is the side to which the cross
product of both vectors points.

The warnings are signs of a wrong unit or structure which do not stop the program: read them. For
example two atoms nearer than 1.4 Bohr, a mean potential between spheres below -1.2 Hartree, or an atom which is too small
or large for its charge.

**A slab in a box is not a crystal.** The mean over a vacuum is not the constant of a crystal. For six
to three layers of an aluminium model 2 Bohr of vacuum give an error of 2 to 3 eV, 4 Bohr of 4 to 5 eV
and 8 Bohr of 6 to 8 eV. Use the cell of a slab with two vectors. There is a warning if a place is more
than 3 Bohr from the nearest sphere, or if at least four layers have equal distances within 15 % and one
distance is larger by 40 % and by 1.5 Bohr. **Not noticed** are up to about 4.5 Bohr of vacuum if there
are only three layers, or if the distances of the layers are more different, for example with other
atoms on the surface, or if the cell contains the slab and its vacuum twice. So look at `gap` in the
result: no place is farther than this from the nearest sphere (the largest distance can be a little
smaller). It is 0.7 to 2.4 Bohr in usual crystals with touching spheres. Graphite, BN, MoS2, Bi2Se3 and
black phosphorus have 2.0 to 2.8 and no warning, because their gaps are a part of the crystal. The
constant is then the mean with the gaps.

**A lattice in Angstrom is not always noticed.** Of eight usual crystals given in Angstrom by
mistake, Li, Na, C and Si gave the warning for the constant. K and solid Ne, Xe and He gave a wrong
result without any warning, because their constant is then like the one of a normal metal. Look at
the radii in the result.

The lengths are always in Bohr. The interface for Python asks for the unit of length and energy, without a
default. The same is planned for npm.

### Time

Free atoms, one thread of an Apple M4 Max which was busy, with the estimate of the error: 0.008 s for H,
0.08 s for Cu, 0.18 s for Au and 0.22 s for U. With Hartree-Fock 0.006, 0.16, 0.39 and 0.56 s.

Crystals with 600 radii per atom, one thread of an Apple M4 Max: 0.06 s for 1 atom in the cell, 0.23 s for 4 and
1.4 s for 20, with the estimate of the error. One phase takes 0.03 ms.

Large cells, with an atom like aluminium. The estimate of the error is always included, for a
crystal of 100 atoms it is a fifth of the time:

| Atoms | Crystal | Slab with the constant of its bulk |
| --- | --- | --- |
| 20 | 1.8 s | 0.05 s |
| 100 | 12 s | 0.3 s |
| 500 | 83 s | 1.9 s |
| 2000 | 630 s | 12 s |

The time grows with the number of atoms, and for more than about 500 atoms nearly with its square. With
2000 atoms a crystal needs about half of it for the cells around the atoms, and a slab nearly all of it
for the cutoff. A larger cell gives the same potentials as the small one: r V within 2e-8 Hartree Bohr with 2000 atoms.

There is no fixed limit for a slab. A crystal with more than about 8700 atoms in a cube, or fewer in a
long or flat cell, has too many neighbours (status 28). If there is not enough memory it is status 34, also
in WebAssembly. On macOS a slab of 2000 atoms needs 43 MB, most of it for the results, and a crystal
600 MB. In WebAssembly a crystal of 1728 atoms needs 160 MB.

<details><summary>Check yourself. Must a potential vanish at its last interior point?</summary>

No. The reference is an average between spheres.

</details>

## Part 3: phase shifts of one sphere

### Input and conventions

| Input | Convention |
| --- | --- |
| Units | Bohr, Hartree, radian. Energies count from the muffin-tin zero, without the rest energy |
| Mesh | At least seven increasing positive radii. Exclude zero |
| Origin | Nuclear charge Z for V approaching −Z/r. Use 0 for finite V |
| Between mesh points | Cubic spline of r V(r) in r with extra knot −Z at zero |
| Radius R | Above first point, through last by default. Potential vanishes outside R |
| R beyond the last mesh point | Error unless extended. Continue the last piece by at most one interval |
| Speed of light | 137.035999177, can be changed. A very large value gives the result without relativity |
| Wave number outside | k = sqrt(2E + E²/c²). Optional k = sqrt(2E) |
| Wave outside | r (cos δ j_l(kr) - sin δ y_l(kr)) |

The first r V values must extrapolate to −Z at zero. Continue a smooth
curve beyond R. Zero padding spoils the last interval. Inspect `mesh_error`.

The optional wave number matches P and its exterior slope where V = 0
to a Schrödinger wave. Using the interior slope would change the match.
Even a sphere with zero potential can then have small nonzero phases.

A wrong charge, or V in Rydberg, is only noticed at the origin. If V has a Coulomb singularity and
the first radius is 0.01 Bohr or less, a charge wrong by 1 and Rydberg values gave an error for
all Z from 1 to 100 in the tests. With larger first radii this becomes less sure. For a potential
which is finite at the origin nothing can be noticed.

### Result for each energy and l

- `up` for j = l + 1/2, between -π/2 and π/2, and `down` for j = l - 1/2, at the value nearest to
  `up`. For l = 0 `down` is a copy of `up`.
- `mean` and `coherence`, see below.
- `error`, a limit for the numerical error (neglected terms and rounding, first order). With the
  default tolerance it is at most about 1e-11 rad in the tests up to 22 Hartree, the real error is
  below 1e-13. At 1e6 Hartree it is 1e-10.
- `mesh_error`, an estimate for the effect of the interpolation. This is the larger one: up to
  3e-5 rad for Z = 79 on a logarithmic mesh with steps of 0.03, where the real effect is 2e-6.

The two errors are the largest ones of `up`, `down` and `mean`.

#### One phase for both spins

A LEED program without spin puts one phase d into t = sin(d) exp(i d). It needs the average of t
over both spins, which is (S - 1)/(2i) with

```text
S = ((l + 1) exp(2i up) + l exp(2i down))/(2l + 1) = coherence exp(2i mean)
```

`mean` is half of the angle of S, on the branch nearest to `up`, and `coherence` is |S|. For small
differences `mean` is the usual ((l + 1) up + l down)/(2l + 1). S does not change if a multiple of
π is added to a phase, and it is never 0. So no branch has to be chosen, and `mean` is a
continuous function of the energy except for multiples of π, also in a resonance.

`coherence` is 1 for equal phases and at least 1/(2l + 1). If it is clearly smaller than 1, no
single real phase gives the average of t. A program which can should then use the two phases.

`make_continuous` adds multiples of π to `up`, `down` and `mean`, to each curve separately, and
starts with the values at the first energy. It is never called for you. The energies must increase
and must be close enough together: it returns the largest change between two energies which is
left. If this is not much smaller than π/2, take more energies.

#### How good is `mesh_error`

It is the integral of the difference between the spline and two other splines, each through every
second point. For random potentials (sums of two cosines, screened Coulomb potentials with a
constant) on random meshes, real error/`mesh_error`, 4000 cases per row:

| Points | Median | Above 1 | Largest | Largest with at least 4 points for each wave |
| --- | --- | --- | --- | --- |
| 7 to 10 | 0.026 | 1.8 % | 25 | 2.9 |
| 11 to 16 | 0.024 | 0.9 % | 14 | 5.8 |
| 17 to 40 | 0.027 | 0.1 % | 1.6 | 1.4 |
| 41 to 150 | 0.029 | 0.1 % | 2.2 | 2.2 |

So it is usually about 40 times too large, and on a mesh of a few points it is sometimes too small.
If a wave of the potential has fewer than about 4 points, the points do not show it, and no
estimate can.

<details><summary>Check yourself. Can a single real phase retain two distinct spin amplitudes?</summary>

Check coherence. A value below one means the average is shorter than a unit arrow.

</details>

## Method

**Free atoms.** The unknown is x = r V + Z on a mesh with equal steps of ln r. Between the points it is a
cubic spline in r, so P and Q are power series in each interval, as in part 3. Integrate outwards from the exact
start at r = 0, and inwards from far outside. The jump in the middle gives the correction of the energy
([src/bound.rs](../src/bound.rs)). Anderson's method finds the x which gives itself again
([src/free_atom.rs](../src/free_atom.rs)), it starts with the statistical model of an atom in the form of Molière.

Integrals are sums with corrections at both ends ([src/mesh.rs](../src/mesh.rs)). The estimated error
is the change with every second point, divided by 14 (the order of the method gives 15, with coarse steps
this was a little too small). For the total energy it is the difference of both sides of the virial theorem
if this is larger, because the change can be small by chance for excited atoms. The mesh is moved so that
the radius of a Watson sphere is one of its points.

**Potential.** J_k(x) is the integral of t (t - x)^k/k! n(t) from x to infinity. All averages of a
neighbour over a sphere, and all integrals over spheres, follow from J_0 to J_4 without a numerical
integral ([src/atom.rs](../src/atom.rs)). Only for r below 0.05 times the distance d of the neighbour
the average is a Gauss sum with eight points, because the formula would lose digits.

The means of
V_C and n between the spheres come from sums over the atoms if no spheres overlap. For exchange, and
for overlapping spheres, the space is divided into one cell per atom (the planes where |p|² - R² is
equal for two atoms), each cell into pyramids, and each pyramid gets Gauss points outside of the
sphere ([src/cell.rs](../src/cell.rs)). Pyramids are divided until the change is small. Ions are
neutral atoms plus point charges, summed after Ewald in three or two dimensions
([src/ewald.rs](../src/ewald.rs)).

**Phases.** With P = r g and Q = r f, P and Q are power series in each mesh interval, because r V is a cubic
polynomial there. The first interval begins at r = 0 with the exact power r^γ, so there is no
starting radius and no approximate starting value. The number of terms follows from the
tolerance. The error limit uses that P1 Q2 - Q1 P2 of two solutions does not depend on r.

Only + - * / and sqrt, and functions of the crate `libm` are used. All results are equal
bit for bit on the computer and in WebAssembly.

The C functions are described in [include/phaseshifts.h](../include/phaseshifts.h), the WebAssembly
module has the same ones and `phaseshifts_alloc` and `phaseshifts_free`
([example](../tests/interfaces/check.mjs)). Each change of a structure or function changes the number
`PHASESHIFTS_INTERFACE` in the header. Build your program again with each new header, and check when it
starts that `phaseshifts_interface()` is equal to this number.

Wrong input is a status code, also an
unknown number for the model of a free atom, so more models can be added. An internal error would be
status 13 in C, but stop the module in WebAssembly, where a panic cannot be caught. If the status is
not 0 the results are incomplete.

<details><summary>Check yourself. Does one successful test prove convergence?</summary>

Repeat with smaller steps and a larger angular cutoff.

</details>

## Tests

```sh
cargo test -- --nocapture          # numbers against closed formulas and power series
cargo test --release --test free_atom -- --ignored   # all 194 atoms and ions, about 20 s
cargo test --release --test hartree_fock -- --ignored   # the same and 5 negative ions, about 30 s
tests/interfaces/check.sh          # C and WebAssembly equal to Rust, and the time
python3 tests/can_fail.py /tmp     # each test fails after a change of the program
python/check.sh python3            # the same bits from Python, and the tests of its interface
packaging/install.sh folder && packaging/check.sh folder   # the package for C, with CMake and pkg-config
```

A1 to A20 are the tests of the specification of part 1. There are no tables of NIST in this repository, only
single values in [free_atom.rs](../tests/free_atom.rs) with the citation. B1 to B12 are the tests of the
specification of Hartree-Fock, with published energies in [hartree_fock.rs](../tests/hartree_fock.rs). T1 to T25 are the tests of the
specification of part 2. Their densities are sums of exponential functions or Gaussians, so that all values
are known from closed formulas. T10 without the constant from middle
layers, which was removed.

**Comparison with another program for the same model**, which was written separately, with densities of
real relativistic atoms: ten crystals (Ni, Al, Cu, Ag, W, Mo, NaCl, MgO, Si, CsCl) and three slabs (Na,
K and O on Ni(100), five layers, constant of the bulk). The phases for l = 0 to 8 and 20 to 300 eV agree
within 0.0011 rad for the crystals and 0.0004 rad for the slabs, the constants within 0.0002 Hartree.
For ions with charges of 1 and 2 (NaCl, KBr, MgO, CsCl) the potentials agree within 0.001 Hartree beyond
0.5 Bohr, the constants only up to the different zero (up to 0.04 Hartree). The comparison was repeated
with commit f0cb7a4, with `max_error` 3e-3. The other program and its numbers are not in this
repository.

| Test | Largest difference (Hartree, or relative) |
| --- | --- |
| T1 to T3: free atoms, average over a sphere, Gaussians against a sum over waves | 5e-13, 1e-10 (8e-8 far away), 2e-13 |
| T4, T12, T18, T22: volumes, radii that differ, overlap, much empty space | 1e-15 to 4e-13 |
| T5, T6: crystals with one atom | 1e-12 |
| T7: other cell, order, origin, rotation, mirror image, larger cell | About 2e-14 across radius (Bohr), r times potential (Hartree Bohr) and scaled density (dimensionless) |
| T8, T21: default radii, two kinds of atoms, triclinic cell | 4e-10 |
| T9, T19, T24: ions in the crystal, in a slab, and in one plane | 5e-12 |
| T10, T20: slabs, and the shift for ions | 5e-7 (printed digits), 1e-15 |
| T11: exchange | 4e-9 |
| T16: overlap up to 15 % | 3e-10 |
| T25 and the way to part 3 with two independent potentials | 1.7e-8 rad |

`tests/reference/make_reference.py` makes the reference numbers of part 3 (NumPy, SciPy, mpmath).

## Common mistakes

Symptom | Cause | Remedy
--- | --- | ---
Wrong count | Radial weight included | Check the density integral
Wrong scale | Exterior zero mismatch | Subtract the constant once
Inconsistent levels | Different conventions | Match the speed of light

Next, [check the numerical estimates](checks.rst).
