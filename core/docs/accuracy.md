# What was measured?

The tests compare energies, potentials and angles with known values.
They also measure how much model choices matter.
None measures agreement with experimental diffraction intensities.

![At 100 eV, changing the copper atom to Hartree-Fock moves the d phase by 0.043 rad.](notebooks/figures/models.svg)

I want to | Go to
--- | ---
Check one result | [Repeat the calculation](method.rst)
Test physical assumptions | [Change the model](models.rst)
Read earlier measurements | [Detailed reference](details.md)

[Notebook 5](notebooks/5_can_I_trust_it.ipynb) compares both spin channels with stored
reference values. The {download}`reference script <../tests/reference/make_reference.py>`
uses closed formulas or power series at 40 digits of working precision.
[Notebook 2](notebooks/2_what_changes_the_result.ipynb) measures the effect of the atomic model,
sphere radius, neighbours and exchange. The results below come from the
[detailed reference](details.md).

## Earlier tests

| What was compared | Largest reported difference |
| --- | --- |
| [NIST](sources.rst#radial-equations-and-atomic-checks), default model, 29 atoms and ions from H to U | Total 8e-7 Hartree (Pt), level 1.1e-6 Hartree (W 1s) |
| [Visscher and Dyall](sources.rst#configuration-averages), Hartree-Fock, point nucleus, nine atoms from He to U | 5e-11 relative in total energy |
| T9, T19, T24, ionic potentials against analytic bulk, slab and plane models | 5e-12 Hartree |
| T7, changing cell, site order, origin and orientation | 3.4e-15 Hartree in the interstitial mean |

The atomic tests matched the reference speed of light.
T7 also compares radii in Bohr, radius times potential in Hartree Bohr
and a scaled density difference. The last divides the absolute density
difference by one plus the reference density in atomic units. The largest
of these three numbers was about 2e-14. They have different units.

The atomic comparisons use selected values. The NIST tables have
limited precision. The crystal tests use model densities with known
integrals. These comparisons check the calculation under its own
assumptions. See [the equations and sources](method.rst).

<details><summary>Check yourself. Is a change of 0.043 rad an integration error?</summary>

No. The two models use different fields.

</details>

## Where the estimates can fail

- In tests of 807 excited atoms at the default step, one level error
  was 118 times its estimate. The largest measured level error was
  1.1e-6 Hartree. The reference used a finer radial mesh.
- For random potentials sampled at 7 to 10 points, the interpolation
  estimate fell short in 1.8% of 4000 cases. The largest ratio of
  actual error to estimate was 25.
- In a model resonance 0.003 eV wide near 5.44 eV, a potential error
  estimate of 2e-6 Hartree accompanied a phase error of 0.0105 rad.
  A slight shift of a narrow feature matters at a fixed energy.

The model assumes spherical atoms and a point nucleus. It omits
magnetism and the rearrangement of charge in the solid. For a compound
with substantial bonding charge between atoms, test an independently
supplied [radial potential](tables.rst). See [Lindsay et al.](sources.rst#ions-and-surfaces), for the example of TiO₂(110).

<details><summary>Check yourself. Does a small potential error rule out a large phase error?</summary>

No. A small shift in a resonance can move a phase rapidly.

</details>

## Common mistakes

Symptom | Cause | Remedy
--- | --- | ---
Different atomic energies | Different speeds of light | Match the constants
Unstable phase | Narrow resonance | Refine both meshes

Next, [repeat the reference tests](notebooks/5_can_I_trust_it.ipynb).
