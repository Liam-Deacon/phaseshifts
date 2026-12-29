Which choices change the result?
================================

For a first calculation keep **α = 2/3**. This default gives the
local exchange potential of a uniform electron gas at the site's
density. Test α = 1 next, since it moves a copper phase by **0.226 rad**.

.. list-table::
   :header-rows: 1
   :class: choices

   * - Choice
     - Option
     - Largest change (rad)
     - Recommendation
   * - :ref:`Atom <atomic-models>`
     - ``relativistic``
     - Reference
     - Start here
   * - Local exchange without relativity
     - ``local``
     - 0.001338
     - Test the exchange correction
   * - No correlation
     - ``exchange_only``
     - 0.012143
     - Compare with ``local``
   * - :ref:`Orbital exchange <hf-pairs>`
     - ``hartree_fock``
     - 0.042937
     - Test the atomic density
   * - :ref:`Probe exchange <probe-model>`
     - ``exchange=1``
     - 0.225718
     - Compare with 2/3
   * - :ref:`Radius <radius-model>`
     - 95% of touching
     - 0.015960
     - Start with touching spheres
   * - :ref:`Exterior only <rel-model>`
     - ``relativistic_outside=False``
     - 0.000410
     - Keep the relativistic wave number
   * - Scattering throughout
     - ``speed_of_light=1e6``
     - 0.048094
     - Use only as a limiting test
   * - :ref:`Charge <ions-model>`
     - Neutral or ionic
     - Separate ZnO test
     - Start neutral

Each copper row compares one change with the :ref:`100 eV example <copper-input>`.
Take the largest absolute mean phase difference modulo π over `l = 0…12`.
These numbers measure sensitivity. They do not measure error against experiment.
``python docs/physics.py`` repeats the tests and times the atoms.

.. _atomic-models:

1. How should the atom share its electrons?
-------------------------------------------

.. figure:: notebooks/figures/models.svg
   :alt: Hartree-Fock gives the largest change, 0.0429 rad in d.

   Each row shows the first four waves at 100 eV on the same scale.

Choose a density model with ``free_atom(model=...)``.
Exchange accounts for identical electrons. Correlation describes
motion beyond their mean field and exchange.

For neutral copper, count each update of the outer field once.
The cost per update depends on the model.

.. list-table::
   :header-rows: 1

   * - Model
     - Field
     - Iterations
   * - ``relativistic``
     - Relativistic local exchange and correlation
     - 17
   * - ``local``
     - Nonrelativistic exchange with correlation
     - 18
   * - ``exchange_only``
     - Nonrelativistic local exchange alone
     - 19
   * - ``hartree_fock``
     - Orbital exchange without correlation
     - 23

The first three evaluate a uniform electron gas at each local density.
The last couples orbitals in pairs. In one local run the first option
took 0.17 s and the last 0.24 s. These are single timings on one
machine, excluding the crystal and scattering.

.. testcode::

   import phaseshifts_core as ps
   local = ps.free_atom(29)
   exact = ps.free_atom(29, model="hartree_fock")
   assert local.summary.electrons == exact.summary.electrons == 29

.. raw:: html

   <details><summary>Local density. What goes into the energy and what goes into the field?</summary>

Write `n` in electrons per Bohr³. The quantities `ε` are energies
per electron in Hartree. The energy density `u` is Hartree per Bohr³.
The electron feels the derivative `v` in Hartree.

.. math::
   :label: xc

   u_{xc}=n(\epsilon_x+\epsilon_c), \\
   v_{xc}=du_{xc}/dn.

Start with :eq:`exchange` below, called `v₀` here, with atomic
`α = 2/3` by default. In atomic units, dividing the Fermi momentum
by the speed of light gives the dimensionless ratio `b`.

.. math::
   :label: factor

   b=(3\pi^2 n)^{1/3}/c, \\
   \eta=\sqrt{1+b^2}, \\
   a=(b\eta-\mathrm{asinh} b)/b^2.

.. math::
   :label: relativistic-x

   \epsilon_x=\frac{3}{4} v_0(1-\frac{3}{2} a^2), \\
   v_x=v_0(1-\frac{3}{2} ba/\eta).

For `b < 0.02` the code uses
:math:`a=b(2/3-b^2/5+3b^4/28)` to avoid cancellation.
``local`` and ``exchange_only`` take the limit `b = 0`.
Only ``exchange_only`` drops the following correlation term among the
local models.

Use :math:`x=(3/(4\pi n))^{1/6}` and the unpolarised gas parameters
`B = 3.72744`, `D = 12.9352` and `t = −0.10498`.
Define :math:`X(z)=z^2+Bz+D` and :math:`q=\sqrt{4D-B^2}`.
All these numbers use atomic units.

.. math::
   :label: vwn-part

   L(z)=\ln\frac{(x-z)^2}{X(x)} \\
   {}+\frac{2(B+2z)}{q}\arctan\frac{q}{2x+B}

.. math::
   :label: vwn

   \epsilon_c=0.0310907\left[L(0)-\frac{Bt}{X(t)}L(t)\right], \\
   v_c=\epsilon_c-\frac{x}{6}\frac{d\epsilon_c}{dx}.

Below `n = 10⁻²⁵` the code sets both correlation terms to zero.
At `n = 1` the exchange pair (energy, potential) is
(−0.738308, −0.984243) and the correlation pair is
(−0.071593, −0.079938) Hartree.

For the actual copper density the integrated energies are −60.932968
and −2.563673 Hartree. Their sum and ``exchange_correlation_hartree``
both give −63.496642. The integrated `n v` is −83.177356 Hartree.
Subtract it and the Hartree repulsion (717.548365) from the band sum,
then add the exchange and correlation energy. This gives the library
total of −1650.910395 Hartree.

.. raw:: html

   </details>

See :ref:`Kohn and Sham, MacDonald and Vosko, Vosko et al. <ref-gas>`.
The relativistic factor applies to exchange only. A local gas can be
a poor model of the outer tail of a negative ion.

.. _hf-pairs:

How does Hartree-Fock count pairs?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A configuration lists shell populations. For fixed integer populations
average equally over ways to fill each shell's magnetic states.
Each occupied pair contributes direct repulsion `J` minus exchange `K`.
Self-interaction cancels. There is no correlation energy.

.. math::
   :label: pairs

   E_\mathrm{HF}=\sum_i\langle n_i\rangle h_i \\
   {}+\frac{1}{2}\sum_{i\ne j}\langle n_i n_j\rangle(J_{ij}-K_{ij}).

Here `i,j` label individual spin orbitals, `nᵢ` is zero or one,
and `h` is kinetic plus nuclear energy. All matrix elements are in
Hartree. The library groups the terms by relativistic level.

.. raw:: html

   <details><summary>Pair weights, occupations and the copper check</summary>

For a shell of capacity `g = 2(2l+1)` and population `N = m + f`,
`m` is the integer part and `0 ≤ f < 1`. The code mixes the two adjacent
integer populations. For distinct states in one shell,

.. math::
   :label: pair-weight

   \langle n_i\rangle=N/g, \\
   \langle n_i n_j\rangle=\frac{m(m-1+2f)}{g(g-1)}.

For different shells multiply the single probabilities. In Cu 3d,
`N = g = 10`. Both probabilities equal one. The two levels hold 4
and 6 electrons, as in ``exact.levels``. The lone 4s electron has no
partner in its own shell.

For a 1s shell with 1.5 electrons, half the configurations have a
pair. The helium test in ``physics.py`` gives `J = 1.101198` Hartree.
Half of that, 0.550599 Hartree, matches direct plus exchange energy.

The sum of occupied levels counts interactions twice.
For neutral copper, subtracting `720.752465 − 66.345718` from
`−999.055707` yields **−1653.462455 Hartree** to rounding.
``exact.summary.total_hartree`` gives −1653.462455.

Only one shell can have a fractional population. Only one shell per
`l` can be partly filled. A nearly full shell can converge too slowly.
A deficit below 1e-4 electrons counts as full for this check.
A deficit between 1e-4 and 0.1 can give error 46. Some open f shells
have several solutions. See :doc:`details`.

.. raw:: html

   </details>

See :ref:`Tupitsyn et al. and Mann <ref-hf>`.
The fractional mixture is the library's prescription.
Try moving one electron from 4s to 3d in nickel. Each tuple is
(principal index, orbital index, electrons).

.. testcode::

   shells = [(n, l, {(3, 2): 9, (4, 0): 1}.get((n, l), count))
             for n, l, count in ps.configuration(28)]
   assert ps.free_atom(28, shells=shells).summary.electrons == 28

.. raw:: html

   <details><summary>Check yourself. Does a lower atomic energy guarantee a better LEED fit?</summary>
   No. Compare calculated intensities with measurements at the same geometry.
   </details>

.. _probe-model:

2. Which exchange does the scattered electron feel?
---------------------------------------------------

.. figure:: notebooks/figures/exchange.svg
   :alt: The two copper d phases separate most near the low end of the energy scan.

   The density stays fixed. The incident electron sees a different
   potential, including a different reference energy.

The ``exchange`` argument of ``crystal`` scales a local attraction.
This is a separate choice even for a Hartree-Fock atom.
At density `n` the potential in Hartree is

.. math::
   :label: exchange

   V_x(n)=-\frac{3}{2}\alpha(3n/\pi)^{1/3}.

At the copper boundary the default gives −0.303468 Hartree.
Slater gives −0.455202. The usual range is 2/3 to 1.
The accepted range is 0 to 1.5. Both endpoints of the usual range
cost one local evaluation per density.

.. raw:: html

   <div class="lab" id="exchange-lab" hidden>
     <p>Change α at fixed density. This changes the exchange term alone.</p>
     <label for="alpha">Exchange factor at the copper boundary</label>
     <input id="alpha" type="range" min="0.6666666666666666" max="1" step="any">
     <output for="alpha" aria-live="polite"></output>
     <progress max="0.5" aria-label="Magnitude of exchange in Hartree"></progress>
     <button type="button">Restore default</button>
   </div>

These potentials use :eq:`exchange` at the fixed edge density.
At 100 eV the two full calculations give d phases of **−0.091095 and +0.134622 rad**.
See :ref:`Slater, Kohn and Sham <ref-gas>`.

What would an energy-dependent field change?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Unavailable here.** A moving electron disturbs the gas around it.
Its interaction with this response is the self-energy `Σ`.
In a local treatment one can replace the static exchange by a real
energy-dependent term, schematically

.. math::
   :label: signal

   V(r,E)=V_C(r)+\mathrm{Re}\Sigma(n(r),E)-C(E).

This would change both the radial field and the wave number between
spheres. It requires a gas model and a new evaluation for each energy.
A negative imaginary part would also remove elastic flux.
No timings or phase differences for this option were measured here.

:ref:`Hedin and Lundqvist <ref-signal>` distinguish the ground state
from excitations. Rundgren (2003) adjusted boundaries and potential
levels. The 2007 paper discusses matching and energy dependence.
Rundgren, Sernelius and Moritz (2021) distinguish a fixed carrier
field from the energy-dependent interaction, equations 8 and 9.

.. raw:: html

   <details><summary>Check yourself. Does α = 1 turn on a self-energy model?</summary>
   No. It rescales the same density function at every energy.
   </details>

.. _radius-model:

3. Where should the sphere end?
-------------------------------

For equal touching neighbours a distance `d` apart, split that distance
equally. In a face-centred cubic cell of edge `a`,

.. math::
   :label: touch

   R=d/2=a/(2\sqrt{2}) \\
   =6.83136/(2\sqrt{2}) \\
   =2.41525\ \mathrm{Bohr}.

``Site(radius=0)`` gives 2.41525 Bohr for copper.
Choosing 95% of that distance gives 2.29449 Bohr and changes s by
0.01596 rad, from 1.41012 to 1.39416. Rebuild the crystal once per radius.
A smaller sphere replaces some radial structure by a constant. The boundary can have
a step. See :doc:`cells` and :ref:`crystal models <ref-crystal>`.

.. raw:: html

   <details><summary>Check yourself. Can I just shorten the potential array?</summary>
   No. The interstitial average and hence the energy zero also change.
   </details>

.. _rel-model:

4. Which relativistic effect am I testing?
------------------------------------------

.. figure:: notebooks/figures/relativity.svg
   :alt: Changing only the exterior wave number has a much smaller effect than increasing c throughout scattering.

   Both tests use the same copper potential. The two rows use different
   scales so the small exterior change stays visible.

``relativistic_outside=False`` replaces only the exterior wave number
in method :eq:`wave` by :math:`\sqrt{2E}`. At 100 eV this gives 2.88474
instead of 2.88490 per Bohr. The largest phase change is 0.000410 rad.

Setting ``speed_of_light=1e6`` in ``phases`` approaches the
nonrelativistic limit throughout scattering. This changes s by
0.04809 rad. Both tests still integrate two components.
Neither changes the atom. The atomic option ``local`` changes only
its exchange formula. See :ref:`Feder and Moritz <ref-scattering>`.

.. raw:: html

   <details><summary>Check yourself. Does the exterior switch remove spin splitting?</summary>
   No. Both channels still propagate through the interior Dirac field.
   </details>

.. _ions-model:

5. Should oxygen start as an ion?
---------------------------------

.. figure:: notebooks/figures/ions.svg
   :alt: The oxide ion has more electron density in its outer shell than neutral oxygen.

   The neutral atom has eight electrons. The confined ion has ten.

Start with neutral atoms. If the crystal is ionic, try a second
neutral cell with opposite charges. In :doc:`notebooks/3_compounds_and_alloys`,
at 4 Hartree above each ZnO constant, the oxygen d phase changes
from 0.77792 to 0.66431 rad. The automatic radii change too.
Each choice needs another set of atoms and crystal potentials.

A free oxide ion can lose an electron (error 39). A positive Watson
shell of charge `q` in elementary charges and radius `a` in Bohr
adds an attractive potential to the **atom only**.

.. math::
   :label: watson

   V_W(r)=-q/\max(r,a), \\
   -2/2.28=-0.87719\ \mathrm{Hartree}.

Choose the magnitude to match the other ions' field at this site.
The integrated shell contribution is −8.5302 Hartree.
It is reported separately and excluded from the atomic total.
See :ref:`Watson and Nascimento et al. <ref-ions>`.

.. testcode::

   oxide = ps.free_atom(8, charge=-2, sphere_bohr=(2, 2.28))
   assert abs(oxide.summary.sphere_hartree + 8.5302) < 1e-4

.. _hf-limits:

Why Hartree-Fock stops at 5 Bohr
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The 20 crystals tested needed only about 2 to 4.3 Bohr.
Other structures can differ. At a surface the field may be weaker.
A wider sphere binds more weakly and can give several solutions.

In earlier tests O²⁻ with a +2 shell at 6 Bohr gave two sums of
squared radii, 41.9 and 68.6 Bohr². Both appeared to converge.
At allowed radii Hartree-Fock checks three starts, which costs time.
A failed or inconsistent start can give 42 or 45.

With unmatched charge even three starts can miss another solution.
Local models accept up to 50 Bohr. The multiple-solution search
did not cover them. See :doc:`details`.

.. raw:: html

   <details><summary>Check yourself. Is 2.28 Bohr also the scattering radius?</summary>
   No. Choose the scattering boundary from the crystal geometry.
   </details>

What none of these choices can do
---------------------------------

The crystal density is a fixed sum. There is no self-consistent charge
transfer, full direction-dependent crystal potential or magnetic order.
For a surface with substantial bonding charge, test an independent
:doc:`radial potential <tables>`. See :ref:`Lindsay et al. <ref-ions>`.

**Common mistakes**

.. list-table::
   :header-rows: 1

   * - Symptom
     - Possible cause
     - Remedy
   * - Unexpected shift
     - Radii also changed
     - Fix site radii and repeat
   * - Unbound oxide
     - No surrounding charge
     - Test neutral atoms first
   * - Two phase tables differ
     - Different energy zeros
     - Compare at a stated reference

Next, :doc:`measure the energy dependence <notebooks/2_what_changes_the_result>`.
