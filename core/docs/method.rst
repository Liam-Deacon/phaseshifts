From a copper atom to a scattered wave
======================================

An electron leaving a copper site at 100 eV in vacuum has an s phase of
**1.41012 rad** in our model. On this choice of phase, a crest lies 0.489 Bohr
closer to the nucleus than the corresponding free crest.
Each angular component of the wave has its own offset.

.. raw:: html
   :file: notebooks/figures/wave.svg

.. raw:: html

   <div class="lab" id="phase-lab" hidden>
     <p>Change only the exterior phase. Restore copper to match the interior wave.</p>
     <label for="turn">Trial s phase in radians</label>
     <input id="turn" type="range" min="-1.57" max="1.57" step="any">
     <output for="turn" aria-live="polite"></output>
     <button type="button">Restore copper</button>
   </div>

Both waves have unit amplitude outside the sphere. The dashed wave is free.
The solid wave starts at the sphere edge with the phase from ``phases``.
Scattering fixes the phase only up to multiples of π. The corresponding
displacement is defined modulo π/k, or **1.089 Bohr** here.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Repeat the calculation
     - :ref:`copper-input`
   * - Build a density or potential
     - :ref:`atomic-step` or :ref:`crystal-step`
   * - Read the phase table
     - :ref:`matching` and :ref:`spin-step`
   * - Predict angular scattering
     - :ref:`angle-step`

.. _copper-input:

One energy, one set of units
----------------------------

The measured input in a LEED experiment is a beam energy in vacuum.
Here **100 eV** and the cube edge **3.615 Å** are example inputs.
We assume neutral copper on a face-centred cubic lattice.

.. testcode::

   import numpy as np
   import phaseshifts_core as ps
   atom = ps.free_atom(29)
   cell = 3.615/2 * np.array([[0,1,1], [1,0,1], [1,1,0]])
   cu = ps.crystal([atom.atom()], cell, [ps.Site([0,0,0], 0)], length_unit="angstrom")
   E = cu.energies_hartree([100], energy_unit="ev")
   p = ps.phases(cu.potential(0), E, 12, energy_unit="hartree")
   np.testing.assert_allclose(p.mean_rad[0,:4], [1.41012, -.68180, -.09110, .74147], atol=5e-6)

.. list-table::
   :header-rows: 1

   * - Quantity
     - Convention
   * - Distance `r`, density `n`
     - Bohr, electrons per Bohr³. One Bohr is 0.529177210544 Å.
   * - Energy, potential
     - Hartree (27.211386245981 eV). Attraction is negative. Omit rest energy.
   * - Speed of light `c`
     - 137.035999177 in atomic units.
   * - Outgoing wave
     - :math:`e^{ikr}` with time factor :math:`e^{-iEt}`. Angles in radians.
   * - Single-site matrix `t`
     - Dimensionless. Multiply by :math:`1/k` for a length.
   * - Absorption
     - A negative imaginary potential would attenuate the wave. This potential is real.

See :ref:`CODATA and conventions <ref-units>`. Every numerical check below
is in :download:`physics.py`. Run ``python docs/physics.py`` from the source
root with the extension installed. :download:`figures.py` redraws the plots.

.. raw:: html

   <details><summary>Check yourself. Is 100 the number to pass to phases in Hartree?</summary>
   No. Convert to Hartree and subtract the constant once. The result is 4.16086.
   </details>

.. _atomic-step:

1. Where are the 29 electrons?
------------------------------

About **10 electrons** lie within 0.35 Bohr of the nucleus.
About **28** lie within the scattering radius of 2.41525 Bohr.
These counts integrate the free atom alone, before adding neighbours.

.. figure:: notebooks/figures/atom.svg
   :alt: Narrow inner peaks and a broad outer shell. Two copper density models nearly coincide.

   Height counts electrons per unit radius. Area counts electrons.
   The outer tail continues beyond the picture.

Each occupied state has a large radial component `P` and a small one `Q`.
Both include the factor `r`. A bound state decays far from the nucleus.
Each contributes one electron when normalised. Summing with populations
:math:`w_a` gives the spherical density.

.. math::
   :label: norm

   \int_0^\infty (P_a^2+Q_a^2)\,dr=1, \\
   4\pi r^2 n(r)=\sum_a w_a(P_a^2+Q_a^2).

The area up to 0.35 Bohr is 10.36 electrons. At the sphere edge it
is 27.91. Integrating `4πr²n` over the whole table gives **29.00000000**.
``atom.summary.electrons`` gives 29. This check catches a radial
distribution accidentally supplied as a volume density.

The default repeats the density calculation until the field reproduces
itself. For nuclear charge `Z` = 29 and positive electron repulsion
:math:`V_H`, the local bound-state potential is

.. math::
   :label: atom-field

   V=-Z/r+V_H+v_x+v_c, \\
   V_H=4\pi\left[\frac{1}{r}\int_0^r n(s)s^2\,ds\right. \\
   \left.{}+\int_r^\infty n(s)s\,ds\right].

Exchange `x` accounts for swapping identical electrons.
Correlation `c` accounts for further changes in their joint motion.
For copper the integral of `n V_H/2` over volume gives 717.548365
Hartree, as does ``atom.summary.coulomb_hartree``. The half counts
each pair once. The :ref:`gas formulas <atomic-models>` give both contributions.
A single spherical field cannot resolve directional bonds.

.. raw:: html

   <details><summary>Bound and free states use the same two radial equations</summary>

Let `ε` be the level energy for a bound electron or the positive energy
`E` for scattering. A prime means a derivative with respect to `r`.
For orbital index `l`, the total angular momentum index `j` selects
:math:`\kappa=-l-1` for `j = l + ½` or :math:`\kappa=l` for `j = l − ½`.
The second choice requires `l` greater than zero.

.. math::
   :label: dirac-p

   rP'=-\kappa P+r(\epsilon+2c^2-V)Q/c

.. math::
   :label: dirac-q

   rQ'=\kappa Q-r(\epsilon-V)P/c

Here `P` and `Q` have units Bohr⁻½ for bound states. Scattering needs
only their ratio. At a point nucleus both start as :math:`r^\gamma`
with :math:`\gamma=\sqrt{\kappa^2-(Z/c)^2}`.

For a check, remove 28 electrons and use Hartree-Fock. There are no
electron pairs left. Substituting :math:`P\propto r^\gamma e^{-Zr}`
and :math:`Q/P=-Z/[c(1+\gamma)]` gives the exact 1s level.

.. math::
   :label: bound

   \epsilon_{1s}=-Z^2/(1+\gamma) \\
   =-425.316427\ \mathrm{Hartree}.

``free_atom(29, 28, shells=[(1,0,1)], model="hartree_fock")`` gives
the same value to six decimals. This ion is only a check.
For neutral copper the default band sum (levels times occupations) is
−953.042745 Hartree.

.. raw:: html

   </details>

See :ref:`Strange and Kotochigova et al. <ref-atom>` and
:ref:`Rundgren et al. <ref-signal>`, equations 10 to 12.
We use Hartree where the latter use Rydbergs. For exact exchange the
field also acts on *other* orbitals. See :ref:`hf-pairs`.

.. raw:: html

   <details><summary>Check yourself. Does the highest peak contain the most electrons?</summary>
   Compare areas, including each peak's width. A narrow peak can contain fewer electrons.
   </details>

.. _crystal-step:

2. Where does the energy zero come from?
----------------------------------------

What changes when neighbours surround this atom?

.. figure:: notebooks/figures/crystal.svg
   :alt: On a line between two Cu nuclei the solid potential flattens between the two sphere boundaries.

   A cut along a cube edge, away from the singular nuclei. Dashes show
   the sum of electrostatic fields plus exchange at the summed density.
   The solid curve uses spherical averages and a constant in the gap.

The crystal keeps the free densities fixed. Site `a` is at
:math:`\mathbf R_a`. Each lattice translation :math:`\mathbf T`
adds another copy. The densities can overlap even when the scattering
spheres just touch.

.. math::
   :label: overlap

   n(\mathbf r)=\sum_{a,\mathbf T} n_a(|\mathbf r-\mathbf R_a-\mathbf T|).

At each radius the program averages density and electrostatic potential
:math:`V_C` over direction. The subscript here stands for Coulomb. Bars denote these averages.

It applies the local exchange
to the averaged density. `C` is the average of the total potential between
spheres by default.

.. math::
   :label: muffin

   V_\mathrm{in}={\overline V{}}_C+V_x(\overline n)-C, \\
   V_\mathrm{out}=0,\quad E=E_\mathrm{vac}-C.

**Copper at the sphere edge**

.. list-table::
   :header-rows: 1

   * - Operation
     - By calculation
     - Library result
   * - Average :eq:`overlap` at 2.41525 Bohr
     - 0.02926624
     - 0.02926625 Bohr⁻³
   * - From models :eq:`exchange` with α = 2/3
     - −0.303468
     - −0.303468 Hartree from the curve difference
   * - −0.223998 − 0.303468 + 0.485928
     - −0.041538
     - −0.041538 Hartree
   * - 100 / 27.21138625 + 0.485928
     - 4.160860
     - 4.160860 Hartree

The sign matters. A negative constant increases the kinetic energy.
For a convention that adds the real inner potential, use `−C`.
``cu.potential(0)`` already contains the subtraction.
For ions the long-range field needs a periodic sum and a consistent zero.

See :ref:`Mattheiss, Zwierzycki and Andersen, Tornberg <ref-crystal>`.
The first curve is a line sample for explanation. The library returns
only spherical tables and the constant.

.. raw:: html

   <details><summary>Check yourself. Why is the last sample not zero?</summary>
   The constant is a volume average. It need not equal the potential just inside a sphere.
   </details>

.. _matching:

3. How far does the wave move?
------------------------------

.. figure:: notebooks/figures/inside.svg
   :alt: The copper s wave has four interior zeros. The free wave has two.

   The curves start at the nucleus and end at the same radius R as
   the first picture. The square-root scale spreads out the first two nodes.
   Both waves have unit amplitude outside.
   The copper curve comes from a separate integration of the library potential.

A **node** is a zero of the radial wave. Count the crossings between
the nucleus and R, excluding the origin. Copper has four and the free
wave has two. Each extra crossing adds π to the accumulated phase.

Outside the sphere, where the shifted
potential vanishes, the two independent spherical waves are the Bessel
functions :math:`j_l` and :math:`y_l`. Their argument is dimensionless.
The wave number `k` is in inverse Bohr.

.. math::
   :label: wave

   k=\sqrt{2E+E^2/c^2}, \\
   P\propto r[j_l(kr)\cos\delta \\
   {}-y_l(kr)\sin\delta].

For `l = 0` this is proportional to :math:`\sin(kr+\delta)`.
The free wave has `δ = 0`. For copper, `k = 2.884899` and
`δ/k = 1.410117 / 2.884899 = 0.488793` Bohr.
On this branch a positive shift moves the crest towards smaller radius.

Count both extra nodes and the phase is **2π + 1.410117 = 7.693302 rad**.
The table drops the two extra half turns. Adding any multiple of π
leaves the scattering factor unchanged. Even an attractive potential
can give negative entries, such as the p and d phases here.

.. raw:: html

   <details><summary>How the two components fix the phase at R</summary>

Inside, the library integrates :eq:`dirac-p` and :eq:`dirac-q` by
series on successive intervals. At `R` match `P` and `Q`.
Use the **outside** derivative `D` because the potential can jump.
Set :math:`J=rj_l(kr)` and :math:`Y=ry_l(kr)`. Evaluate all terms at `R`.

.. math::
   :label: match

   D=-\kappa P/R+(E+2c^2)Q/c, \\
   \tan\delta=\frac{DJ-PJ'}{DY-PY'}.

For copper s, an independent integration gives `Q/P = −0.00759114` and
`D/P = −1.666714` per Bohr. Take the angle of the point
`(D/P, k)` and subtract `kR = 6.967754`. Reduce modulo π.
This gives **1.410117 rad**, as does ``p.mean_rad[0,0]``.

.. raw:: html

   </details>

See :ref:`Salvat et al. <ref-atom>` for interval series and
:ref:`Rundgren et al. <ref-signal>`, equations 13 to 15, for the
exterior solution. With a step, substituting the interior slope directly
would differ from the component match used here.

.. raw:: html

   <details><summary>Check yourself. Is a jump of π a new resonance?</summary>
   The same wave up to overall sign gives the same scattering. Refine the grid before unwrapping.
   </details>

.. _spin-step:

4. Can one angle represent both channels?
-----------------------------------------

Spin and orbital motion can split a partial wave. See what happens when
the angles separate.

.. figure:: notebooks/figures/spin.svg
   :alt: Two unit arrows in the complex plane have a weighted mean inside the unit circle.

   The deliberately strong splitting in :doc:`notebooks/5_can_I_trust_it`
   makes the effect visible. At 0.42 Hartree its two f phases are 0.35037
   and 1.34279 rad. The mean arrow has length 0.55960.

Each unit arrow turns by **twice** its phase. Its coordinates are the
real and imaginary parts of `S`. Weight the two channels by their numbers
of magnetic states. Only the upper channel exists for s.

.. math::
   :label: spin

   S_\pm=e^{2i\delta_\pm}, \\
   \overline S=\frac{(l+1)S_++lS_-}{2l+1}, \\
   \overline\delta=\frac{1}{2}\arg\overline S,\quad h=|\overline S|.

For copper d, `l = 2`. Use weights 3 and 2 with −0.093985 and −0.086761
rad. The mean arrow ends at (0.983425, −0.181180).
The result is **−0.091095 rad** with coherence `h = 0.999975`, matching
``mean_rad`` and ``coherence``. The branch is nearest the upper phase.

When `h` is well below one, a real angle loses information.
Keep both channels. The weights come from the paragraph after
equation 15 in :ref:`Rundgren et al. (2021) <ref-signal>`.
Averaging the amplitudes gives the same weights for the arrows,
since the amplitude is linear in `S − 1`.

:ref:`Feder and Moritz <ref-scattering>` use a different convention in
equation 2. Their arithmetic mean :math:`(\delta_+ + \delta_-)/2`
gives −0.090373 rad for these d phases. The library averages complex
arrows and reports both the angle and the length.

.. raw:: html

   <details><summary>Check yourself. Does h measure numerical accuracy?</summary>
   No. Even exact phases can give a short mean arrow if they differ.
   </details>

.. _angle-step:

5. Where does the electron go?
------------------------------

What can we calculate from these tables before adding another atom?

.. figure:: notebooks/figures/angle.svg
   :alt: The scattering from one copper sphere peaks near zero degrees.

   One copper site at 100 eV, through l = 12. These are derived
   single-site values. A LEED spot also depends on the surrounding atoms.

The **t matrix** maps incident partial waves to scattered waves.
For a spherical scatterer it is diagonal in the angular channels.
We use `i² = −1` and the dimensionless diagonal element

.. math::
   :label: t-matrix

   t_\pm=(S_\pm-1)/(2i)=e^{i\delta_\pm}\sin\delta_\pm.

For the upper copper d wave this gives `−0.093432 + 0.008807i`.
The lower gives `−0.086326 + 0.007509i`.
The following amplitudes are lengths in Bohr. `F` preserves spin and
`G` reverses it in the chosen basis.

.. raw:: html

   <details><summary>Sum over angles and check the area two ways</summary>

Let `θ` be the angle from the incoming beam, :math:`x=\cos\theta`,
and :math:`P_l` a Legendre polynomial. The prime here differentiates
with respect to `x`. Each `t` refers to the current `l`.

.. math::
   :label: angular-f

   F=\frac{1}{k}\sum_l[(l+1)t_++lt_-]P_l(x)

.. math::
   :label: angular-g

   G=\frac{1}{k}\sum_{l\ge1}(t_+-t_-)\sqrt{1-x^2}\,P_l'(x)

For an unpolarised beam, the differential cross section is area per
unit solid angle `Ω`. At 90° we get `F = 0.38578 + 0.40287i` and
`G = −0.00243 + 0.01123i`, hence **0.31127 Bohr² per steradian**.

.. math::
   :label: area

   \frac{d\sigma}{d\Omega}=|F|^2+|G|^2, \\
   \sigma=\frac{4\pi}{k^2}\sum_l[(l+1)|t_+|^2 \\
   {}+l|t_-|^2].

Angular integration gives **9.12831 Bohr²**. The optical
theorem check gives the same result using the forward amplitude.

.. math::
   :label: optical

   \sigma=\frac{4\pi}{k}\mathrm{Im}F(0) \\
   =4\pi(2.095612)/2.884899.

The equality uses elastic scattering only. The sums stop at 12 in
this example. Test a higher cutoff for your observables.

**Two mistakes give different clues.** Leave out the spin-flip amplitude
`G` and the angular integral falls to 9.12715 Bohr². The forward check
still gives 9.12831 Bohr².

Drop the lower channel everywhere and **both** answers become 6.03606 Bohr².
The optical theorem cannot detect that omission. Check both terms and
their weights in :eq:`area`.

.. raw:: html

   </details>

:ref:`Bertulani et al. <ref-scattering>` give the general spin-half
algebra in equations 26 to 31. We use their positive derivative for
`G` and call their partial amplitude times `k` our `t`.
See also :ref:`Liu et al. <ref-scattering>`, equations 12 and 13, for
electron scattering. With :math:`P_l^1=-\sqrt{1-x^2}\,P_l'` the
reversed channel difference in their spin-flip term gives our `G`.
An overall sign change of `G` leaves the unpolarised area unchanged.

A LEED calculation propagates outgoing waves to neighbouring sites,
expands them as incident waves there and applies each site's matrix
again. It combines the amplitudes for each beam before squaring.
See :ref:`Pendry <ref-scattering>`. Neither propagation nor these
derived cross sections are library outputs.

.. raw:: html

   <details><summary>Check yourself. Can I feed the cross section to a diffraction calculation?</summary>
   Squaring discarded the phase. Supply the site phases and their energy reference instead.
   </details>

Common mistakes
---------------

.. list-table::
   :header-rows: 1

   * - Symptom
     - Cause
     - Remedy
   * - Wrong electron count
     - Radial weight applied twice
     - Integrate :eq:`norm`
   * - Shifted energy scale
     - Constant removed twice
     - Use ``energies_hartree`` once
   * - Both areas too small
     - Missing spin channel
     - Check weights `l + 1` and `l` in :eq:`area`
   * - Areas disagree
     - Missing `G`
     - Restore the spin-flip term and compare with :eq:`optical`

Next, :doc:`change one assumption <models>` or :doc:`inspect numerical errors <accuracy>`.
