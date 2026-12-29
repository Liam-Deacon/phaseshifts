How phase shifts are calculated
===============================

An atom moves the crests of an electron wave by a fraction of a wavelength.
A **phase shift** measures that displacement as an angle, separately for each way
the wave can vary around the atom.
A low-energy electron diffraction (LEED) program uses these angles to work out
how waves scattered by many atoms reinforce or cancel one another.

.. raw:: html

   <link rel="stylesheet" href="_static/phase/reader.css">

.. raw:: html
   :file: _static/phase/wave.svg

.. only:: not html

   .. image:: _static/phase/wave.svg

**Aluminium at 100 eV.** The shaded region is the atomic sphere. Follow the
marked crest of the s wave, the part with no angular variation. As we turn on
the attractive potential, the crest moves **1.84 Bohr inwards**.
The phase reaches +4.99 rad.

The file gives the equivalent phase −1.29 rad. Pairing the same blue crest
with the preceding free crest makes it look **0.476 Bohr farther out**.
The two distances add up to one wavelength.

.. raw:: html

   <div id="phase-control" hidden>
     <label for="phase-offset">Slide from the file phase (left) to the phase reached by turning on the attraction (right).</label>
     <input id="phase-offset" type="range" min="0" max="200" value="200" step="1">
     <output id="wave-result" for="phase-offset"></output>
     <button type="button" class="btn">Restore aluminium</button>
     <p>Compare both ends and the middle. They give the same s cross section.
     Other positions show trial waves outside the sphere only.</p>
   </div>
   <script src="_static/phase/wave.js" defer></script>

.. list-table::
   :header-rows: 1

   * - I want to …
     - Go to
   * - Interpret a phase
     - :ref:`phase-meaning`
   * - Follow a calculation
     - :ref:`calculation-path`
   * - Understand the energy scale
     - :ref:`inner-energy`
   * - Compare methods
     - :ref:`method-choices`
   * - Read a CLEED file
     - :ref:`phase-file`

**Which programs.** The numbers on this page are from the programs of Barbieri and Van Hove (``phsh --backend bvh``), if
nothing else is said. The library of version 2.0 goes the same way, but its default atom and its default exchange are
other ones, see :doc:`new_library`.

**Conventions.** Distances are in Bohr (:math:`a_0`), energies in Hartree (Ha, twice a Rydberg)
unless marked eV. Potential energy is negative for attraction relative to the chosen zero.
We take outgoing waves proportional to :math:`e^{ikr-iEt}`. A negative imaginary potential
would damp them. The phases here are real, in radians. The wave number :math:`k` is in
:math:`a_0^{-1}` and our single-site :math:`t` matrix is dimensionless.

.. _phase-meaning:

What does the shift tell us?
----------------------------

How much of an incident electron beam would one atom scatter towards a detector?

Split the incident plane wave into **partial waves** of orbital angular momentum
:math:`\ell=0,1,2,\ldots` (s, p, d, …). In a spherical field each travels independently.
Far from the centre the reduced radial wave :math:`u_\ell`, the radial wave times
distance :math:`r`, has the form [Newton]_ [R21]_

.. math::
   :label: exterior-wave

   u_\ell(r)\ \sim\ A_\ell\sin(kr-\ell\pi/2+\delta_\ell).

The free wave has :math:`\delta_\ell=0`. For s this expression is exact everywhere
outside the sphere in the single-atom problem. We set the arbitrary amplitude
:math:`A_0=1` in the picture. The crest displacement is :math:`-\delta_0/k`.
With :math:`k=2.712` and :math:`\delta_0=2\pi-1.2915` it is −1.84 Bohr.
Inside the sphere the solid curve comes from the :ref:`radial Dirac equation <radial-scattering>`.

For each magnetic sublevel the diagonal entry is :math:`t_\ell`.
Add the outgoing amplitudes to get the scattering factor :math:`f` in Bohr.
The Legendre polynomial :math:`P_\ell` sets the angular pattern at angle :math:`\theta`
from the incident beam. There are :math:`2\ell+1` sublevels [Newton]_ [Moritz]_

.. math::
   :label: single-site

   \begin{aligned}
   t_\ell &= (e^{2i\delta_\ell}-1)/(2i)
            = e^{i\delta_\ell}\sin\delta_\ell,\\
   f(\theta)&=\frac{1}{k}\sum_\ell(2\ell+1)t_\ell P_\ell(\cos\theta).
   \end{aligned}

**A phase is defined only modulo** :math:`\pi`. Adding π leaves
:math:`e^{2i\delta_\ell}` unchanged, so the scattering is identical.

Some authors include :math:`1/k` in the partial amplitude [R21]_.
The differential cross section is the area per unit solid angle :math:`\Omega`.
Integrating over all directions gives the elastic cross section in :math:`a_0^2` [Newton]_

.. math::
   :label: elastic-area

   \frac{d\sigma}{d\Omega}=|f(\theta)|^2,\qquad
   \sigma=\frac{4\pi}{k^2}\sum_\ell(2\ell+1)\sin^2\delta_\ell.

In a crystal the outgoing wave from one site becomes an incoming wave at others,
including on return paths. LEED combines the site matrices with propagation between
sites and layers, then calculates beam intensities [Moritz]_. Adding atomic cross
sections would lose the interference.

.. raw:: html

   <details><summary>Check yourself. Does adding π reverse the scattering amplitude?</summary>
   The plotted sine changes sign. Both factors in the product for t change sign too,
   so t, f and the cross section stay the same. Compare the middle of the slider with either end.
   </details>

.. _calculation-path:

Four steps from the element to the file
----------------------------------------

Where do the two families of programs part company?

.. raw:: html
   :file: _static/phase/path.svg

.. only:: not html

   .. image:: _static/phase/path.svg

**Follow the links in the sketch.** The free atom supplies electrons. The crystal
model sets the potential they create. The scattering calculation then asks what a
new electron would do in that field.

Our example uses bulk face-centred cubic Al with a conventional cell side of 7.65 Bohr,
one atom per primitive cell and a sphere radius of 2.40 Bohr.
We follow the corrected Barbieri and Van Hove programs in **phaseshifts 1.0.1**
at 100 eV **above the potential between spheres**. The
:download:`plot script <_static/phase/make_curves.py>` repeats the calculations,
including the separate comparison with EEASiSSS 2021. It needs both installations.

.. raw:: html

   <details><summary>Check yourself. Can two Al sites share one file?</summary>
   Only if the model gives them the same potential. A surface atom can have fewer
   neighbours than an atom in the interior. Give unlike sites different names.
   </details>

.. _free-atom:

Where are the electrons in a free atom?
----------------------------------------

Which electrons can a passing electron encounter far from the nucleus?

.. figure:: _static/phase/density.svg
   :alt: Radial density of Al with peaks at 0.081, 0.450 and 2.11 Bohr.

   The small outer peak extends into the gap between atoms. The horizontal scale
   is logarithmic. Count electrons by integrating over radius, not over its logarithm.

Shirley's atomic program ``phsh0`` iterates the occupied orbitals and their field
until the levels settle. The radial density :math:`D` counts electrons per Bohr
and :math:`n` counts electrons per cubic Bohr [Mann]_ [R21]_

.. math::
   :label: radial-density

   D(r)=4\pi r^2 n(r),\qquad \int_0^\infty D(r)\,dr=Z.

Here :math:`Z=13` for neutral aluminium. The 1,000-point file ``at_Al.i`` gives
12.9998 electrons by quadrature. At 2.014 Bohr on the crystal mesh,
:math:`D=1.184` gives :math:`n=1.184/(4\pi\,2.014^2)\simeq0.0232`.
The package normalises the mesh to exactly 13 electrons.

**Hartree–Fock** (``Atorb.gen_input("Al", method="HF")``) makes exchange depend
on the occupied orbitals. Exchange arises because interchanging two electrons
reverses the sign of their joint wave function. In nonrelativistic notation the
equation for occupied spin orbital :math:`\phi_i` with energy :math:`\epsilon_i`
is [Fock]_ [Mann]_

.. math::
   :label: fock-atom

   \left[-\frac{\nabla^2}{2}-\frac Zr+
   \sum_{j\ {\rm occupied}}(J_j-K_j)\right]\phi_i=\epsilon_i\phi_i.

The direct term :math:`J_j` repels the electron. Exchange :math:`K_j` swaps the
orbitals in that interaction. For :math:`i=j` they cancel exactly.
The default relativistic atom uses relativistic radial functions with an approximate
exchange treatment. The equation shows the exchange principle.

.. raw:: html

   <details><summary>How do the two operators and the configuration average work?</summary>

With :math:`x` including position and spin, integration includes a spin sum.
The distance :math:`r_{12}` separates the two positions [Fock]_

.. math::
   :label: coulomb-exchange

   \begin{aligned}
   J_j\phi_i(x)&=\phi_i(x)\int\frac{|\phi_j(x')|^2}{r_{12}}\,dx',\\
   K_j\phi_i(x)&=\phi_j(x)\int\frac{\phi_j^*(x')\phi_i(x')}{r_{12}}\,dx'.
   \end{aligned}

A configuration average gives every arrangement of :math:`q` electrons among
:math:`N=4\ell+2` places in a shell equal weight. For integral :math:`q>0`,
the probability for two distinct places to be occupied, divided by the result
for independent occupations, is [Mann]_ (see also :ref:`open_shells`)

.. math::
   :label: shell-pair

   \frac{q(q-1)}{N(N-1)}\bigg/\left(\frac qN\right)^2
   =\frac{N(q-1)}{q(N-1)}.

In Al the single 3p electron occupies the two angular momentum groups with weights
:math:`2/6` and :math:`4/6`. The pair factor is :math:`6(1-1)/(1\times5)=0`.
No part of this electron repels another part. For a full 2p shell it is 1.
As a separate check, for hydrogen the two integrals cancel and the nonrelativistic
1s energy is −0.500 Ha, as calculated by ``phsh0``.

.. raw:: html

   </details>

**Local exchange** gives all orbitals the same potential at a given point.
In the local density approximation (LDA), take exchange and correlation from
a uniform electron gas at the density found there. With the electrostatic
field :math:`C` of the nucleus and all electrons, the nonrelativistic equation
and its unpolarised X-alpha exchange term are [Slater]_ [KS]_ [Schwarz]_

.. math::
   :label: local-exchange

   \begin{aligned}
   \left[-\frac{\nabla^2}{2}+C+V_x(n)+V_c(n)\right]\phi_i
      &=\epsilon_i\phi_i,\\
   V_x(n)&=-\frac{3\alpha}{2}\left(\frac{3n}{\pi}\right)^{1/3}.
   \end{aligned}

Slater uses :math:`\alpha=1`, Kohn–Sham exchange :math:`2/3`.
At :math:`n\simeq0.0232` these give about −0.42 and −0.28 Ha respectively.
Give ``method=-1.0`` or ``method=-2/3`` for exchange alone.
For both, the correlation potential :math:`V_c` is zero.
``method="LDA"`` uses Kohn–Sham exchange and includes local correlation [PZ]_. Relativistic local
calculations also correct the exchange [MV]_. EEASiSSS 2021 uses this package's
relativistic LDA densities on 4,000 points.

A local potential generally leaves some self-interaction. It can change the extent
of the outer shell. It has no exact orbital-by-orbital cancellation to repair with
the Hartree–Fock pair factor.

.. raw:: html

   <details><summary>Check yourself. Does the atomic exchange setting fix exchange in the crystal?</summary>
   No. It fixes the density supplied to the next step. The incident electron has its own exchange model.
   </details>

.. _crystal-potential:

What changes between two crystal sites?
-----------------------------------------

What does the electron see as it leaves one aluminium sphere and enters the next?

.. figure:: _static/phase/potential.svg
   :alt: Between Al neighbours the smooth potential becomes flat from 2.40 to 3.01 Bohr.

   A cut through the outer parts of two Al spheres. The dashed line reconstructs
   the crystal field from atomic tables. The solid line uses the calculated radial
   potential inside each sphere and zero in the gap. At the midpoint averaging
   raises the potential by 0.0594 Ha.

In the **Mattheiss** construction, add the free-atom densities and electrostatic
potentials of the lattice [Mattheiss]_ [Hosler]_. At position :math:`\mathbf x`,
let :math:`s_i` be the distance to nucleus :math:`i`. For a neutral atom the
potential energy :math:`C_i` includes the nucleus, enclosed electrons and outer
shells, with zero at infinity.

.. math::
   :label: lattice-sum

   \begin{aligned}
   C_i(s)&=\frac{-Z_i+\int_0^s D_i(r)\,dr}{s}
           +\int_s^\infty\frac{D_i(r)}{r}\,dr,\\
   n(\mathbf x)&=\sum_i n_i(s_i),\qquad C(\mathbf x)=\sum_i C_i(s_i).
   \end{aligned}

The **muffin-tin** approximation keeps a radial well at each site and just one
constant :math:`V_0` between spheres. This is the interstitial part of the
inner potential. In ``phsh1``, called by ``bvh.cavpot``,
average over directions at fixed radius before evaluating exchange inside the
sphere. In the gap take the spatial mean of the full local potential [Mattheiss]_.

.. math::
   :label: muffin-tin-field

   \begin{aligned}
   V_0&=\langle C+V_x(n)\rangle_{\rm gap},\\
   U(r)&=\langle C\rangle_r+V_x(\langle n\rangle_r)-V_0,\quad r<R.
   \end{aligned}

Outside radius :math:`R` the scattering potential :math:`U` is zero.
For Al, 30,885 of 64,000 sample points lie in the gap. The electrostatic and
exchange terms are about −0.276 and −0.307 Ha, giving a mean of −0.583 Ha. ``cavpot`` returns −1.167 Ry.
Use the same bulk zero for the slab. This reference alone does not determine the
experimental energy offset from vacuum.

.. raw:: html

   <details><summary>Check the potential at 2.014 Bohr</summary>

The central atom contributes −0.3746 Ha. Adding neighbours and averaging over
directions gives −0.4658 Ha and raises the density from 0.0232 to 0.0320.
For the incident electron we chose :math:`\alpha=0.72` in the cluster file.
Schwarz [Schwarz]_ tabulates exchange factors for free atoms.

Equation :eq:`local-exchange` gives −0.3377 Ha. Adding the electrostatic term
gives −0.8035 Ha. Subtract the gap mean to get
:math:`U\simeq-0.8035+0.5834`, or −0.2201 Ha.
The radial table for ``phsh2cav`` gives −0.4407 Ry, or about −0.2203 Ha.
The independent angular quadrature and the program use different meshes.

.. raw:: html

   </details>

**How large a sphere?** Neighbours in our crystal are :math:`d=7.65/\sqrt2=5.409`
Bohr apart. Our choice leaves :math:`d-2R=0.609` Bohr so the gap is easy to see.
Equal spheres touch at 2.705 Bohr. With Barbieri and Van Hove choose radii near
contact and avoid appreciable overlap. A step at the edge can itself reflect a wave.

EEASiSSS 2021 shifts free-atom wells to meet a common level at their edges.
Its overlap parameter :math:`S` allows :math:`R_i+R_j\le(1+S)d` [R21]_.
For Al, :math:`S=0.30` gives 3.516 Bohr. The package chooses the largest
allowed radii with equal boundary potentials, subject to limits. Overlap here
extends the single-site wells. It does not make a unique nonspherical potential
in their intersection.

.. raw:: html

   <details><summary>Check yourself. Is the bond midpoint the muffin-tin zero?</summary>
   No. The gap fills a volume. Its mean need not equal the value at any particular midpoint.
   </details>

.. _inner-energy:

Why does the inner potential depend on energy?
----------------------------------------------

Does a fast electron interact with its neighbours in the same way as a slow one?

.. figure:: _static/phase/inner.svg
   :alt: EEASiSSS 2021 inner potential in Al rises towards zero from 20 to 300 eV.

   EEASiSSS 2021, bulk Al. At 100 eV above the Fermi level the returned inner potential
   is −4.592 eV for touching spheres and −2.955 eV for 30% overlap. The change
   is 1.64 eV. Neither value is fitted to diffraction data.

A fixed :math:`\alpha` uses the same exchange field at every energy. The electron
still scatters differently as its wavelength changes. In an **electron gas**
model the moving electron also disturbs the electrons around it. The energy
change from exchange and correlated motion is the **self-energy** :math:`\Sigma`.

Hedin and Lundqvist distinguished the excited electron from electrons in the
ground state [HL]_. Rundgren used energy-dependent exchange and correlation
in a slab model [R03]_ and examined relativistic phase calculations [R07]_.
EEASiSSS 2021 uses Sernelius's electron-gas data [R21]_. The 2006 version via
ViPErLEED includes neighbour contributions and varies radii with energy.
Select the fixed radii of 2021 with
``--backend eeasisss --backend-mode native``. See :doc:`eeasisss_package` for the version comparison.

.. figure:: _static/phase/energies.svg
   :alt: The same electron is 100 eV above the Fermi level and 104.59 eV above the potential between spheres.

   Read upwards from the zero you choose. In EEASiSSS 2021, the input :math:`E`
   starts at the Fermi level. The kinetic energy :math:`T` starts at the
   potential between spheres. Both arrows end at the same electron energy.

The vacuum level is the energy of an electron at rest just outside the surface.
The work function is the energy from the Fermi level to vacuum. The sketch uses
touching Al spheres. **Compare phases at equal** :math:`T`, even when the
programs use different input energies.

.. raw:: html

   <details><summary>From the local density to the energy between spheres</summary>

For each radius define :math:`r_s` as the radius containing one electron in a
uniform gas of density :math:`n`. Its Fermi momentum is :math:`p_F`.
In Hartree units the kinetic energy of momentum :math:`p` is :math:`p^2/2`,
half its numerical value in the Rydberg units of [R21]_, equations 6 to 9.

.. math::
   :label: gas-energy

   \begin{aligned}
   r_s&=(3/(4\pi n))^{1/3},\quad p_F=(3\pi^2n)^{1/3},\\
   \frac{p^2}{2}+\Sigma(p/p_F,r_s)
     &=E+\frac{p_F^2}{2}+\Sigma(1,r_s).
   \end{aligned}

Here :math:`E` counts from the Fermi level. Momenta are in :math:`\hbar/a_0`.
EEASiSSS solves for the momentum using the tabulated self-energy.
At 1.995 Bohr in Al the LDA density is 0.02436, so :math:`r_s=2.140`.
At 100 eV, :math:`E=3.675` Ha. The two sides agree to rounding,
:math:`2.808^2/2-0.2186\simeq3.724` Ha and :math:`3.675+0.402-0.353=3.724` Ha.

The program smooths this self-energy along the radius, an extra step beyond
the published equations. Call the result :math:`W_i(r,E)`. The interstitial
exchange-correlation energy and the kinetic energy :math:`T` used to label
phases are [R21]_

.. math::
   :label: interstitial-energy

   V_{\rm XC,0}(E)=\frac{\sum_i N_i W_i(R_i,E)}{\sum_i N_i},
   \qquad T=E-V_{\rm XC,0}(E).

Here :math:`N_i` counts equivalent atoms. In Al there is only one type.
An independent evaluation with smoothing gives −4.59203 eV at contact,
compared with −4.59202 eV from ``result.inner_potential``.

.. raw:: html

   </details>

.. raw:: html

   <details><summary>How do I find the 100 eV row when the energy zero changes?</summary>

With touching spheres :math:`E=100` eV gives :math:`T=100-(-4.592)=104.592` eV
in ``result.atoms[0].energies``. The s phase there is −1.2474 rad.
Interpolate the continuous phases between :math:`T=99.694` and 104.592 eV.
At :math:`T=100` eV the result is −1.2105 rad.

See :doc:`eeasisss_package` for the distinction between the calculated potential
and the four-parameter fit.

.. raw:: html

   </details>

.. raw:: html

   <details><summary>Check yourself. Can I change just the energy column to reproduce EEASiSSS?</summary>
   No. The radial potential inside each sphere changes with energy too. That changes the scattering itself.
   </details>

.. _radial-scattering:

When does relativity affect scattering?
-----------------------------------------

How far apart are the results if only the scattering equation changes?

.. figure:: _static/phase/phases.svg
   :alt: The s phases nearly coincide for aluminium and separate by about 0.44 rad for gold at 100 eV.

   Each pair uses the same crystal model. Solid curves are ``phsh2rel``,
   dashed curves ``phsh2cav``. The s phases vary continuously through multiples
   of π. For gold, the stronger field near the nucleus makes relativity important
   even at a modest beam energy [Feder]_.

Use :math:`T` above the interstitial potential and :math:`U` relative to it.
Start with the regular solution at the nucleus. In the **Schrödinger** equation
the angular momentum adds a barrier that keeps higher partial waves away from
the centre [Newton]_

.. math::
   :label: radial-schrodinger

   u_\ell''=\left[\ell(\ell+1)/r^2-2(T-U)\right]u_\ell.

``phsh2cav`` uses Numerov integration. ``phsh2wil`` uses a predictor and
corrector for a first-order system. Both have fixed, different energy grids.
For s at :math:`T=100/27.21` Ha and :math:`U=-0.2203` Ha,
:math:`u''/u=-7.791` in inverse square Bohr.

The **Dirac** equation couples a large reduced component :math:`P` to a small
one :math:`Q`. Set :math:`c\simeq137.036` in Hartree atomic units,
:math:`\kappa=-(\ell+1)` for total angular momentum :math:`j=\ell+1/2` and
:math:`\kappa=\ell` for :math:`j=\ell-1/2`. Only the first exists for s.
Converting [R21]_, equations 10 and 11, to our units gives

.. math::
   :label: radial-dirac

   \begin{aligned}
   P'&=-\kappa P/r+[2c+(T-U)/c]Q,\\
   Q'&=\kappa Q/r-(T-U)P/c.
   \end{aligned}

**Matching.** At the radius compare the slope divided by the value of the radial
wave with that of an exterior wave. Set :math:`u=P` for Dirac. With spherical
Bessel functions :math:`j_\ell,y_\ell` evaluated at :math:`kR` and their
primes denoting argument derivatives, [R21]_, equations 13 to 15, give

.. math::
   :label: match-wave

   L=\frac{u'(R)}{u(R)}-\frac1R,\qquad
   \tan\delta=\frac{k j_\ell'-L j_\ell}{k y_\ell'-L y_\ell}.

``phsh2rel`` uses :math:`k=\sqrt{2T}` outside, like the Schrödinger solvers.
EEASiSSS 2021 retains :math:`k=\sqrt{2T+(T/c)^2}`. At a node multiply
through by :math:`u(R)` before dividing.

.. raw:: html

   <details><summary>Repeat the Al s-wave match with a calculator</summary>

``phsh2rel`` takes 13.6 eV per Ry. For 100 eV use :math:`T=100/27.2\simeq3.6765` Ha.
At 2.40 Bohr the potential table gives :math:`U=-0.0677` Ha.
Independent radial integration gives :math:`Q/P\simeq-0.006976`.
For :math:`\kappa=-1` the two radius terms in :math:`L` cancel.

The factor multiplying :math:`Q/P` is :math:`274.0744+3.7442/137.0372`,
or 274.102. Multiplying gives :math:`L\simeq-1.912` per Bohr.
With :math:`kR=6.508` the numerator and denominator in
:eq:`match-wave` are 0.4574 and −0.1312.

.. code-block:: python

   from math import atan, cos, pi, sin, sqrt
   k = sqrt(100 / 13.6)
   x, slope = k * 2.4, -1.91212193
   j, y = sin(x) / x, -cos(x) / x
   dj, dy = -y - j / x, j - y / x
   delta = atan((k*dj - slope*j) / (k*dy - slope*y))
   print(delta, 4*pi*(sin(delta)/k)**2)

The phase is −1.291533 rad, against −1.29153 from ``bvh.phsh_rel``.
The independent solver is in ``tests/bvh/solvers.py``.

.. raw:: html

   </details>

**Combining the two channels.** Rundgren and colleagues [R21]_ average
the *amplitudes* with weights :math:`\ell+1` and :math:`\ell`.
For a small splitting, expanding :eq:`single-site` to first order gives
the same result as using the weighted mean of the *phases*.
This is the approximation used by ``phsh2rel``. First shift the phases by
multiples of π until they are as close as possible.

.. math::
   :label: spin-phase

   \bar\delta_\ell=
   \frac{(\ell+1)\delta_{\ell+1/2}+\ell\delta_{\ell-1/2}}{2\ell+1}.

For Al p at 100 eV, weight −0.0747 rad twice and −0.0687 rad once.
The mean is −0.0727 rad, matching the program to four decimals.
This discards the spin information. Near a narrow resonance the phases
may separate sharply and the approximation can fail.

The package warns when the splitting exceeds π/4.
Inspect ``spin_up`` and ``spin_down`` and use a spin-dependent analysis if needed.

.. raw:: html

   <details><summary>Check yourself. Is the mean of +1.56 and −1.56 rad near zero?</summary>
   No. Add π to the second phase before weighting. Both now lie near π/2.
   </details>

.. _phase-file:

From phases to a CLEED file
----------------------------

How do you recognise the result in :download:`Al.phs <_static/phase/Al.phs>`?

``Conphas`` chooses a continuous branch for each column by removing jumps
larger than π/2 between successive energies. The first two numbers of the
header are 57 energies and highest :math:`\ell=8`. Here is the seventeenth pair
of lines, with spaces added for reading.

.. code-block:: text

   3.6751
   -1.2915 -0.0727 1.2444 0.5195 0.2235 0.0742 0.0184 0.0035 0.0005

The writer uses 27.21 eV per Ha, so :math:`100/27.21\simeq3.6751`.
The first two phases are the s and p results above, rounded to four decimals.
CLEED reads a separate file for each site type. Set ``-f cleed`` in :doc:`running`.

.. raw:: html

   <details><summary>Check yourself. Can a coarse energy grid hide a resonance?</summary>
   Yes. Even a continuous-looking curve can miss a rapid change between points.
   Repeat on a finer grid where the solver permits it.
   </details>

.. _method-choices:

Which choice changes the answer?
---------------------------------

**For aluminium, changing the potential model matters most.** EEASiSSS 2021
with the default 30% overlap changes the s phase by 0.209 rad. Switching
from Dirac to Schrödinger changes it by only 0.009 rad. For gold the
same change of equation gives 0.439 rad.

Here are our Al results at **100 eV between the spheres**, largest change first.
The reference is −1.2915 rad from a Hartree–Fock atom, :math:`\alpha=0.72`
and Dirac scattering. The EEASiSSS rows change the atom, the radius and the
exchange model together. These differences reflect the models and are expected.

.. list-table::
   :header-rows: 1
   :class: methods

   * - Model
     - Program and setting
     - s phase (rad)
     - Absolute change (rad)
     - Source
   * - Electron gas
     - EEASiSSS 2021, 30% overlap
     - −1.0823
     - 0.209
     - [R21]_
   * - Fixed exchange
     - ``phsh1``, ``alpha=1``
     - −1.1773
     - 0.114
     - [Schwarz]_
   * - Electron gas
     - EEASiSSS 2021, touching
     - −1.2105
     - 0.081
     - [R21]_
   * - Slater atom
     - ``phsh0``, ``x=-1``
     - −1.3367
     - 0.045
     - [Slater]_
   * - Schrödinger
     - Direct solution at 100 eV
     - −1.3007
     - 0.009
     - [Newton]_
   * - LDA atom
     - ``phsh0``, ``x=1``
     - −1.2867
     - 0.005
     - [KS]_
   * - Reference
     - ``phsh0``, ``x=0`` and ``phsh2rel``
     - −1.2915
     - 0
     - [Mann]_ [R21]_

**Where to set these values.** Write the atomic exchange value on the line
after ``x`` in ``atorb_Al.txt``. The last three lines of ``cluster.i`` give
``nform``, ``alpha`` and the sampling density, in that order.
Choose ``nform=2`` for ``phsh2rel``, ``0`` for ``phsh2cav`` or ``1`` for
``phsh2wil``. See :doc:`bvh_package` for both input files.

**Why solve directly?** The fixed grids can miss 100 eV. Linear interpolation
of the continuous ``phsh2cav`` phases gives a difference of 0.0083 rad for Al.
To isolate relativity we solved both equations at 100 eV on the same radial
potential with 13.6 eV per Ry, using ``tests/bvh/solvers.py``.
The Au cell side was 7.71 Bohr.

The two Schrödinger programs agree more closely. After interpolation,
``phsh2wil`` differs from ``phsh2cav`` by 0.0003 rad for Al and 0.0019 rad
for Au, comparing equivalent branches. The Au p spin splitting alone is
0.290 rad in ``phsh2rel``.

**What is missing?** None of these routes iterates the crystal charge to
self-consistency, retains the full directional potential of a bond or models
magnetic order. A converged free atom does not establish charge transfer in an
oxide. A spin-orbit splitting does not establish magnetism. See
:ref:`choosing_others` for alternatives.

.. raw:: html

   <details><summary>Check yourself. Does a smaller phase difference prove a better structure?</summary>
   No. Repeat the fit to measured intensities with each complete set and its own
   inner potential. Compare the fitted positions with their uncertainties.
   </details>

Common mistakes and next steps
-------------------------------

.. list-table::
   :header-rows: 1

   * - Symptom
     - Likely cause
     - Remedy
   * - Jump close to π
     - Different branches
     - Unwrap twice the phase, then halve it.
   * - Energy curves shifted sideways
     - Different zeros
     - Compare at equal kinetic energy between spheres.
   * - Wrong number of columns
     - Counting from one
     - Include s, column zero.
   * - Adjacent negative phases run together
     - Fixed-width numbers
     - Read signed fields, not just spaces.

Try the :doc:`notebooks`, then use :doc:`bvh_package` or :doc:`eeasisss_package`
for input settings. See :doc:`fetching_the_programs` for terms, acknowledgements
and the corrections used here.

Sources
-------

.. [Newton] R. G. Newton, `Scattering Theory of Waves and Particles
   <https://doi.org/10.1007/978-3-642-88128-2>`__, 2nd ed. (1982).
.. [Moritz] W. Moritz, `J. Phys. C 17, 353 (1984)
   <https://doi.org/10.1088/0022-3719/17/2/022>`__, multiple scattering between layers.
.. [Fock] V. Fock, `Z. Phys. 61, 126 (1930)
   <https://doi.org/10.1007/BF01340294>`__, orbital exchange.
.. [Mann] J. B. Mann, `Atomic Structure Calculations I, LA-3690 (1967)
   <https://doi.org/10.2172/4297173>`__, configuration averages.
.. [Slater] J. C. Slater, `Phys. Rev. 81, 385 (1951)
   <https://doi.org/10.1103/PhysRev.81.385>`__, local exchange.
.. [KS] W. Kohn and L. J. Sham, `Phys. Rev. 140, A1133 (1965)
   <https://doi.org/10.1103/PhysRev.140.A1133>`__, density-functional equations.
.. [Schwarz] K. Schwarz, `Phys. Rev. B 5, 2466 (1972)
   <https://doi.org/10.1103/PhysRevB.5.2466>`__, exchange parameter.
.. [PZ] J. P. Perdew and A. Zunger (1981), `Phys. Rev. B 23, 5048
   <https://doi.org/10.1103/PhysRevB.23.5048>`__, correlation and self-interaction.
.. [MV] A. H. MacDonald and S. H. Vosko, `J. Phys. C 12, 2977 (1979)
   <https://doi.org/10.1088/0022-3719/12/15/007>`__, relativistic density functionals.
.. [Mattheiss] L. F. Mattheiss, `Phys. Rev. 134, A970 (1964)
   <https://doi.org/10.1103/PhysRev.134.A970>`__, crystal potential from atoms.
.. [Hosler] W. Hösler, W. Moritz, E. Tamura and R. Feder, `Surf. Sci. 171, 55 (1986)
   <https://doi.org/10.1016/0039-6028(86)90561-3>`__, potential models in LEED.
.. [HL] L. Hedin and B. I. Lundqvist (1971), `J. Phys. C 4, 2064
   <https://doi.org/10.1088/0022-3719/4/14/022>`__, ground and excited states.
.. [R03] J. Rundgren, `Phys. Rev. B 68, 125405 (2003)
   <https://doi.org/10.1103/PhysRevB.68.125405>`__, slab potentials.
.. [R07] J. Rundgren, `Phys. Rev. B 76, 195441 (2007)
   <https://doi.org/10.1103/PhysRevB.76.195441>`__, amplitude and phase.
.. [R21] J. Rundgren, B. E. Sernelius and W. Moritz, `J. Phys. Commun. 5, 105012 (2021)
   <https://doi.org/10.1088/2399-6528/ac2c31>`__, overlapping spheres, electron self-energy and matching.
.. [Feder] R. Feder and W. Moritz, `Surf. Sci. 77, 505 (1978)
   <https://doi.org/10.1016/0039-6028(78)90136-X>`__, relativistic scattering from Au(111).
