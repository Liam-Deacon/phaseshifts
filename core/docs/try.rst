Try it here
===========

A :term:`phase shift` is the angle by which scattering moves an electron
wave relative to a free wave. The number **l** labels a :term:`partial wave`:
0 for s, 1 for p and 2 for d. The :ref:`exchange factor <probe-model>`
sets the strength of an attraction felt by the scattered electron.

.. only:: not solver

   This guide was built without the WebAssembly module. The fixed graph shows copper.

.. only:: solver

   .. raw:: html

      <p id="loading">The calculator script has not loaded. The fixed graph shows copper.</p>
      <noscript>JavaScript is off in this browser.</noscript>

.. raw:: html

   <div id="fixed">
   <svg viewBox="0 0 460 212" role="img" aria-label="Copper d phase at 100 eV inside the crystal is −0.08368 rad">
     <text x="12" y="23">Cu · d phase (rad)</text>
     <path d="M75 42V161H430 M75 101H430 M75 42H430" fill="none" stroke="currentColor" opacity=".3"/>
     <text x="8" y="48">−0.08</text><text x="8" y="107">−0.16</text><text x="8" y="167">−0.24</text>
     <polyline points="75,140 88,118 100,92 113,68 126,51 138,43 151,40 164,41 176,45 189,49 202,53 214,58 227,63 240,68 253,73 265,79 278,85 291,92 303,98 316,105 329,111 341,118 354,124 367,130 379,136 392,142 405,147 417,153 430,158"/>
     <text x="65" y="183">20</text><text x="412" y="183">300</text>
     <text x="124" y="202">Energy in the crystal (eV)</text>
   </svg>
   </div>
   <div id="calc" hidden>
   <form autocomplete="off" novalidate>
     <p>Copper runs first. Choose a crystal to calculate again.
     After typing a number, press Enter or leave the field.
     Energy is measured inside the crystal.</p>
     <div class="fields">
       <label>Crystal<select id="crystal"></select></label>
       <label hidden>Site<select id="site"></select></label>
       <label>Wave, l<select id="wave"></select></label>
       <label>Show<select id="view"><option>Phase</option><option disabled>What did I change?</option></select></label>
     </div>
     <div class="fields" id="own" hidden>
       <label>Element<select id="element"></select></label>
       <label>Cell<select id="cell"><option>fcc</option><option>bcc</option><option>hcp</option></select></label>
       <label>Edge a (Å)<input id="edge" type="number" min="1.5" max="12" step="any" value="3.615" required></label>
     </div>
     <details>
       <summary>More settings</summary>
       <div class="fields">
         <label>Atom model<select id="model">
           <option value="relativistic">Relativistic</option><option value="local">Local</option>
           <option value="exchange_only">Exchange only</option><option value="hartree_fock">Hartree-Fock</option>
         </select></label>
         <label>Exchange factor<input id="exchange" value="2/3"></label>
         <label>Radius (Å, 0 for auto)<span id="automatic"></span><input id="radius" type="number" min="0" step="any" value="0" required></label>
         <label>Highest l<input id="highest" type="number" min="0" max="12" value="3" required></label>
         <label>From (eV)<input id="low" type="number" min="1" max="1999" value="20" required></label>
         <label>To (eV)<input id="high" type="number" min="1" max="2000" value="300" required></label>
         <label>Step (eV)<input id="step" type="number" min="1" max="2000" value="5" required></label>
         <button type="button" id="restart">Start again</button>
       </div>
     </details>
   </form>
   <div id="feedback">
     <div role="status" tabindex="-1" id="progress"></div>
     <button id="stop" hidden>Stop</button>
     <button id="retry" hidden>Try again</button>
   </div>
   <div id="answer" hidden>
     <div id="before"></div>
     <div id="readout"></div>
     <svg id="plot" role="img"></svg>
     <div id="axis">Energy in the crystal (eV)</div>
     <div id="facts"></div>
     <details><summary>Table of values</summary>
       <div tabindex="0" role="region" aria-label="Phase table"><table>
         <thead><tr><th>Energy in the crystal (eV)</th><th id="phase"></th></tr></thead>
         <tbody id="numbers"></tbody>
       </table></div>
     </details>
     <div class="fields">
       <a id="csv" download="phases.csv">CSV table</a>
       <a id="python" download="phases.py">Python script</a>
       <button type="button" id="inputs">Download inputs</button>
       <button type="button" id="receipt" disabled>Download receipt</button>
     </div>
     <p>Save the inputs to repeat the calculation. The receipt names the library version of this page
     and has the checksums of the inputs, table and script.</p>
     <p id="receipt-error" role="status"></p>
   </div>
   </div>

What to try
-----------

Read the **d wave** (l = 2) at **100 eV inside the crystal**.
Use **Start again** under **More settings** before each trial.
Copper starts at −0.08368 rad. Change one setting. After typing
a number, press Enter or leave the field. Then choose
**What did I change?** to see the difference.

1. Raise the exchange factor to **1**. The phase rises by **0.23663 rad**.
   Only the scattered electron sees this change.
2. Reduce the radius to **1.2 Å**. The phase falls by **0.01394 rad**.
   A smaller sphere replaces the outer part of the radial potential
   with a constant. Try 1.3 Å too. The copper spheres would overlap.
3. Choose **Hartree-Fock** for the atom. The phase falls by **0.04429 rad**.
   This time you changed the density.
4. Switch to **Ni**. The phase falls by **0.01781 rad**.
   Both the element and the spacing changed.

Reading the graph
-----------------

The energy counts from the constant between the spheres. The
:doc:`worked example <method>` counts from vacuum. Its 100 eV
corresponds to 113.22 eV here for copper. The graph follows the
:ref:`mean of the two spin channels <spin-step>` continuously.
Adding π gives the same scattering. For each wave we add one multiple
of π to the whole difference curve to make the mean distance between
the two curves as small as possible. This avoids false jumps.
The two grids need at least two energies in common to draw a difference.

All atoms are neutral. A radius you enter applies to every site.
The calculator starts manual radii at 0.265 Å, just over 0.5 Bohr.
This keeps the boundary outside the inner region excluded
from the :doc:`main error estimate <checks>`.
The ideal hcp cell has c/a = √(8/3). See :doc:`cells` and :doc:`models`.

Your browser calculates locally. The CSV table and Python script cover all
waves in this view. Only the files you download keep your settings and
results. The guide can remember your colour theme. After you stop a run,
the browser may need the network to reload the calculator.

The two JSON files describe the run. In the inputs, each site lists its position,
the element index starting at zero and the radius (zero for automatic).
For a difference, the inputs include both calculations. The receipt records
the energies shown, the wave, the time and the build commit when available.
Its SHA-256 checksums cover the loaded WebAssembly file and the three downloads
that go with the receipt.

Where the cube edges come from
------------------------------

These example inputs use the :download:`cell data for notebook 6
<../notebooks/original_programs/crystals.json>` (the value **a** in Bohr).
NaCl uses twice the half edge of 5.329 Bohr in
:download:`the library test <../tests/free_atom.rs>`. Multiply by
0.529177210544 to get angstroms.

* Al, 7.6534 Bohr (4.050 Å)
* Ni, 6.6594 Bohr (3.524 Å)
* Cu, 6.8314 Bohr (3.615 Å)
* W, 5.9810 Bohr (3.165 Å)
* Pt, 7.4153 Bohr (3.924 Å)
* MgO, 7.9595 Bohr (4.212 Å)
* NaCl, 10.6580 Bohr (5.640 Å)
