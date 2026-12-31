JavaScript and TypeScript
=========================

The same ES module calculates phases in Node and in a browser.
It loads the Rust solver as WebAssembly. To see it work without
installing anything, open :doc:`the calculator <try>`.

Install
-------

.. until-release
   Use Node 22.12 or later. The package is not in the registry of npm.
   It is a file of the release at GitHub, and npm installs it from there:

   .. code-block:: sh

      npm install https://github.com/Liam-Deacon/phaseshifts/releases/download/v2.0.0/phaseshifts-2.0.0.tgz

.. now

Use Node 22.12 or later. The package is not in the registry of npm. It will be a file of the release at GitHub, which
is `not out yet <https://github.com/Liam-Deacon/phaseshifts/blob/master/core/README.md#not-out-yet>`__. Today, build it from a checkout as below.

.. /until-release

Build and install locally
-------------------------

This needs also a C compiler, Clang and Rust with the
``wasm32-unknown-unknown`` target. Start in the folder ``core`` of the
`repository <https://github.com/Liam-Deacon/phaseshifts>`_.
The first install uses the locked development tools. The second installs
only the packaged library into a new example directory.

.. code-block:: sh

   cd npm
   npm install --ignore-scripts
   npm run build
   npm pack --ignore-scripts
   cd ..
   mkdir copper-example
   cd copper-example
   npm install --ignore-scripts ../npm/phaseshifts-2.0.0.tgz

The archive includes TypeScript declarations. Keep the JavaScript
and ``core.wasm`` from the same build.

To include :doc:`the calculator <try>` in a local guide, run
``sh docs/calculator.sh`` in the folder ``core`` before building the HTML.
Serve the result over HTTP. Without the compiled module the guide
shows a fixed copper plot. The worker and its files use the same origin
as the page. If you set a content security policy, allow
``'wasm-unsafe-eval'`` in ``script-src`` and ``'self'`` in ``worker-src``.

Copper in Node
--------------

Save :download:`copper.mjs <examples/copper.mjs>` in ``copper-example``.
Run ``node copper.mjs``. Call ``await init()`` once before the first
calculation in each process, page or worker.

.. literalinclude:: examples/copper.mjs
   :language: javascript

The :ref:`same copper crystal <copper-input>` gives these mean phases
in radians, from s through f.

.. code-block:: text

   1.41012 -0.68180 -0.09110 0.74147

Each energy occupies a row of ``table.lMax + 1`` consecutive entries.
For energy index ``i`` and angular index ``l``, read
``table.meanRad[i * (table.lMax + 1) + l]``. Both indices start at zero.

.. list-table::
   :header-rows: 1

   * - Input
     - Unit or reference
   * - ``lengthUnit``
     - ``"angstrom"`` or ``"bohr"`` for the cell, positions and radii
   * - ``energyUnit``
     - ``"ev"``, ``"rydberg"`` or ``"hartree"``
   * - ``solid.energiesHartree``
     - Vacuum energies in, Hartree above the constant out
   * - ``phases``
     - Positive energies above the constant, with their unit

Here 100 eV becomes 4.16086 Hartree. The potential already uses the
same zero. Subtracting the constant again changes the phases.

Use the same file in a page
---------------------------

Save :download:`index.html <examples/index.html>` beside ``copper.mjs``.
The import map tells the browser where to find the local package.
Its loader finds ``core.wasm`` beside the JavaScript.

.. literalinclude:: examples/index.html
   :language: html

In ``copper-example``, run ``python3 -m http.server 8000 --bind 127.0.0.1``
and open ``http://127.0.0.1:8000/``. Check the row against the Node output.
For a longer scan, use a module worker to keep the page responsive.
See the :download:`worker example <../npm/examples/browser/worker.ts>`.

Errors and warnings
-------------------

Read ``solid.warnings`` even on success. It maps warning numbers to messages.
The example writes them to the console. A deep constant can indicate a
wrong length unit.

Catch ``PhaseShiftError`` for a failed calculation. Its ``code`` is the
:doc:`C status <c>`. Inspect ``which`` for indices and ``value`` for
extra information. A bad option, unit or shape can also raise
``TypeError`` or ``RangeError``.

Next, :doc:`check convergence <checks>` or see the
:download:`package guide <../npm/README.md>` for bundlers and all options.
