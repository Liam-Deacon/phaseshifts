Rust reference
==============

Open the `Rust API reference <phaseshifts_core/index.html>`_ built
from this version of the core. The crate page includes a complete
copper calculation. Rust inputs use Bohr and Hartree.

.. figure:: notebooks/figures/1.svg
   :alt: One copper site gives four example phases at each energy.

   One copper site gives four example phases at each energy.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Check the units
     - :ref:`Copper example <copper-input>`
   * - Understand the calculation
     - :doc:`Equations <method>`

To use the library in your program, run

.. code-block:: sh

   cargo add phaseshifts-core --git https://github.com/Liam-Deacon/phaseshifts --tag v2.0.0

It is not at crates.io. The release at GitHub also has the crate as a file.

To build this reference separately, run in the folder ``core`` of the repository

.. code-block:: sh

   RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps

Open ``target/doc/phaseshifts_core/index.html``. For a separate audit
of public items without a comment, add ``-D missing_docs`` to the
flags. The crate enables ``warn(missing_docs)``, so the strict build also checks public documentation.

Next, :doc:`run the checks <project>`.
