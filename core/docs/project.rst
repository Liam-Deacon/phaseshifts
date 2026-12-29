Citation, licence and development
=================================

Report the version and the choices behind each phase table.
Cite the publications for those choices. Include the inputs so others
can repeat the calculation.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Cite a formula
     - :doc:`Sources <sources>`
   * - Check the numerical tests
     - :doc:`Detailed reference <details>`

Cite the calculation
--------------------

Cite Liam Deacon, *phaseshifts-core*, version |release|.
Download the :download:`citation file <../CITATION.cff>`.
Include the commit if you did not use a release. Report the atomic model,
shells and charges, Watson sphere, structure, scattering radii, exchange,
energy zero, sampled energies and highest partial wave. Cite the relevant
publications in :doc:`sources` too.

Versions
--------

Version 2.0 is the first one of this library. It combines free atoms,
crystal and slab potentials and
scattering. It has Rust, C, WebAssembly and Python interfaces.
The :doc:`JavaScript and TypeScript package <javascript>` loads WebAssembly.
The library has the number of the Python package ``phaseshifts``, which
calculated with other programs in version 1. Both have one
`changelog <https://github.com/Liam-Deacon/phaseshifts/blob/master/CHANGELOG.md>`_.
If you used version 1 from your own Python programs, see
`the new names <https://github.com/Liam-Deacon/phaseshifts/blob/master/core/CHANGELOG.md>`_.

Contribute
----------

For an unexpected result, give a small input, units, exact version,
warnings, observed result and expected result with its source.
Remove private data. For a numerical change, include a regression
test against a formula or a published value. Keep the derivation and
citations in ``PROVENANCE.md``. Work from publications and this
version alone. Do not consult the source or implementation notes
of other scattering or atomic programs.

Build the guide
---------------

Use CPython 3.11 and Rust 1.85 or newer for the documentation environment.
Run in the folder ``core`` of the repository. Start with an empty wheel directory.
The wheel and Rust API must come from the same checkout.

.. code-block:: sh

   python3.11 -m venv target/venv
   . target/venv/bin/activate
   python -m pip install -r docs/requirements.txt
   python/build.sh target/wheels
   python -m pip install --no-deps target/wheels/*.whl
   sh docs/check.sh
   python -m sphinx -W -E -b html docs target/html
   python -m sphinx -W -E -b linkcheck docs target/links

Open ``target/html/index.html``. The check script runs Rust documentation,
spelling, equation checks and Python examples. Sphinx imports the extension, checks
the docstrings and executes the notebooks on the HTML build.
Run ``python docs/figures.py`` to redraw the calculated figures.
Rebuild the wheel after any change to Python documentation in Rust.
See the :doc:`detailed reference <details>` for the numerical
test commands.

Licence
-------

.. literalinclude:: ../LICENSE
   :language: text

Next, return to :doc:`index`.
