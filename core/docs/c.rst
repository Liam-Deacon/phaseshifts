C and WebAssembly
=================

To install the library and to use it with CMake or pkg-config, see
:doc:`use_from_c`. This page describes the functions.

Use :download:`the matching header <../include/phaseshifts.h>` with
the compiled library. Compare ``phaseshifts_interface()`` with
``PHASESHIFTS_INTERFACE`` at startup. C uses Bohr, Hartree and radians throughout.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Check a call
     - :download:`C test <../tests/interfaces/check.c>`
   * - Allocate buffers
     - :download:`WebAssembly test <../tests/interfaces/check.mjs>`

Recompile on a mismatch.

For functions returning a status, discard partial output on failure.
Read ``phaseshifts_message(status)``. On success check the crystal
warning bits one at a time with ``phaseshifts_warning``.

Version, status and phase shifts
--------------------------------

.. literalinclude:: ../include/phaseshifts.h
   :language: c
   :end-before: /* ------

Crystal and slab
----------------

.. literalinclude:: ../include/phaseshifts.h
   :language: c
   :start-at: /* One kind of free atom.
   :end-before: /* ------

Free atoms and WebAssembly memory
---------------------------------

.. literalinclude:: ../include/phaseshifts.h
   :language: c
   :start-at: /* Electrons in one shell

Next, :doc:`interpret warnings <checks>`.
