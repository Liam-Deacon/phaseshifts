About the code
==============

The example source code provided in this package is intended to be
instructional in calculating phase shifts. While it is not recommended to
use the example code in production, the code
should be sufficient to explain the general use of the library.

If you aren't familiar with the phase shift calculation process, you can
read further information in the ``docs/`` folder:

+ :doc:`/how_it_works` - the steps with pictures and equations.
+ :ref:`phshift2007.rst <Van_Hove_Phase_Shift_Package_Guide_Overview>` -
  a brief description of the input files and of the programs of Barbieri and Van Hove. The library reads the cluster
  files too.
+ :ref:`phaseshifts API reference <api>` - a more detailed overview of the library
  functions and how to calculate phase shifts using the convenience functions in this package.
  This is not yet finished and so the reader is referred to the above document for the time being.

For those wanting a crash course of the Van Hove / Tong programs, I advise reading the
``phshift2007.txt`` document. It is in the archive which ``phaseshifts fetch-bvh`` gets.

.. tip:: There is also a nice diagram overview (ignoring the LEED parts) contained within the
         `AQuaLEED poster <https://jan.lachnitt.cz/files/Poster.pdf>`_
         available online.

The first calculation from CLEED files is on the page :doc:`/running`. The input files can also have the format of the
programs. The package has such files for some elements. These commands copy the examples into a new folder and calculate
the phase shifts for a slab of tungsten. If you made the folder ``examples`` before, go to the folder above it and leave
out the first command:

.. code-block:: bash

   python -c "import shutil, phaseshifts; shutil.copytree(phaseshifts.__path__[0] + '/examples', 'examples')"
   cd examples/input_files
   phsh -b cluster_W.i -s cluster_W_slab.i -f cleed

The results are the files ``A1.phs`` and ``A2.phs``, one for each kind of atom, in the format of the program CLEED.
The same in Python:

.. code-block:: python

   from phaseshifts.backends import get_backend

   backend = get_backend("core")  # or "bvh"
   files = backend.autogen_from_input("cluster_W.i", "cluster_W_slab.i", format="cleed", range=(20, 600, 5))
   print(files)

``phaseshifts.phsh.Wrapper`` is the calculation with the programs of Barbieri and Van Hove, as in version 1.

For your own surface, write one file for the bulk and one for the slab. The file ``cluster_Ni.i`` has comments for
each line. The positions of the atoms are in units of the lattice parameter *a* in the second line, not in fractions of
the cell. With ``-f none``, or in Python without ``format``, the files ``.phs`` have only the numbers, without the first
line which CLEED needs. All options are in :doc:`/scripts`.

.. tip:: A standalone command line utility **phsh.py** is provided as a way of
         automating the generation of phase shifts as part of a script. For more
         information use:

         .. code:: bash

            phsh.py --help

.. note:: The `phaseshifts.leed` module provides a conversion class for CLEED ``.inp`` and
          ``.bul`` files. This is included as part of the `phsh.py` module,
          however the file extension is important (needs ``.inp``, ``.pmin``, ``.bul``,
          or ``.bmin``) and error checking is limited. There are also plans to include a
          validator to check the files for mal-formatted input at some point in the
          future.
