.. _phshift2007:

***************************
The archive ``phshift2007``
***************************

``phshift2007.zip`` is the official archive with the phase shift programs of A. Barbieri and M. A. Van Hove. It is on
their page `LEEDPACK <https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>`_. The versions of this package
before 1.0 had the guide from the archive on this page. Now please read it in the archive. It is the file
``phshift2007.txt``. Our own short description of the programs and their files is in :doc:`bvh_package`.

This command gets the archive, corrects and compiles the programs, and installs them for this package::

  phaseshifts fetch-bvh

This puts the texts and the compiled programs into a folder of your choice, to use them without this package::

  python -m phaseshifts.phshift2007 --output-dirpath programs

With ``--action download`` it only gets the archive.

The programs are called ``phsh0`` (density of an atom), ``phsh1`` (potential), ``phsh2cav``, ``phsh2wil`` and
``phsh2rel`` (phase shifts). They read and write files with fixed names in the current folder. The fourth step,
``phsh3``, is not compiled, because :py:mod:`phaseshifts.conphas` does it.

.. warning:: The programs in this folder have only the corrections which are made in the Fortran files: ``sign``,
   ``spin-mean``, ``neighbour-integral``, ``neighbour-shells``, ``open-shells``, ``old-tail`` and ``moving-nodes``. They
   do not have ``density``, ``cell``, ``muffin-tin-zero``, ``madelung``, ``sphere-radius``, ``radius-on-mesh``,
   ``long-tables`` and ``mixing``, because the functions of :py:mod:`phaseshifts.bvh` make these before and after they
   start a program. The programs alone also do not check their input, and ``phsh0`` has no limit if an atom does not
   settle. So their results can be different from those of this package, for example by 0.05 rad for a surface.
   See :doc:`fetching_the_programs` for the size of each fault.

Please do not give them or the archive to others. The authors ask
that everybody gets them from their page.
