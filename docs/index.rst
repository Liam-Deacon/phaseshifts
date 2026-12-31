.. phaseshifts documentation master file, created by
   sphinx-quickstart on Fri Oct 25 08:47:43 2013.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Welcome to phaseshifts's documentation!
=======================================

.. until-release

.. now

.. _not_out_yet:

.. important:: **Version 2.0 is not out yet.** ``pip install phaseshifts`` gives version 1.1.0, which calculates with the
   programs of Barbieri and Van Hove (``phaseshifts fetch-bvh``). ``pip install phaseshifts-core`` gives the new library
   2.0.0. There is no GitHub release ``v2.0.0``. For everything else of 2.0, which these pages describe, use a checkout of
   the repository.

.. /until-release
.. until-release
   This package calculates the phase shifts of atoms in crystals and at surfaces, for LEED and XPD. Two commands are enough,
   without a compiler::

     pip install "phaseshifts>=2.0"
     phsh -b model.bul -s model.inp -f cleed

.. now

This package calculates the phase shifts of atoms in crystals and at surfaces, for LEED and XPD. No compiler is needed.
From a checkout (:ref:`version 2.0 is not out yet <not_out_yet>`)::

  git clone https://github.com/Liam-Deacon/phaseshifts
  cd phaseshifts
  pip install -e .
  phsh -b model.bul -s model.inp -f cleed

.. /until-release

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - I want to
     - Go to
   * - calculate my first phase shifts
     - :doc:`running`
   * - know what is different from version 1, or repeat an old result
     - :ref:`from_version_1`
   * - know if I have to calculate again
     - :doc:`changelog`
   * - understand what is calculated
     - :doc:`how_it_works`, :doc:`new_library`
   * - use the programs of Barbieri and Van Hove, or EEASiSSS
     - :doc:`fetching_the_programs`, :doc:`eeasisss_package`
   * - choose between them
     - :doc:`choosing`
   * - try a calculation in the browser, or use the library from my own program
     - `The guide of the library <https://liam-deacon.github.io/phaseshifts/library/>`_

.. important:: **Version 2.0 gives other numbers than version 1**, because the library ``phaseshifts-core`` calculates and
   not the programs of A. Barbieri and M. A. Van Hove. ``phsh --backend bvh`` still uses these. Do not mix files from both.

   The versions 0.1.2-dev to 0.1.9 gave wrong phase shifts, see :doc:`changes_in_version_1`.

.. toctree::
   :maxdepth: 2
   :caption: Calculate phase shifts

   introduction
   installing_phaseshifts
   running
   new_library
   phase_origin
   density_sources
   choosing
   how_it_works
   input_files
   scripts
   modules

.. toctree::
   :maxdepth: 2
   :caption: The programs of other authors

   fetching_the_programs
   bvh_package
   phshift2007
   eeasisss_package
   notebooks
   porting_phshift2007_notes

.. toctree::
   :maxdepth: 2
   :caption: Changes and faults

   changelog
   changes_in_version_1
   corrected_faults
   browser_calculator

.. toctree::
   :maxdepth: 1
   :caption: About the package
   :glob:

   contributing
   code_of_conduct
   contact
   acknowledgements
   authors
   *

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
