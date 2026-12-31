.. _notebooks:

*********
Notebooks
*********

These notebooks are about the programs of other authors, not about the library of version 2.0. `The guide of the library
<https://liam-deacon.github.io/phaseshifts/library/>`_ has six lessons for it. Here, start with the aluminium
tutorial, then try either program in more detail.
All three notebooks can show recorded results. Running all cells with the default
settings never downloads or builds the programs.

`From aluminium to a CLEED phase file <https://github.com/Liam-Deacon/phaseshifts/blob/master/tutorial.ipynb>`_
    Follow one electron at 100 eV through the example in :doc:`how_it_works`.
    On Binder you get the recorded file. Locally you can make it again with the installed programs.

.. image:: https://mybinder.org/badge_logo.svg
   :alt: Run the aluminium tutorial on Binder
   :target: https://mybinder.org/v2/gh/Liam-Deacon/phaseshifts/HEAD?labpath=tutorial.ipynb

`Setting up and running the original Barbieri/Van Hove programs`_
    How to get the programs from the page of the authors, build them and run them by hand, for nickel and for oxygen
    on nickel. How to check the results. Four known faults of the original programs, and how to see if you have one. The
    last section does the same with this package and shows that its corrections remove them.

.. image:: https://mybinder.org/badge_logo.svg
   :alt: Run the original programs notebook on Binder
   :target: https://mybinder.org/v2/gh/Liam-Deacon/phaseshifts/HEAD?labpath=notebooks%2Foriginal_programs.ipynb

`Phase shifts with EEASiSSS`_
    The version of 2006 through ViPErLEED, and the version of 2021 through this package. How both differ from each
    other and from the programs of Barbieri and Van Hove.

.. image:: https://mybinder.org/badge_logo.svg
   :alt: Run the EEASiSSS notebook on Binder
   :target: https://mybinder.org/v2/gh/Liam-Deacon/phaseshifts/HEAD?labpath=notebooks%2Feeasisss_with_viperleed.ipynb

.. _Setting up and running the original Barbieri/Van Hove programs:
   https://github.com/Liam-Deacon/phaseshifts/blob/master/notebooks/original_programs.ipynb
.. _Phase shifts with EEASiSSS:
   https://github.com/Liam-Deacon/phaseshifts/blob/master/notebooks/eeasisss_with_viperleed.ipynb

.. until-release
   For local use keep the pictures in ``docs`` and the data in ``notebooks`` beside the tutorial.
   In a virtual environment run::

       git clone https://github.com/Liam-Deacon/phaseshifts
       cd phaseshifts
       pip install "phaseshifts>=2.0" notebook matplotlib
       jupyter notebook

.. now

For local use keep the pictures in ``docs`` and the data in ``notebooks`` beside the tutorial.
In a virtual environment run (:ref:`version 2.0 is not out yet <not_out_yet>`)::

    git clone https://github.com/Liam-Deacon/phaseshifts
    cd phaseshifts
    pip install -e . notebook matplotlib
    jupyter notebook

.. /until-release
