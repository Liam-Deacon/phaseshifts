.. _notebooks:

*********
Notebooks
*********

Two notebooks explain the programs step by step, with pictures. They are for people who know LEED, but who do not know
these programs. Nothing is fetched or built if you only run all cells: then they show results which we calculated
before.

`Setting up and running the original Barbieri/Van Hove programs`_
    How to get the programs from the page of the authors, build them and run them by hand, for nickel and for oxygen
    on nickel. How to check the results. Four known faults of the original programs, and how to see if you have one. The
    last section does the same with this package and shows that its corrections remove them.

`Phase shifts with EEASiSSS`_
    The version of 2006 through ViPErLEED, and the version of 2021 through this package. How both differ from each
    other and from the programs of Barbieri and Van Hove.

.. _Setting up and running the original Barbieri/Van Hove programs:
   https://github.com/Liam-Deacon/phaseshifts/blob/master/notebooks/original_programs.ipynb
.. _Phase shifts with EEASiSSS:
   https://github.com/Liam-Deacon/phaseshifts/blob/master/notebooks/eeasisss_with_viperleed.ipynb

You need the whole folder ``notebooks``, not only one file::

    git clone https://github.com/Liam-Deacon/phaseshifts
    cd phaseshifts/notebooks
    pip install "phaseshifts>=1.0.1" notebook matplotlib
    jupyter notebook
