# Sources of this program

Written on 27 December 2026 by Claude (Anthropic, model claude-opus-5-6) in Claude Code for Liam
Deacon. Nothing about the physics or the method was searched in the internet. The only downloads
were the packages in the table and the titles of two papers from the DOI register (marked below). For the
free atoms three pages of tables of NIST and the abstract of one paper were read, see there.

The orders, specifications, reviews and other working notes which are named here are not in this repository.

## Not used

The programs of Barbieri and Van Hove, and everything made from them (libphsh, phsh, phaseshifts,
CLEED, EEASiSSS), were not opened, read or searched, neither here nor in the internet. No Fortran
file was opened. A language model has seen public code in its training, which cannot be excluded or
checked by the agent. The recurrences and the error limit of this program were derived from the
equations in the first table row of the literature. Three other agents compared commit 6517afc with the
old source and found no copied code. The person or session which wrote the orders for this program
had read and corrected the older programs before. The first order contained the rule for the mean
of the two spins and a warning at pi/4, both from these own corrections. The warning
and this mean are gone. That `down` is given at the value nearest to `up` has stayed.

## Files of this project which were read

Phases (part 3 of the README, written first):

| File | Used for |
| --- | --- |
| `rust-rev/fix.md`, the order for the corrections after two reviews | The list of faults, the definition of `mean` and `coherence`, and the idea to compare with a spline through every second point. The reviewers had read the older programs. This file has no code of them, and their reports were not opened |
| `protocols/rust-v2.md` | The plan |
| `protocols/phase-shifts-four-way/dirac.py` | Made the first reference numbers for screened Coulomb potentials, on the usual mesh of the older programs. Both are gone. The reference is now an own power series and the mesh an own choice (from 1e-5 Bohr, steps of 0.02). With the old speed of light the new numbers agree with the old ones to 2e-9 rad (12 values compared) |

Potential (part 2 of the README), all in the folder `phaseshifts-v2-spec`, versions up to commit 05733e9:

| File | Used for |
| --- | --- |
| `step2.md` | The specification: formulas (1) to (16), limits, messages and the numbers of the tests |
| `check_step2.py` and its output | How the test numbers were made. No code was taken over |
| `SOURCES.md` | The list of literature and what its author had read |
| `review-1.md` | Faults of the first version of the specification, and more tests |

After the first version of the potential, from the folder of the session which leads this work:

| File | Used for |
| --- | --- |
| `review-step2-1.md` | Review of this program by another model: examples, and the rule for equal layers with one larger distance |
| `corrections-1.md`, `corrections-2.md` | Decisions about both reviews, examples of the second one, and the result of the comparison with another program for the same model |
| `second-look.md`, `corrections-3.md` | Another review by the model of the first one, and the decisions about it: a slab of ions must contain a complete repeat of its bulk, two estimates of the error. Its examples are now tests |
| `look3/astra.out`, `corrections-4.md` | Third look of this reviewer, and the last decisions: the next plane after the repeat, the radii in the middle, any order of the atoms, the usual cube as bulk |
| Scripts of this reviewer (`look2/astra-work`, `look3/evidence`) | The exact input of the examples. They call this program and an own calculation. No code was taken over |

Free atoms (part 1 of the README, written last), all from one folder of the session which leads this work:

| File | Used for |
| --- | --- |
| `brief.md` | The order |
| `step3.md` | The specification: formulas (1) to (16), configurations, tests A1 to A20, and what its author had read |
| `review-a.md`, `review-b.md` | Reviews of the specification, with their own solvers. Only the texts were read |
| `decisions.md`, and two messages of the leading session | The 19 decisions about both reviews, what to say about TiO2(110), and that the model is one enumeration because exact exchange is planned |
| `review-astra.md`, `review-sonnet.md`, and another `decisions.md` | Two reviews of this part of the program and the decisions about them. Their examples are now tests. The scripts and results of the reviewers were not opened |

For the comparison an own solver in Python was written from `step3.md`, before the one in Rust. The numbers of
the tests come from both, they agree. The solver is not in this repository. The author of the
specification tells in it that search results showed him a few sentences about other programs, and a paper
about the program dftatom, which he read as a publication. The programs themselves were not opened, neither by
him nor here.

The comparison with another program was made by that session. The other program, its results and the second review were not
opened here.

The author of the specification says in `SOURCES.md` which programs were not used for it. This was not
checked here. Different from the specification, and derived for this program:

- Below r = 0.05 d (not 0.01 Bohr) the average over a sphere is a Gauss sum with 8 points.
- The integral between the spheres divides pyramids until the change is small, instead of a fixed
  number of points.
- The shift of the constant for a slab of ions is the difference of two potentials in the middle of the
  slab: the one of the charges of the slab, and the one of its bulk, for which the mean is 0. For whole
  repeats this is equation (16), the second moment of the charges. It is also right for relaxed
  surfaces, and for ions on a metal.
- The constant from the middle layers of a slab (S2 in the specification) was made and taken out again.
- The effect of rounded tables and of missing electrons, and where a table with noise ends.
- Limits for the rest of the neighbours, for the density below the first radius and after the last
  one, and the warning for atoms of an impossible size.

Free atoms, different from the specification or not in it:

- The levels use the power series and the spline of part 3, from r = 0 on.
- The mesh is moved so that the radius of a Watson sphere is a mesh point. The energy of the sphere is the
  one of its charge in the potential of the electrons, so no integral goes over the kink.
- No tail of Latter: the start has the right charge far away already.
- The rules for the search of a level, the longer mesh for large shells, and the tests of the result.

Hartree-Fock was added on 28 December 2026 by the same author model, from `step3b.md` of the same folder: the
specification with the equations (1) to (14), the tests B1 to B12, and what its author had read. It was
reviewed twice before. Its program in Python was only used to compare numbers (`own/tables`, and which excited atoms
end in another orbital), the one in Rust was written from the text. Different from it:

- The reference values of n(0.1 Bohr) were read again from the tables with 8 points. In the text they come from a
  straight line between two points of the mesh, which is up to 1.5e-4 wrong.
- After the last iteration the potentials are replaced by their means over the electrons. Then the energies and the
  virial theorem are the same formulas as for the local density.
- For the density outside of the last radius the local models keep their own estimate. All their results have the same
  bits as before (238 atoms and ions, 1716 calculations with a fraction of an electron). With an unusual order of the
  shells in the input the last digits can be different from before, because the order has no influence any more.
- A turning point at the end of the mesh asks for a longer mesh.
- A shell which is full except for less than 1e-4 electrons has no rotation with a full one.
- An ion in a sphere is calculated from three starts, because a wide sphere can have several solutions.

The last two points, the limit for the speed of light and the check of the shells before they are divided over j come from a
review of this part by gpt-6.3-astra (`revhf/astra.out`, `revhf/look2/astra.out`) and the decisions about it
(`revhf/decisions.md`). The value for
beryllium with 1e-7 electrons less in the tests is from this review, whose author calculated it in another way. Its
programs were read, no code was taken over.

## Python interface

Written on 27 December 2026 by the same model in another session, from the order of the owner for this
interface, the rules of independence above, and this repository at commit eef554d. Nothing else of this project
was opened, and no other program for phase shifts or LEED. The model atoms in the tests are own ones, or the
ones of [tests/models](tests/models/mod.rs). It was corrected on the
same day after reviews by two other models (gpt-6.3-astra and Claude Sonnet). Read in the internet, all on that day:

| Page | Used for |
| --- | --- |
| https://pyo3.rs/v0.30.1: guide, chapters features, building, signatures, exceptions, parallelism, migration, questions | The bindings |
| https://www.maturin.rs: project layout, configuration, changelog | The wheel |
| https://docs.rs/numpy/0.30.0 | Decision against the crate `numpy` |
| https://physics.nist.gov/cuu/Constants | Bohr radius, Hartree and Rydberg energy, CODATA 2022 |
| `Makefile.envs` in https://github.com/pyodide/pyodide, the list of releases in https://github.com/emscripten-core/emsdk | What a version for Pyodide would need, there is none |

The functions for free atoms were added on 28 December 2026 by the author of that part, from this interface alone.

## Packages

| Package | Licence | Use |
| --- | --- | --- |
| libm 0.2.16 (Rust port of musl) | MIT | sin, cos, atan, exp, log, cbrt, erf, erfc. The only dependency of the library |
| PyO3 0.30.1 and the packages which it needs (libc, once_cell, and for the build heck, proc-macro2, quote, syn, target-lexicon, unicode-ident) | MIT or Apache-2.0 (unicode-ident also Unicode-3.0, target-lexicon Apache-2.0 with LLVM exception) | Only the Python interface |
| maturin 1.17.1 | MIT or Apache-2.0 | Builds the wheel |
| mypy | MIT | Compares the type stub with the module |
| NumPy 2.4.3, SciPy 1.17.1, mpmath 1.3.0 | BSD | Only for the reference numbers. The files without screening are the same bit for bit with NumPy 2.5.5, SciPy 1.18.1, mpmath 1.4.1 |

## Literature

From the knowledge of the author model, no book or paper was opened while writing. Title, volume
and pages of the papers with (*) were checked in the DOI register. The others should be checked
before they are cited in a publication.

| What | Where |
| --- | --- |
| Radial Dirac equations, kappa, series at the origin with gamma = sqrt(kappa² - (Z/c)²), Dirac-Coulomb waves with the function 1F1 | M. E. Rose, Relativistic Electron Theory, Wiley, New York 1961 |
| The same equations, phases from the values at the radius | P. Strange, Relativistic Quantum Mechanics, Cambridge University Press 1998 |
| Power series for the radial equation with a cubic spline for r V(r) | F. Salvat, J. M. Fernández-Varea, W. Williamson Jr., Accurate numerical solution of the radial Schrödinger and Dirac wave equations, Computer Physics Communications 90 (1995) 151-168, https://doi.org/10.1016/0010-4655(95)00039-I (*) |
| Phases and the weighted mean over the spins in LEED | J. B. Pendry, Low Energy Electron Diffraction, Academic Press, London 1974 |
| Spherical Bessel functions: definition, j_0, j_1, y_0, y_1, recurrence, cross product | NIST Digital Library of Mathematical Functions, chapter 10, sections 10.47 to 10.51, https://dlmf.nist.gov/10 |
| Downward recurrence for j_l (J. C. P. Miller) | DLMF section 3.6 |
| Cubic splines, "not a knot", end conditions from a cubic through the first four points | C. de Boor, A Practical Guide to Splines, Springer, New York 1978 |
| Error of an interpolation from the comparison with half of the points | General method (Richardson 1911, Runge), here with splines and without a factor for the order. Tested with random potentials, not proved |
| Weighted sum of exp(2i phase) over both spins (scattering without spin flip) | J. B. Pendry, as above |
| Speed of light in atomic units, 1/alpha = 137.035999177 | CODATA recommended values 2022, https://physics.nist.gov/cuu/Constants |

For the potential, as cited in `step2.md`. The author of the specification opened them, the author
of the program did not:

| What | Where |
| --- | --- |
| Local exchange, energy of an electron in a gas | W. Kohn, L. J. Sham, Phys. Rev. 140, A1133 (1965), eq. 2.17 to 2.19 |
| Sum of free atoms | L. F. Mattheiss, Phys. Rev. 133, A1399 (1964), abstract only |
| Average of a neighbour, constant between the spheres, overlap | Zwierzycki, Andersen, https://arxiv.org/abs/0808.0105 |
| Mean inner potential | Hirsch, https://arxiv.org/abs/1307.4438 |
| Power cells | Alam et al., https://arxiv.org/abs/1105.4888 |
| Sums for point charges in three and two dimensions | Tornberg, https://arxiv.org/abs/1404.3534, eq. 2 and 42 |
| Constants | CODATA 2022 |

For the free atoms, as cited in `step3.md`. "Specification" means that its author opened it, and the author of
the program did not:

| What | Where | Read |
| --- | --- | --- |
| Local density model, reference values for the elements 1 to 92 | S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D. Stiles, C. W. Clark, Atomic Reference Data for Electronic Structure Calculations, NIST, https://doi.org/10.18434/T4ZP4F, and Phys. Rev. A 55, 191 (1997) | Specification. Here only the tables of Pa, Ta and U, for their misprints |
| Configurations of atoms and ions | NIST Atomic Spectra Database, ground configurations | Specification. Here only seven ions of lanthanides which were added (Pr4+, Pm3+, Sm2+, Tb3+, Tb4+, Ho3+, Tm3+) |
| Radial equations, start at the nucleus, correction of the energy (after D. F. Mayers, Proc. R. Soc. A 241, 93 (1957)), energies, exact levels, values for uranium | O. Čertík, J. E. Pask, J. Vackář, Comput. Phys. Commun. 184, 1777 (2013), https://arxiv.org/abs/1209.1752 | Specification, sections 2 to 4 and two tables |
| Local exchange | Kohn and Sham, as above | See above |
| Relativistic exchange | A. H. MacDonald, S. H. Vosko, J. Phys. C 12, 2977 (1979) | Not opened. Formula from the two sources above |
| Correlation | S. H. Vosko, L. Wilk, M. Nusair, Can. J. Phys. 58, 1200 (1980) | Not opened. Formula and numbers from the same two |
| Start with the statistical model in the form of Molière | F. Salvat, J. D. Martínez, R. Mayol, J. Parellada, Phys. Rev. A 36, 467 (1987), eq. 8 | Specification |
| Mixing | D. G. Anderson, J. ACM 12, 547 (1965), as described by H. F. Walker, P. Ni, SIAM J. Numer. Anal. 49, 1715 (2011) | Specification, the second one |
| Sphere for negative ions | R. E. Watson, Phys. Rev. 111, 1108 (1958), abstract. A. Bussmann-Holder, https://arxiv.org/abs/1205.5377 | Specification |
| Wide spheres for ions with two extra electrons | Y. Guo, M. A. Whitehead, Croatica Chemica Acta 64, 217 (1991), https://hrcak.srce.hr/137337 | Abstract, computational details and conclusion, here |
| Negative ions in the local density model | M.-C. Kim, E. Sim, K. Burke, https://arxiv.org/abs/1103.4467 | Specification |
| Ions or neutral atoms for LEED | V. B. Nascimento et al., Phys. Rev. B 75, 035408 (2007). J. G. Roberts, M. A. Van Hove, G. A. Somorjai, Surf. Sci. 518, 49 (2002) | Specification |
| Self-consistent phase shifts for TiO2(110) | R. Lindsay, A. Wander, A. Ernst, B. Montanari, G. Thornton, N. M. Harrison, Phys. Rev. Lett. 94, 246102 (2005) | Abstract, here |
| Hartree-Fock: energies, levels and radii for the tests | L. Visscher, K. G. Dyall, At. Data Nucl. Data Tables 67, 207 (1997), https://www.few.vu.nl/~visscher/FiniteNuclei/FiniteNuclei.htm. S. Lehtola, https://arxiv.org/abs/1810.11651, table 5 | Specification. Published tables, made by their authors with atomic programs |
| Hartree-Fock: mean over a configuration | Tupitsyn and others, https://arxiv.org/abs/1804.09986, appendix A | Specification |
| Hartree-Fock: potentials of pairs of orbitals | J. B. Mann, Atomic Structure Calculations I, LA-3690, Los Alamos (1967) | Specification, pages 2 to 8 |
| 3j symbols | DLMF, https://dlmf.nist.gov/34.2 | Specification |
| Virial theorem with a local potential, the density far away | Derived in the specification and in `review-a.md`, checked with two solvers | |

Gauss points and weights: DLMF section 3.5, from the knowledge of the author model.

The program RADIAL which belongs to the paper of Salvat et al. was not opened. The idea, a power
series per interval with a cubic spline, is the same as in the paper.

On 28 December 2026 a search over shared log files showed the author model about twenty lines from other jobs of this
project: names of tests and lines like "The following tests FAILED". One of them names the test file
`test_libphsh_reference.py` of the older package phaseshifts. No code, formula or phase shift was in these lines.

## Publications used for the calculation guide

These readings informed the guide and its examples. They did not change the
solver. [Sources by calculation](docs/sources.rst) gives the titles and DOIs.

| Question | Material read for the guide |
| --- | --- |
| How to combine the two channels | Feder and Moritz (1978), equation 2 for the arithmetic convention. Rundgren, Sernelius and Moritz (2021), equations 8 to 15 and the paragraph after 15 for amplitude weights |
| How to form the angular amplitudes | Bertulani, Hammer and van Kolck (2002), equations 26 to 31. Liu et al. (2021), preprint equations 12 and 13 |
| Which oxide was tested | Nascimento et al. (2007), pages 035408-6 and 035408-7, cases 1(a) and 1(c) for Ca₁.₅Sr₀.₅RuO₄ |
| Oxygen height on nickel | Oed et al. (1989), abstract reproduced on ResearchGate, sentences 5 and 6. Shen, O'Connor and MacDonald (1992), abstract at City University of Hong Kong, sentences 3 to 5 |
| Energy-dependent fields | Hedin and Lundqvist (1971) and Rundgren (2003, 2007), abstracts |
| Configuration averages and crystal fields | Tupitsyn et al. (2018), Zwierzycki and Andersen (2009) and Tornberg (2016), abstracts |

Other entries in the guide use the project literature notes or publication
records. Crossref supplied bibliographic metadata for the papers with DOIs.
The NIST data record uses DataCite.

## Comparison with the original programs

These files were written on 28 December 2026, after the calculation was finished: `CHANGELOG.md`, `docs/choosing.rst`,
`notebooks/6_compare_with_the_original_programs.ipynb`, `notebooks/compare.py`, `notebooks/figures` and
`notebooks/original_programs`. Their author is the session which leads this work. It has read and corrected the older
programs, and it wrote no part of the calculation. The files contain results of these programs (tables of numbers) and how to
start them, but no code from them. No number of this comparison was used to choose a method or a parameter of this program.

## Tables for one surface (phsh-job)

Written on 31st December 2026 in `job`, from a written description of the interface and from the public functions of this
library. No other program, no publication and no new package was used for it. It calls the library and contains no new
physics. The values of one Hartree in eV and one Bohr in A are the ones which the description names as those of CLEED. CLEED
was not opened to check them. The refusal limits (coherence 0.99, step pi/4, 600 atoms, the smallest cell) are screening
rules of this crate, not results from a publication. Read for it: `AGENTS.md`, `docs/rust.rst`, `CHANGELOG.md` and the files
`src/{lib,crystal,error,potential,cell}.rs` in full or in part, and parts of `src/{atom,free_atom,setup,configuration}.rs`.

Changed on 1st January 2027: the tests in `job/tests/{rows,surface,symmetry}.rs` compare with deeper slabs, 5 or 6 repeats
of the bulk instead of 3 or 4. Other tests there expect the stop `slab_not_bulk` with 3 or 4 repeats. The tests show that
two ways through this library agree on invented surfaces. They say nothing about accuracy or convergence.

## The program phsh (crate phsh-cli, not released)

`cli/` was written on 31st December 2026. It reads files of the LEED package CLEED and writes its phase shift tables. It has no
numerical code: the calculation is the crate `phsh-job`.

- Read: the pages of the CLEED manual on `.bul`, `.inp` and `.phs` files and on the keyword rules (CLEED is GPL-3.0), and
  the lattice, energy and atom lines of its example files. The source code of CLEED was not opened.
- Observed by running `cleed_nsym`: it reads 255 characters of a line of phase shifts and sets the missing ones to 0.
  It starts, `csearch` and `crfac` are used by tests, with invented surfaces.
- No text or code was copied from CLEED. Its example files are not part of this repository. One test reads them from the
  folder `CLEED_EXAMPLES`.
- New packages, only for this program: `serde_json` (MIT or Apache-2.0) for the JSON files and `sha2` (MIT or Apache-2.0)
  for the hashes. The library `phaseshifts-core` does not depend on them.

Added on 1st January 2027: the result check (`result.rs`), the record (`record.rs`), the function without files
(`trial.rs`), the reader of bytes (`cleed.rs`) and the warnings in `job`. The inputs were the briefs, the review
findings, the manual of CLEED, runs of built CLEED programs on invented input and on its examples, and the public
functions of this repository. The rule for this work was to read no source of CLEED.

## The library for C and WebAssembly (phsh-job-c), the class Surface and the comparison of the ways

`job-c/` and the class `Surface` in `python/` hand the tables of `phsh-job` to other languages. They have no numerical code
and no new physics.

`job-c/` and the first version of `Surface` with its tests came from earlier work on the job. Which program wrote them is not
recorded here. Written on 1st January 2027 by Claude (Anthropic, model claude-sonnet-5-6) in Claude Code: the two warning
numbers of `Surface` and what its documentation says of errors, tests added for it, `job-c/tests/drivers/{python.py,cli.py}`
and their ways in `job-c/tests/parity.sh`, `python/tests/surface_wheel.sh`, and the entries of `tests/can_fail.py` for wrong
output mappings. Read for it: `AGENTS.md`, `ORIGIN.md`, this file, parts of `src/{crystal,error}.rs` (the warnings) and of
`python/`, `job/src/lib.rs`, `cli/src/*.rs` and files of `job-c/tests` and `cli/tests`. No program of another author and no
publication was opened, and no package was added.
