"""
The corrections for the programs of Barbieri and Van Hove.

This file has no text of the programs. A correction of a source file says where something is changed: the line, the
check sum of this line, and the new characters or our own new lines. It only fits to the official files with the check
sums in ``SOURCES``. The other corrections prepare the input or use another way to call the unchanged program.

The reasons, the affected calculations and the size of each fault are in ``docs/fetching_the_programs.rst``.
"""

import hashlib
import sys
from collections import namedtuple

# check sums of the five files after the archive is split, with line ends "\n"
SOURCES = {
    "phsh0.for": "d6e2d1e60c5e92538813b4e9b6141bdb37ed3e5ab0c4e707061f558e1cc50ca5",
    "phsh1.for": "e9fb774d2cc2ad0f6db0643a2887112db5a9acda2183577432f83f77c210e0de",
    "phsh2cav.for": "eb2a342ad00cdaa9dd7a3cb0c1a73dea94ab12794e2ac0a4b3eb180c5d55732f",
    "phsh2wil.for": "b54d567cbd596616e7a40ae043774476fa4072ee32787b4ff7f6339883fd7c4a",
    "phsh2rel.for": "052e39590009d4a8705e2e5911a9851804695cedb362248499bb78ef28f9d597",
}

# phsh_rel writes this number into a column of its input which the program does not use, see "sphere-radius"
MESH_NUMBER = "-7654321."

# characters first to last of a line are replaced. Columns count from 1. last = first - 1 only inserts text
Characters = namedtuple("Characters", "program line check first last new")
# our own lines are put in front of a line
Lines = namedtuple("Lines", "program line check new")

# name: the name for the options of the command, summary: one line for the user before the build. A correction which
# gives the programs more than they had is an option which is off. The results do not name it if it is missing
Correction = namedtuple("Correction", "name summary edits default")
Correction.__new__.__defaults__ = (True,)

_SHARE = "      IF (NO(I).EQ.NO(J).AND.LI.EQ.LJ) COEFF=COEFF*SHARE(I)"

CORRECTIONS = [
    Correction(
        "sign",
        "phsh2rel: keep the sign of a potential which is above the muffin-tin zero",
        [Characters("phsh2rel.for", 73, "ca2349b058c6f3eb", 16, 17, "NE")],
    ),
    Correction(
        "spin-mean",
        "phsh2rel: make the mean of both spins with phases of the same branch",
        [Lines("phsh2rel.for", 128, "b81a831913f2cbd3", ["      CALL PSSPIN(JFD,JFU,L)"])],
    ),
    Correction(
        "neighbour-integral",
        "phsh1: right weights at the ends of the integral over a neighbour",
        [
            Lines(
                "phsh1.for",
                1087,
                "0b16df428330e05c",
                ["C     part of the last step below X2", "      RDX2=1.-RDX2", "      DX2=RDX2*DX"],
            ),
            Characters("phsh1.for", 1096, "66c6de4d6ea2d034", 24, 23, "-1"),
            Characters("phsh1.for", 1104, "e7023015cf193896", 18, 18, "1"),
            Characters("phsh1.for", 1104, "e7023015cf193896", 22, 22, "2"),
        ],
    ),
    Correction(
        "neighbour-shells",
        "phsh1: use all shells of neighbours, not only the first 30",
        [
            Characters("phsh1.for", 21, "9fc0545310365784", 20, 21, "2000"),
            Characters("phsh1.for", 21, "9fc0545310365784", 32, 33, "2000"),
            Characters("phsh1.for", 21, "9fc0545310365784", 44, 45, "2000"),
            Characters("phsh1.for", 25, "5ba8c3652cb56f72", 28, 29, "2000"),
        ],
    ),
    Correction(
        "density",
        "phsh1: give the density of each atom with exactly Z electrons on the mesh of the program",
        [],
    ),
    Correction(
        "cell",
        "phsh1: describe the same crystal by its shortest vectors if the program would miss neighbours",
        [],
    ),
    Correction(
        "muffin-tin-zero",
        "phsh1: use our own mean between the spheres, which does not depend on the description of the cell",
        [],
    ),
    Correction("madelung", "phsh1: calculate the potential of charged atoms (valences) here, for all types", []),
    Correction(
        "sphere-radius",
        "phsh2rel: end the sphere at its radius, not at the last point of the potential",
        [
            Lines("phsh2rel.for", 14, "ec647188e4dc0065", ["      COMMON /PSRADI/ ADATA,ALC"]),
            Lines("phsh2rel.for", 182, "a1b3b76de23a6dbf", ["      COMMON /PSRADI/ PSR(7),PSA"]),
            Lines(
                "phsh2rel.for",
                197,
                "2cea47503143757f",
                [
                    "C     The last point of the mesh is the radius if this package has written",
                    "C     its number into the input. So other files work as before.",
                    "      XS=-9.03065133D+00",
                    "      IF (PSA.EQ.%s) XS=DLOG(PSR(1))-(JRI-1)*DX" % MESH_NUMBER,
                ],
            ),
        ],
    ),
    Correction("radius-on-mesh", "phsh2cav: move a radius off a point of the mesh by 0.0000004 of it", []),
    Correction("long-tables", "phsh2wil: use the whole potential if the radius is above 3.158 Bohr radii", []),
    Correction("mixing", "phsh0: use the mixing ratio 0.5 for a larger one, which can stop too early", []),
    Correction(
        "open-shells",
        "phsh0: an electron in a partly filled shell does not repel itself (Hartree-Fock)",
        [
            Lines("phsh0.for", 347, "ae01bae0ba39ed68", ["      DIMENSION SHARE(IORBS)"]),
            Lines("phsh0.for", 356, "5badf77b53c8771d", ["      CALL PSHELL(NEL,NO,NL,XNJ,OCC,ALFA,SHARE)"]),
            # the potential of the electrons, and the exchange
            Lines("phsh0.for", 396, "a9e4494f32dcf947", [_SHARE]),
            Lines("phsh0.for", 468, "a9e4494f32dcf947", [_SHARE]),
        ],
    ),
    Correction(
        "old-tail",
        "phsh0: a wave function is zero behind its end, and has no values of the steps or of the atom before",
        [
            Lines("phsh0.for", 79, "f076f79874043c73", ["      IF (ICHAR.EQ.'i') VI=0"]),
            Lines("phsh0.for", 639, "592e12672b2c07b5", ["      PHI2(NR-2:NR)=0"]),
            Lines("phsh0.for", 850, "86048f4aee4db6f7", ["      PHI(3:NR)=0"]),
        ],
    ),
    Correction(
        "moving-nodes",
        "phsh0: a sign which changes in each step does not keep the calculation of an atom from its end",
        [Lines("phsh0.for", 310, "ec098b36ddcf488c", ["      CALL PSNODE(I,NR,EV(I),PHE(1,I))"])],
    ),
    Correction(
        "larger-cells",
        "phsh1: space for 1000 atoms of 99 types in the cell, not only for 40 atoms of 10 types",
        [
            Characters("phsh1.for", 16, "dac398fcc2136cd8", 23, 24, "99"),
            Characters("phsh1.for", 16, "dac398fcc2136cd8", 31, 32, "1000"),
        ],
        default=False,
    ),
    Correction(
        "precision",
        "phsh1: calculate with more digits (an option of the compiler). The rounding is smaller than other errors",
        [],
        default=False,
    ),
]

# our own routines for the corrections "open-shells", "moving-nodes" and "spin-mean", compiled beside the programs
OWN_FORTRAN = {
    "phsh0.for": """\
! Our own routine, not a part of the official programs.
! A shell with q electrons has q (q - 1) / 2 pairs. The program takes q q / 2. Its exchange is a mean over all states of
! the shell, and removes the electron itself only from a full one. "share" is the right part of these pairs for each
! level: 1 for a full shell, 0 for one electron or less. Between whole numbers the number of pairs is a straight line.
subroutine pshell(nel, no, nl, xnj, occ, alfa, share)
  implicit none
  integer, intent(in) :: nel, no(nel), nl(nel)
  double precision, intent(in) :: occ(nel), alfa
  double precision, intent(inout) :: xnj(nel)
  double precision, intent(out) :: share(nel)
  double precision :: electrons, whole, states
  logical :: shell(nel)
  integer :: k
  share = 1
  if (abs(alfa) >= 0.001d0) return  ! a local exchange is made for a potential with the electron itself
  do k = 1, nel
    shell = no == no(k) .and. nl == nl(k)
    electrons = sum(occ, shell)
    ! single orbitals with one electron do not repel themselves in the program. A line without electrons says nothing
    if (.not. any(shell .and. occ > 0 .and. (xnj < 0 .or. occ > 1))) cycle
    ! a shell with one mean in it is a mean. The program knows it by the sign of j
    where (shell) xnj = -max(abs(xnj), 0.01d0)
    whole = aint(electrons)
    states = 4*nl(k) + 2
    share(k) = states*whole*(2*electrons - whole - 1)/((states - 1)*electrons**2)  ! exactly 1 for a full shell
  end do
end subroutine pshell

! A relativistic wave function has the size of both components and the sign of the large one, so it jumps at a node. If
! the node is very near to a point of the mesh, the sign of this point can change the exchange so that the next step has
! the other sign, for ever. Keep the sign of a point beside a node after 100 changes. Atoms which come to an end have up
! to 35, and more only with a mixing ratio below 0.1. The density has no signs. The energy is 0 in the first step.
subroutine psnode(level, points, energy, wave)
  implicit none
  integer, intent(in) :: level, points
  double precision, intent(in) :: energy
  double precision, intent(inout) :: wave(points)
  logical, save :: positive(4000, 33)
  integer, save :: changes(4000, 33)
  integer :: k
  if (energy == 0) changes(:, level) = -1
  do k = 2, points - 1
    if (changes(k, level) >= 0 .and. ((wave(k) > 0) .eqv. positive(k, level))) cycle
    changes(k, level) = changes(k, level) + 1
    if (changes(k, level) > 100 .and. wave(k - 1)*wave(k + 1) < 0) wave(k) = -wave(k)
    positive(k, level) = wave(k) > 0
  end do
end subroutine psnode
""",
    "phsh2rel.for": """\
! Our own routine, not a part of the official programs.
! The phases of both spins are known modulo pi. Move "down" next to "up", and note both for the Python side.
subroutine psspin(down, up, l)
  implicit none
  real, intent(inout) :: down
  real, intent(in) :: up
  integer, intent(in) :: l
  double precision, parameter :: pi = 3.14159265358979d0
  logical, save :: first = .true.
  if (first) open(unit=77, file='spins', status='replace')
  first = .false.
  down = real(down - pi*anint((dble(down) - dble(up))/pi))
  write(77, '(i4,2f14.8)') l, down, up
end subroutine psspin
""",
}


NAMES = [correction.name for correction in CORRECTIONS]

# Options of the compiler, also for the untouched programs. Without "old-tail" phsh0 does not set the last three points
# of a wave function (phi2 in augment) and takes what is in the memory, so with "-O2" alone it does not end for heavy
# atoms such as W, Pt, Au and Pb. "-fno-automatic" sets all local variables to zero at the start.
FLAGS = ["-std=legacy", "-O2", "-w", "-fno-automatic"]
DOUBLE_PRECISION = {"phsh1.for": ["-fdefault-real-8", "-fdefault-double-8"]}

ALWAYS = []  # changes which the programs need to run at all. phaseshifts.eeasisss.corrections has one
WIDTH = 72  # columns of a line
OFFICIAL = "the official file of 2007"
_THIS = sys.modules[__name__]


class SourceMismatch(Exception):
    """A source file is not the official one, so no correction is made."""


def version():
    """Return a check sum of everything which changes the programs. Another value needs a new build."""
    parts = [[c.name, [tuple(edit) for edit in c.edits]] for c in CORRECTIONS]
    return hashlib.sha256(repr((SOURCES, parts, OWN_FORTRAN, FLAGS, DOUBLE_PRECISION)).encode("utf-8")).hexdigest()[:16]


def correct(program, text, names, kind=_THIS):
    """
    Return the text of the source file with the corrections of the given names. Change everything or nothing.

    ``kind`` is the module with the check sums and the corrections, by default this one.
    """
    if hashlib.sha256(text.encode("latin-1")).hexdigest() != kind.SOURCES[program]:
        raise SourceMismatch("%s is not %s." % (program, kind.OFFICIAL))
    lines = text.split("\n")
    edits = kind.ALWAYS + [edit for c in kind.CORRECTIONS if c.name in names for edit in c.edits]
    edits = [edit for edit in edits if edit.program == program]
    for edit in edits:
        if check_sum(lines[edit.line - 1]) != edit.check:
            raise SourceMismatch(
                "Line %i of %s has the check sum %s, not %s."
                % (edit.line, program, check_sum(lines[edit.line - 1]), edit.check)
            )
    # from the end to the start, so the numbers of the lines and columns stay right
    for edit in sorted(edits, key=lambda e: (e.line, getattr(e, "first", 0)), reverse=True):
        if isinstance(edit, Lines):
            lines[edit.line - 1 : edit.line - 1] = edit.new
        else:
            line = lines[edit.line - 1]
            line = line[: edit.first - 1] + edit.new + line[edit.last :]
            if len(line) > kind.WIDTH:
                raise SourceMismatch("Line %i of %s is too long after the correction." % (edit.line, program))
            lines[edit.line - 1] = line
    return "\n".join(lines)


def check_sum(text):
    """Return the check sum of a line, without blanks at its end."""
    return hashlib.sha256(text.rstrip().encode("latin-1")).hexdigest()[:16]
