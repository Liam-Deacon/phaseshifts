use crate::Warning;
use std::fmt;

/// Reasons why there is no result. The numbers are the status codes of the C interface.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// An array is too short, lengths disagree or the radial mesh has fewer than seven samples.
    Length = 1,
    /// A radius, density or potential sample is infinite or undefined.
    NotFinite = 2,
    /// Radii in Bohr must increase strictly from a positive first point.
    MeshNotIncreasing = 3,
    /// The sphere must extend past the first radius. Extension past the last is limited to one interval.
    Radius = 4,
    /// The first values of rV in Hartree Bohr disagree with minus the nuclear charge at the origin.
    Charge = 5,
    /// Energies must be finite and positive in Hartree. Unwrapping also requires increasing order.
    Energy = 6,
    /// Light speed in atomic units is too low or nonfinite for this nuclear charge.
    SpeedOfLight = 7,
    /// Relative series tolerance is outside 1e-15 to 1e-3.
    Tolerance = 8,
    /// The requested orbital index exceeds 100.
    TooManyL = 9,
    /// The product of wave number and radius is out of range for the requested partial waves.
    EnergyRange = 10,
    /// The solver could not obtain a finite result. Check extreme values and the potential shape.
    NoResult = 11,
    // 12 and 13 are only used by the C interface
    /// Too few positive densities or too many electrons beyond the first nonpositive sample.
    Density = 14,
    /// The density has no usable falling tail. Extend the mesh to larger radii.
    TableEnd = 15,
    /// Integrated electron count disagrees with the supplied count.
    Electrons = 16,
    /// The electron count suggests a mix of angstroms and Bohr. Check length and density together.
    ElectronsAngstrom = 17,
    /// The input looks weighted by radius squared. Supply electrons per cubic Bohr.
    ElectronsRadial = 18,
    /// Lattice vectors are dependent, nonfinite or the wrong number for a crystal or slab.
    Cell = 19,
    /// Missing site, nonfinite Cartesian coordinates or an unknown atom index.
    Site = 20,
    /// Two centres coincide within 0.1 Bohr, possibly through a periodic copy.
    SamePlace = 21,
    /// Spheres intersect without permission or a sphere reaches another centre.
    Overlap = 22,
    /// A radius in Bohr leaves no usable interval. Empty spheres need an explicit radius.
    SphereRadius = 23,
    /// The sum of ionic charges in the repeating cell is nonzero.
    ChargedCell = 24,
    /// The vacuum energies of the slab differ by more than 0.1 Hartree.
    Dipole = 25,
    /// A slab needs a compatible bulk with matching interior types, radii and exchange.
    Bulk = 26,
    /// A density table starts beyond the first requested radius in Bohr.
    TableStart = 27,
    /// The neighbour list is too large. Check cell shape, density tails and length units.
    TooManyNeighbours = 28,
    /// Table quality prevents reaching the requested error in Hartree. Check spacing and missing electrons.
    TableAccuracy = 29,
    /// Estimated crystal error in Hartree exceeds the chosen limit.
    Accuracy = 30,
    /// An option is outside its range or the requested radial grid cannot be represented.
    CrystalOptions = 31,
    /// The integration cells do not fill space consistently. Report the geometry.
    Geometry = 32,
    /// The slab interior lacks a bulk repeat and adjacent plane aligned within 0.01 Bohr.
    BulkCell = 33,
    /// Insufficient memory for the requested cell or output. The fault can give the size in bytes.
    Memory = 34,
    /// The element must have an integer number of protons from 1 to 103.
    NuclearCharge = 35,
    /// A shell is repeated or its quantum numbers or electron population are invalid.
    Shell = 36,
    /// The total occupation must be positive and equal to nuclear charge minus ionic charge.
    ElectronCount = 37,
    /// No default shells exist for this charge. Supply occupations explicitly for fractional charge.
    NoConfiguration = 38,
    /// The model cannot bind the extra electrons. Consider a neutral atom or a Watson sphere.
    NegativeIon = 39,
    /// A requested level remains unbound. This alone cannot establish that the atom is unstable.
    NotBound = 40,
    /// An atomic option is out of range. Check mesh step, iteration limit and sphere parameters.
    AtomOptions = 41,
    /// The iteration failed to settle or reached the wrong orbital. No density is returned.
    NotConverged = 42,
    /// An orbital or significant density extends beyond 200 Bohr.
    LongTail = 43,
    /// Internal consistency checks failed after refinement. Report the inputs.
    SelfTest = 44,
    /// The sphere is inappropriate for this ion, exceeds 5 Bohr in Hartree-Fock or fails the restart checks.
    WatsonSphere = 45,
    /// Hartree-Fock cannot resolve this occupation pattern reliably. Try whole configurations.
    OpenShells = 46,
}

/// Why there is no potential of a crystal or no free atom: the reason, and which input it is about.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fault {
    /// Reason the calculation stopped. Its integer value is the corresponding C status.
    pub error: Error,
    /// Indices of the sites (or of the kind of atom, if the error is about its table, or of the
    /// shells of a free atom), or n and l of a level. -1 if the error is about none.
    pub which: [i32; 2],
    /// Number of electrons, distance in Bohr, or size of the error in Hartree, see the message.
    pub value: f64,
}

impl Fault {
    pub(crate) fn new(error: Error, value: f64) -> Self {
        Fault { error, which: [-1; 2], value }
    }

    pub(crate) fn at(self, first: usize, second: Option<usize>) -> Self {
        Fault { which: [first as i32, second.map_or(-1, |i| i as i32)], ..self }
    }
}

impl From<Error> for Fault {
    fn from(error: Error) -> Self {
        Fault::new(error, 0.0)
    }
}

impl fmt::Display for Fault {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.error)?;
        match self.which {
            [-1, _] => {}
            [i, -1] => write!(f, " (number {i})")?,
            [i, j] => write!(f, " (numbers {i} and {j})")?,
        }
        if self.value != 0.0 {
            write!(f, ", value {:.6e}", self.value)?;
        }
        Ok(())
    }
}

impl std::error::Error for Fault {}

/// Text for a status code, with a zero byte at the end for C.
pub(crate) fn text(code: i32) -> &'static str {
    match code {
        0 => "no error\0",
        1 => "the mesh needs at least 7 points, and arrays which belong together must have the same length. With a value: an array has less room than this number\0",
        2 => "a radius or potential value is not a finite number\0",
        3 => "the radii must be larger than 0 and must increase (leave out a point at r = 0)\0",
        4 => "the muffin-tin radius must be larger than the first radius of the mesh and not larger than the last one (with the option to extend the potential: at most one mesh interval larger)\0",
        5 => "the first values of r V(r) do not point to -charge at r = 0: wrong charge, potential not in Hartree, or first radius too large\0",
        6 => "the energies must be finite numbers larger than 0 Hartree, and for continuous curves they must increase\0",
        7 => "the speed of light must be a finite number and larger than the charge (for a free atom at least 1.1 times the charge)\0",
        8 => "the tolerance must be between 1e-15 and 1e-3\0",
        9 => "the highest l must not be larger than 100\0",
        10 => "an energy is too small or too large for this radius and highest l\0",
        11 => "there is no finite result: the potential is too strong or changes too fast, or a number is extremely large or small\0",
        12 => "a pointer is null or not aligned, or a length is too large\0",
        13 => "internal error\0",
        14 => "a density is not positive at a radius beyond which there are more than 1e-5 electrons, or it has fewer than 7 positive values\0",
        15 => "the density does not fall at the end of the table: it ends too early or is not a density\0",
        16 => "the integral of 4 pi r^2 n over the table is not the number of electrons (the value is the integral)\0",
        17 => "the integral of 4 pi r^2 n is not the number of electrons, but it would be with radii in the other unit: give r in Bohr, not in Angstrom, and n in electrons per cubic Bohr\0",
        18 => "the table seems to contain 4 pi r^2 n or r^2 n: give the density n itself\0",
        19 => "a crystal needs three and a slab two finite lattice vectors which are not dependent\0",
        20 => "there must be at least one atom, each position must be finite and each kind must exist\0",
        21 => "two atoms are at the same place, perhaps one was given twice on opposite sides of the cell (the value is the distance)\0",
        22 => "two spheres overlap (the value is the length of the overlap in Bohr), or a sphere contains the centre of another atom\0",
        23 => "a radius must be larger than the first radius of the result, or 0 for the default. An empty sphere has no default, its radius must be given. With two numbers the empty sphere of the second site is too large and leaves no space for the first one\0",
        24 => "the charges of the ions in the cell do not add to zero (the value is the sum)\0",
        25 => "the slab has a dipole, its two sides have different potentials (the value is the difference in Hartree)\0",
        26 => "the constant of a slab comes from its bulk crystal: give the result for the bulk with the same exchange, and with atoms and radii which are all also in the middle of the slab, below its surface, or choose another constant\0",
        27 => "the density table of an atom starts after the first radius of the result (the value is its start): start it nearer to the nucleus, or ask for a larger first radius\0",
        28 => "there are too many neighbours: the lattice is too dense, the density reaches too far, or the cell of a crystal has more than about 8700 atoms, or fewer in a long or flat cell\0",
        29 => "the density table is too coarse, has too few electrons, starts too far from the nucleus or ends too early, or the atoms are much too close, for example with a lattice in Angstrom (the value is the estimated error in Hartree)\0",
        30 => "the estimated error is larger than allowed (the value, in Hartree)\0",
        31 => "an option for the crystal is outside of its range, or the first radius and the number of points do not give increasing radii with finite values\0",
        32 => "the cells around the atoms do not fill the space, this is an internal error\0",
        33 => "a slab of ions must contain a complete repeat of the cell of its bulk and the next plane above or below it, with the same kinds, radii and places within 0.01 Bohr: give a shorter cell for the bulk, or more layers (the value is the length of a repeat along the normal, or 0 if the vectors of the slab do not fit to the ones of the bulk: use the same surface vectors for both)\0",
        34 => "there is not enough memory for so many atoms (the value is the number of bytes)\0",
        35 => "the nuclear charge must be a whole number from 1 to 103\0",
        36 => "a shell is not possible: n must be 1 to 8, l smaller than n and at most 3, with 0 to 2(2l + 1) electrons (the value), and no shell twice (the numbers count from 0 in the list of shells)\0",
        37 => "the electrons in all shells (the value) must be as many as the nuclear charge minus the charge of the atom, and more than 0\0",
        38 => "there is no configuration in the table for this charge (the value): give the shells. A fraction of a charge always needs them\0",
        39 => "this model does not hold all electrons of the negative ion: the level with the numbers n and l is not bound. This is a limit of the model, not of nature. The usual way is a Watson sphere, for example with the opposite charge and the radius 2.28 Bohr for O2- in MgO. The density then depends on this radius. For LEED also try the neutral atom\0",
        40 => "the level with the numbers n and l was not bound in the last iteration. This is no proof that the atom does not exist: try another configuration or charge\0",
        41 => "an option for the free atom is outside of its range: unknown model, exchange factor 0 to 1.5, step 0.002 to 0.05 (Hartree-Fock: to 0.025), 1 to 10000 iterations, sphere with a charge above 0 and up to 10 and a radius of 0.5 to 50 Bohr\0",
        42 => "the density is not self-consistent after the largest number of iterations, or Hartree-Fock found another orbital than the wanted one, so there is no result (the value is the last change of r V in Hartree Bohr, or of the orbitals with Hartree-Fock)\0",
        43 => "the atom is too large: a level (with the numbers n and l), or more than about 1e-8 electrons (the value), are farther than 200 Bohr from the nucleus\0",
        44 => "the free atom failed its own test, this is an internal error, please report it (number 0: the table is not a density, 1 and 2: electrons, 3: sum of r^2, 4: levels, or the change with the coarse mesh, 5: virial theorem)\0",
        45 => "a Watson sphere is only for negative ions: it holds their extra electrons. For a neutral atom or a positive ion leave it out. With Hartree-Fock the radius must be at most 5 Bohr, because wider spheres can have several solutions (crystals need about 2 to 4.3 Bohr). A smaller one is refused too if another start gives another solution, or none. Then take a smaller radius, the neutral atom, or the local density\0",
        46 => "Hartree-Fock takes at most one shell with a fraction of electrons, and at most one partly filled shell of each l (the numbers n and l are the ones of the second). A shell must be full, with less than 1e-4 electrons missing, or miss at least 0.1: between them the calculation can stop too early. For fractions calculate the whole configurations and take the mean of their densities, for example half of 3d10 4s1 and half of 3d9 4s2 for 3d9.5 4s1.5. The local density takes all shells\0",
        _ => "unknown status\0",
    }
}

/// Text for a number of [`Warning`](crate::Warning), with a zero byte at the end for C.
pub(crate) fn warning_text(number: i32) -> &'static str {
    match number {
        1 => "the number of electrons of a table differs by more than 1e-3 from the given one, the density was scaled\0",
        2 => "two atoms are nearer than 1.4 Bohr: is the lattice in Angstrom?\0",
        4 => "the constant between the spheres is below -1.2 Hartree: is the lattice in Angstrom, or are the atoms too close?\0",
        8 => "there is much empty space, more than 3 Bohr from the nearest sphere, or equal layers with one larger distance: a mean value over a vacuum is not the constant of a crystal, and an atom alone in the vacuum is not described\0",
        16 => "the electrons of an atom are much nearer to the nucleus, or much farther away, than in a real atom: are the radii of its table in Bohr?\0",
        32 => "the slab has a small dipole, its two sides have different potentials\0",
        64 => "the deep layers of the slab do not agree with the bulk: take more layers, or check that both have the same structure\0",
        128 => "the mean between the outer planes of a slab with more than one layer comes near to the constant of the bulk only slowly\0",
        256 => "spheres overlap, multiple scattering treats this only approximately\0",
        512 => "fewer than two layers of the slab are below its surface: the comparison with the bulk cannot show that the slab is thick enough\0",
        1024 => "the estimated error of the potential near the nucleus is above 0.01 Hartree\0",
        _ => "unknown warning\0",
    }
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(warning_text(*self as i32).trim_end_matches('\0'))
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(text(*self as i32).trim_end_matches('\0'))
    }
}

impl std::error::Error for Error {}
