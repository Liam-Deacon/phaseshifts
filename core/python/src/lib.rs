//! Python interface of phaseshifts-core. It only converts: arrays and units on the way in, arrays on
//! the way out. All arrays are copied. The core checks the values. Here are only checks of what it does
//! not see: shapes, masks, complex numbers, lengths which are too large, and changed results.

use phaseshifts::{
    AtomModel, AtomOptions, Constant, CrystalOptions, Error, Fault, Options, Phase, Shell, SlabConstant, Warning,
    L_LIMIT,
};
use phsh_job::{encode_request, encode_response, prepare, seal, EnergiesV1, FailureV1, PreparedV1, RequestV1, SiteV1};
use pyo3::exceptions::{PyIndexError, PyMemoryError, PyTypeError, PyUserWarning, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyTuple};
use pyo3::PyClass;
use std::collections::BTreeMap;

/// One Bohr and one Hartree in the units which can be chosen, CODATA 2022.
const LENGTHS: &[(&str, f64)] = &[("bohr", 1.0), ("angstrom", 0.529177210544)];
const ENERGIES: &[(&str, f64)] = &[("hartree", 1.0), ("rydberg", 2.0), ("ev", 27.211386245981)];

/// Cannot be changed in Python, unlike a list.
type Vector = (f64, f64, f64);

/// Added to texts of the core, which know only Bohr.
const TABLE_UNITS: &str = " (r and density must both be in the unit of length_unit)";

/// The value which belongs to the name `given`. `None`: a unit was left out.
fn choose<T: Copy>(argument: &str, choices: &[(&str, T)], given: Option<&str>) -> PyResult<T> {
    let names = choices.iter().map(|(name, _)| format!("\"{name}\"")).collect::<Vec<_>>().join(" or ");
    let Some(given) = given else {
        return Err(PyTypeError::new_err(format!("{argument} is missing, there is no default: give {names}")));
    };
    let found = choices.iter().find(|(name, _)| *name == given);
    found
        .map(|(_, value)| *value)
        .ok_or_else(|| PyValueError::new_err(format!("{argument} must be {names}, not \"{given}\"")))
}

/// Memory for `n` more values, or a `MemoryError`: Rust would stop the whole program.
fn reserve<T>(list: &mut Vec<T>, n: usize) -> PyResult<()> {
    let result = list.try_reserve(n);
    std::hint::black_box(&*list); // a compiler can remove memory which is not used
    result.map_err(|_| PyMemoryError::new_err(format!("there is not enough memory for {n} more values")))
}

/// Writes the name of the argument into a `TypeError`. PyO3 only adds a note, and only from Python 3.11.
fn named<T>(py: Python, name: &str, result: PyResult<T>) -> PyResult<T> {
    result.map_err(|error| match error.is_instance_of::<PyTypeError>(py) {
        true => PyTypeError::new_err(format!("{name}: {}", error.value(py))),
        false => error,
    })
}

/// The objects of a list or array, one by one, because its length can be a wrong claim.
fn objects<'py, T: PyClass>(name: &str, given: &Bound<'py, PyAny>) -> PyResult<Vec<PyRef<'py, T>>> {
    let (py, mut list) = (given.py(), vec![]);
    reserve(&mut list, named(py, name, given.len())?)?;
    for object in named(py, name, given.try_iter())? {
        reserve(&mut list, 1)?;
        list.push(named(py, name, object?.extract().map_err(PyErr::from))?);
    }
    Ok(list)
}

/// Makes functions which read one number. NumPy would leave out the imaginary part of a complex one, with
/// only a warning, and the mask of a whole one without a warning.
macro_rules! arguments {
    ($kind:ty: $($name:ident)*) => {
        $(pub fn $name(given: &Bound<PyAny>) -> PyResult<$kind> {
            let (py, name) = (given.py(), stringify!($name));
            if py.import("numpy.ma")?.call_method1("is_masked", (given,))?.is_truthy()? {
                return Err(PyValueError::new_err(format!("{name} is masked, it has no value")));
            }
            let complex = py.import("numpy")?.call_method1("iscomplexobj", (given,))?.is_truthy()?;
            let error = Err(PyTypeError::new_err("a complex number is not possible"));
            named(py, name, if complex { error } else { given.extract() })
        })*
    };
}

mod whole {
    use super::*;
    arguments!(i64: protons charge max_iterations points kind l_max site);
}

mod number {
    use super::*;
    arguments!(f64: protons electrons radius charge exchange first_radius_bohr max_error_hartree speed_of_light step
        tolerance);
}

/// Copy of an array or list as numbers in atomic units. `shape`: the needed one, `None` is any length.
/// `unit`: size of one atomic unit in the unit of the array.
fn numbers(name: &str, given: &Bound<PyAny>, shape: &[Option<usize>], unit: f64) -> PyResult<Vec<f64>> {
    let py = given.py();
    let array = named(py, name, py.import("numpy")?.call_method1("asarray", (given,)))?;
    let found: Vec<usize> = array.getattr("shape")?.extract()?;
    let fits = |(needed, n): (&Option<usize>, &usize)| needed.is_none_or(|needed| needed == *n);
    if found.len() != shape.len() || !shape.iter().zip(&found).all(fits) {
        let needed: Vec<String> = shape.iter().map(|n| n.map_or("n".into(), |n| n.to_string())).collect();
        let comma = if shape.len() == 1 { "," } else { "" };
        let (found, needed) = (array.getattr("shape")?, needed.join(", "));
        return Err(PyValueError::new_err(format!("{name} has the shape {found}, but ({needed}{comma}) is needed")));
    }
    let ma = py.import("numpy.ma")?;
    // `asarray` finds the masks of the rows in a list
    let masks = if shape.len() > 1 { ma.call_method1("asarray", (given,))? } else { given.clone() };
    if ma.call_method1("is_masked", (masks,))?.is_truthy()? {
        return Err(PyValueError::new_err(format!("{name} has masked entries, they have no value")));
    }
    // "same_kind": integers are converted, complex numbers and text are a TypeError
    let array = named(py, name, array.call_method1("astype", ("f8", "C", "same_kind")))?;
    let bytes = array.call_method0("tobytes")?;
    let bytes = bytes.cast::<PyBytes>()?.as_bytes().chunks_exact(8);
    let mut values = vec![];
    reserve(&mut values, bytes.len())?;
    values.extend(bytes.map(|x| f64::from_ne_bytes(x.try_into().unwrap()) / unit));
    Ok(values)
}

/// New NumPy array which owns its memory. Read-only: a change would look like a change of the result.
fn array(py: Python, values: Vec<f64>, shape: &[usize]) -> PyResult<Py<PyAny>> {
    let array = py.import("numpy")?.call_method1("array", (values, "f8"))?;
    let array = array.call_method1("reshape", (shape,))?.call_method0("copy")?;
    array.getattr("flags")?.setattr("writeable", false)?;
    Ok(array.unbind())
}

fn count(name: &str, given: i64) -> PyResult<usize> {
    usize::try_from(given).map_err(|_| PyValueError::new_err(format!("{name} must not be negative")))
}

pyo3::create_exception!(
    phaseshifts_core,
    PhaseShiftError,
    PyValueError,
    "There is no result. `code`: number of the reason, as in the header for C. `which`: 0 to 2 indices, \
    of the kind of atom for code 27, of the first wrong energy in `phases` for 6 and 10, of the shells for \
    36, otherwise of the sites. For 11, 39, 40, 43 and 46 the numbers n and l of a level or shell. `value`: a number of \
    electrons for 16 to 18, 36, 37 and 43, a length in Bohr for 21 to 23, 27 and 33, the sum of the charges for \
    24, an energy in Hartree for 25, 29 and 30, a number of neighbours for 28, the charge for 35 and 38, \
    the last change for 42, otherwise 0."
);
pyo3::create_exception!(
    phaseshifts_core,
    PhaseShiftWarning,
    PyUserWarning,
    "Sign of a probable mistake in the input of `crystal`. `code`: its number in `Crystal.warnings`."
);

/// Makes the Python exception from an error of the core.
fn checked<T>(py: Python, result: Result<T, impl Into<Fault>>) -> PyResult<T> {
    result.map_err(|fault| {
        let fault = fault.into();
        if fault.error == Error::Memory {
            return PyMemoryError::new_err(fault.to_string());
        }
        let more = match fault.error {
            Error::Charge => " (r, v and radius must be in length_unit and energy_unit)",
            Error::Electrons | Error::ElectronsAngstrom | Error::ElectronsRadial => TABLE_UNITS,
            Error::CrystalOptions => {
                " (exchange: 0 to 1.5, points: 7 to 1000000, first_radius_bohr: larger than 0, \
                max_error_hartree: 1e-12 to 1)"
            }
            _ => "",
        };
        let error = PhaseShiftError::new_err(format!("{fault}{more}"));
        let set = |object: &Bound<PyAny>| {
            object.setattr("code", fault.error as i32)?;
            let which: Vec<i32> = fault.which.into_iter().filter(|i| *i >= 0).collect();
            object.setattr("which", PyTuple::new(py, which)?)?;
            object.setattr("value", fault.value)
        };
        set(error.value(py)).err().unwrap_or(error)
    })
}

fn text(warning: Warning) -> String {
    format!("{warning}{}", if warning == Warning::AtomSize { TABLE_UNITS } else { "" })
}

/// Create a density table for one kind of atom.
///
/// Parameters
/// ----------
/// r : array_like
///     At least seven positive, increasing radii in one dimension.
/// density : array_like
///     Electrons per cubic length at each radius. Omit the radial weight.
/// protons : float
///     Nuclear charge.
/// electrons : float
///     Integrated electron count. For a neutral atom this equals protons.
/// length_unit : {"bohr", "angstrom"}
///     Unit of radius and the length used in the density.
///
/// Raises
/// ------
/// PhaseShiftError
///     If the table is invalid or the electron count is inconsistent.
/// ValueError
///     If the shapes differ or the unit is unknown.
///
/// Notes
/// -----
/// For an empty sphere use zero protons, electrons and densities.
/// Give that site an explicit radius.
///
/// References
/// ----------
/// L. F. Mattheiss, Phys. Rev. 133, A1399 (1964).
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> h = ps.free_atom(1)
/// >>> atom = ps.Atom(h.r_bohr, h.density_per_bohr3, 1, 1, length_unit="bohr")
#[pyclass(frozen, module = "phaseshifts_core")]
struct Atom {
    atom: phaseshifts::Atom,
    points: usize,
}

#[pymethods]
impl Atom {
    #[new]
    #[pyo3(
        signature = (r, density, protons, electrons, *, length_unit=None),
        text_signature = "(r, density, protons, electrons, *, length_unit)"
    )]
    fn new(
        py: Python,
        r: &Bound<PyAny>,
        density: &Bound<PyAny>,
        #[pyo3(from_py_with = number::protons)] protons: f64,
        #[pyo3(from_py_with = number::electrons)] electrons: f64,
        length_unit: Option<&str>,
    ) -> PyResult<Self> {
        let bohr = choose("length_unit", LENGTHS, length_unit)?;
        let r = numbers("r", r, &[None], bohr)?;
        let density = numbers("density", density, &[Some(r.len())], 1.0 / (bohr * bohr * bohr))?;
        let atom = checked(py, phaseshifts::Atom::new(&r, &density, protons, electrons))?;
        Ok(Atom { atom, points: r.len() })
    }
}

/// Energy balance and error estimates for a free atom, in Hartree.
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
#[derive(Debug)]
struct AtomSummary {
    /// Nuclear charge.
    charge: f64,
    /// Total number of electrons.
    electrons: f64,
    /// Total energy without rest energy or the Watson sphere contribution.
    total_hartree: f64,
    /// Kinetic energy without rest energy.
    kinetic_hartree: f64,
    /// Electrostatic attraction between electrons and the nucleus.
    nuclear_hartree: f64,
    /// Electrostatic repulsion between electrons.
    coulomb_hartree: f64,
    /// Exchange and correlation energy. Only exchange for Hartree-Fock.
    exchange_correlation_hartree: f64,
    /// Energy of the electrons in the field of the Watson sphere.
    sphere_hartree: f64,
    /// Sum of r^2 over all electrons.
    square_radius_bohr2: f64,
    /// Difference of both sides of the virial theorem.
    virial_hartree: f64,
    /// Estimated numerical error of the total energy.
    total_error_hartree: f64,
    /// Largest estimated level error in Hartree.
    ///
    /// For excited atoms the measured error reached 118 times the estimate.
    /// The largest measured error at the default step was 1.1e-6 Hartree.
    level_error_hartree: f64,
    /// Number of iterations to reach consistency.
    iterations: i32,
}

#[pymethods]
impl AtomSummary {
    fn __repr__(&self) -> String {
        format!("{self:?}")
    }
}

/// One level of a free atom, with j = two_j / 2.
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
#[derive(Debug)]
struct Level {
    /// Principal quantum number.
    n: u32,
    /// Orbital angular momentum index.
    l: u32,
    /// Twice the total angular momentum index.
    two_j: u32,
    /// Occupation of this level.
    electrons: f64,
    /// Level energy without rest energy.
    energy_hartree: f64,
}

#[pymethods]
impl Level {
    fn __repr__(&self) -> String {
        format!("{self:?}")
    }
}

/// Density, energy balance and levels from ``free_atom``.
#[pyclass(frozen, module = "phaseshifts_core")]
struct FreeAtom(phaseshifts::FreeAtom);

#[pymethods]
impl FreeAtom {
    /// Energy balance and iteration checks.
    #[getter]
    fn summary(&self) -> AtomSummary {
        let s = &self.0.summary;
        AtomSummary {
            charge: s.charge,
            electrons: s.electrons,
            total_hartree: s.total,
            kinetic_hartree: s.kinetic,
            nuclear_hartree: s.nuclear,
            coulomb_hartree: s.hartree,
            exchange_correlation_hartree: s.exchange_correlation,
            sphere_hartree: s.sphere,
            square_radius_bohr2: s.square_radius,
            virial_hartree: s.virial,
            total_error_hartree: s.total_error,
            level_error_hartree: s.level_error,
            iterations: s.iterations,
        }
    }

    /// Levels in table order, independent of the input shell order.
    #[getter]
    fn levels(&self) -> Vec<Level> {
        let level = |x: &phaseshifts::Level| Level {
            n: x.n,
            l: x.l,
            two_j: x.two_j,
            electrons: x.electrons,
            energy_hartree: x.energy,
        };
        self.0.levels.iter().map(level).collect()
    }

    /// Positive radial mesh in Bohr.
    #[getter]
    fn r_bohr(&self, py: Python) -> PyResult<Py<PyAny>> {
        array(py, self.0.r.clone(), &[self.0.r.len()])
    }

    /// Electrons per cubic Bohr, not multiplied with r^2 or 4 pi r^2.
    #[getter]
    fn density_per_bohr3(&self, py: Python) -> PyResult<Py<PyAny>> {
        array(py, self.0.density.clone(), &[self.0.r.len()])
    }

    /// Prepare this atom for a crystal calculation.
    ///
    /// Returns
    /// -------
    /// Atom
    ///     Electron density table and particle counts.
    ///
    /// Raises
    /// ------
    /// PhaseShiftError
    ///     If the density table fails its checks.
    ///
    /// Notes
    /// -----
    /// The table uses Bohr and includes both spins.
    ///
    /// Examples
    /// --------
    /// >>> import phaseshifts_core as ps
    /// >>> atom = ps.free_atom(1).atom()
    /// >>> isinstance(atom, ps.Atom)
    /// True
    fn atom(&self, py: Python) -> PyResult<Atom> {
        Ok(Atom { atom: checked(py, self.0.atom())?, points: self.0.r.len() })
    }
}

/// Solve for the electron density and energies of a free atom or ion.
///
/// Parameters
/// ----------
/// protons : int
///     Nuclear charge, from 1 to 103.
/// charge : float, optional
///     Nuclear charge minus the number of electrons. Positive ions lack electrons.
/// shells : array_like, optional
///     Rows of (n, l, electrons). Use n from 1 to 8 and l from 0 to 3 below n.
///     Fractional populations are possible. The default uses ``configuration``.
/// model : {"relativistic", "local", "exchange_only", "hartree_fock"}, optional
///     The default uses local density with relativistic exchange. The second
///     uses nonrelativistic exchange. The third also drops correlation.
///     The last uses exact exchange without correlation.
/// exchange : float, optional
///     Local exchange factor from 0 to 1.5. The default is 2/3. Hartree-Fock
///     ignores this value after checking the range.
/// sphere_bohr : tuple of float, optional
///     Positive charge (up to 10) and radius (0.5 to 50 Bohr) of a Watson
///     sphere. Only for negative ions. Hartree-Fock permits at most 5 Bohr.
///     Typical crystals need about 2 to 4.3 Bohr. Wider spheres can give
///     several self-consistent solutions for the same ion.
/// speed_of_light : float, optional
///     Speed in atomic units, at least 1.1 times the nuclear charge.
/// step : float, optional
///     Maximum spacing in log radius, 0.002 to 0.05. The upper limit
///     for Hartree-Fock is 0.025.
/// max_iterations : int, optional
///     Number of iterations allowed, from 1 to 10000.
///
/// Returns
/// -------
/// FreeAtom
///     Density, levels, energies and estimates of numerical error.
///
/// Raises
/// ------
/// PhaseShiftError
///     If the inputs are unphysical or the iteration fails its checks.
/// ValueError
///     If the model is unknown or the shell table has the wrong shape.
///
/// Notes
/// -----
/// A Watson sphere uses a positive shell of charge to bind extra electrons.
/// The model changes the free atom. Choose exchange for the scattered
/// electron separately in ``crystal``.
///
/// References
/// ----------
/// S. Kotochigova et al., Phys. Rev. A 55, 191 (1997).
/// R. E. Watson, Phys. Rev. 111, 1108 (1958).
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> oxygen = ps.free_atom(8, -2, sphere_bohr=(2, 2.28))
/// >>> oxygen.summary.electrons
/// 10.0
#[pyfunction]
#[pyo3(
    signature = (
        protons, charge=0.0, shells=None, *, model="relativistic", exchange=AtomOptions::default().exchange,
        sphere_bohr=None, speed_of_light=AtomOptions::default().speed_of_light, step=AtomOptions::default().step,
        max_iterations=AtomOptions::default().max_iterations as i64
    ),
    text_signature = "(protons, charge=0.0, shells=None, *, model='relativistic', exchange=0.6666666666666666, \
        sphere_bohr=None, speed_of_light=137.035999177, step=0.0125, max_iterations=100)"
)]
#[allow(clippy::too_many_arguments)]
fn free_atom(
    py: Python,
    #[pyo3(from_py_with = whole::protons)] protons: i64,
    #[pyo3(from_py_with = number::charge)] charge: f64,
    shells: Option<&Bound<PyAny>>,
    model: &str,
    #[pyo3(from_py_with = number::exchange)] exchange: f64,
    sphere_bohr: Option<&Bound<PyAny>>,
    #[pyo3(from_py_with = number::speed_of_light)] speed_of_light: f64,
    #[pyo3(from_py_with = number::step)] step: f64,
    #[pyo3(from_py_with = whole::max_iterations)] max_iterations: i64,
) -> PyResult<FreeAtom> {
    let models = [
        ("relativistic", AtomModel::Relativistic),
        ("local", AtomModel::Local),
        ("exchange_only", AtomModel::ExchangeOnly),
        ("hartree_fock", AtomModel::HartreeFock),
    ];
    let sphere = sphere_bohr.map(|x| numbers("sphere_bohr", x, &[Some(2)], 1.0)).transpose()?;
    let options = AtomOptions {
        model: choose("model", &models, Some(model))?,
        exchange,
        sphere: sphere.map(|x| (x[0], x[1])),
        speed_of_light,
        step,
        max_iterations: count("max_iterations", max_iterations)?,
    };
    let shells = shells.map(|x| numbers("shells", x, &[None, Some(3)], 1.0)).transpose()?;
    // never a shell which exists, if it is not a whole number
    let whole = |x: f64| if x == (x as u32) as f64 { x as u32 } else { u32::MAX };
    let shell = |x: &[f64]| Shell { n: whole(x[0]), l: whole(x[1]), electrons: x[2] };
    let shells: Option<Vec<_>> = shells.map(|x| x.chunks_exact(3).map(shell).collect());
    let protons = u32::try_from(protons).unwrap_or(0); // 0 is an error too
    checked(py, py.detach(|| phaseshifts::free_atom(protons, charge, shells.as_deref(), &options))).map(FreeAtom)
}

/// Look up the default shells of an atom or ion.
///
/// Parameters
/// ----------
/// protons : int
///     Nuclear charge. The table covers elements 1 to 103.
/// charge : int, optional
///     Nuclear charge minus the number of electrons. The default is zero.
///
/// Returns
/// -------
/// list of tuple or None
///     Each tuple gives (n, l, electrons). A missing entry gives None.
///
/// Raises
/// ------
/// TypeError
///     If either argument is not an integer.
/// ValueError
///     If a number is masked.
///
/// Notes
/// -----
/// Use the list as a starting point for an excited atom. Move electrons
/// between shells while keeping the total fixed for the chosen charge.
///
/// References
/// ----------
/// NIST Atomic Spectra Database, ground configurations of neutral atoms
/// and positive ions. Negative ions use closed shells as in salts.
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> ps.configuration(3)
/// [(1, 0, 2.0), (2, 0, 1.0)]
/// >>> ps.configuration(3, 2) is None
/// True
#[pyfunction]
#[pyo3(signature = (protons, charge=0))]
fn configuration(
    #[pyo3(from_py_with = whole::protons)] protons: i64,
    #[pyo3(from_py_with = whole::charge)] charge: i64,
) -> Option<Vec<(u32, u32, f64)>> {
    Some(
        phaseshifts::configuration(protons.try_into().ok()?, charge.try_into().ok()?)?
            .iter()
            .map(|s| (s.n, s.l, s.electrons))
            .collect(),
    )
}

/// Place an atom in a repeating cell.
///
/// Parameters
/// ----------
/// position : array_like
///     Three Cartesian coordinates in the length unit passed to ``crystal``.
/// kind : int
///     Index in the list of atom types, starting at zero.
/// radius : float, optional
///     Sphere radius in the same unit, larger than the first radius of the
///     result. Zero asks for the default.
///
/// Raises
/// ------
/// ValueError
///     If the position has the wrong shape or the index is negative.
///
/// Notes
/// -----
/// Positions may lie outside the cell. The crystal calculation checks the
/// radius and the distance to periodic images.
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> ps.Site([0, 0, 0], kind=0).radius
/// 0.0
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
#[derive(Debug)]
struct Site {
    /// Cartesian coordinates in the input unit.
    position: Vector,
    /// Index in the atom list.
    kind: usize,
    /// Input radius, zero for automatic selection.
    radius: f64,
}

#[pymethods]
impl Site {
    #[new]
    #[pyo3(signature = (position, kind, radius=0.0), text_signature = "(position, kind, radius=0.0)")]
    fn new(
        position: &Bound<PyAny>,
        #[pyo3(from_py_with = whole::kind)] kind: i64,
        #[pyo3(from_py_with = number::radius)] radius: f64,
    ) -> PyResult<Self> {
        let x = numbers("position", position, &[Some(3)], 1.0)?;
        Ok(Site { position: [x[0], x[1], x[2]].into(), kind: count("kind", kind)?, radius })
    }

    fn __repr__(&self) -> String {
        format!("{self:?}")
    }
}

/// Values for the whole crystal or slab.
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
#[derive(Debug)]
struct Summary {
    /// The constant between the spheres which was subtracted, `mean` or `mean_density`.
    constant_hartree: f64,
    /// Mean of the Coulomb and exchange potential between the spheres.
    mean_hartree: f64,
    /// Mean Coulomb potential, and exchange potential of the mean density.
    mean_density_hartree: f64,
    /// Mean Coulomb potential between the spheres.
    coulomb_hartree: f64,
    /// Mean density between the spheres.
    density_per_bohr3: f64,
    /// Volume between the spheres of the cell. 0 for a slab with the constant of the bulk.
    volume_bohr3: f64,
    /// All neighbours up to this distance are included.
    cutoff_bohr: f64,
    /// Estimated error of the constant and potentials beyond 0.5 Bohr.
    ///
    /// Sum of the table, cutoff, integral, check and ends errors.
    error_hartree: f64,
    /// From the density tables.
    table_error_hartree: f64,
    /// From the neighbours.
    cutoff_error_hartree: f64,
    /// From the integral between the spheres.
    integral_error_hartree: f64,
    /// Difference of two calculations of the mean values.
    check_error_hartree: f64,
    /// From both ends of the tables.
    ends_error_hartree: f64,
    /// The same as `error_hartree`, for all radii.
    inner_error_hartree: f64,
    /// How well a slab agrees with its bulk, not a part of the error.
    slab_error_hartree: f64,
    /// Potential of an electron above a slab of ions minus the one below.
    dipole_hartree: f64,
    /// Upper bound on the distance to a sphere in a crystal.
    ///
    /// For a slab using the bulk constant, half the largest empty interval along the normal.
    gap_bohr: f64,
    /// Lattice vectors of the input, for a slab the third one is 0.
    cell_bohr: (Vector, Vector, Vector),
}

#[pymethods]
impl Summary {
    fn __repr__(&self) -> String {
        format!("{self:?}")
    }
}

/// Values for one sphere.
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
#[derive(Debug)]
struct Sphere {
    /// Cartesian site coordinates in Bohr.
    position_bohr: Vector,
    /// Radius used for scattering in Bohr.
    radius_bohr: f64,
    /// Nuclear charge.
    charge: f64,
    /// Potential at the radius, relative to the constant.
    step_hartree: f64,
    /// Coulomb potential at the radius, before the constant is subtracted.
    coulomb_hartree: f64,
    /// Density at the radius.
    density_per_bohr3: f64,
    /// Last radius of the density table which was used: it ends before noise.
    table_end_bohr: f64,
    /// Index in the atom list.
    kind: i32,
    /// First site of the same kind with the same potential, or the site itself.
    same_as: i32,
}

#[pymethods]
impl Sphere {
    fn __repr__(&self) -> String {
        format!("{self:?}")
    }
}

/// Radii and values inside one sphere, read-only NumPy arrays. The last radius is the muffin-tin radius.
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
struct Curves {
    /// Radial mesh in Bohr.
    r_bohr: Py<PyAny>,
    /// Potential energy of an electron relative to the constant between the spheres.
    v_hartree: Py<PyAny>,
    /// Its Coulomb part, before the constant is subtracted.
    coulomb_hartree: Py<PyAny>,
    /// Electron density in electrons per cubic Bohr.
    density_per_bohr3: Py<PyAny>,
}

/// Potentials and checks from ``crystal``, in Bohr and Hartree.
#[pyclass(frozen, module = "phaseshifts_core")]
struct Crystal(phaseshifts::Crystal);

impl Crystal {
    fn index(&self, site: i64) -> PyResult<usize> {
        let sites = self.0.spheres.len();
        let index = usize::try_from(site).ok().filter(|i| *i < sites);
        index.ok_or_else(|| PyIndexError::new_err(format!("there is no site {site}, only 0 to {}", sites - 1)))
    }
}

#[pymethods]
impl Crystal {
    /// Constant, cell geometry and error estimates.
    #[getter]
    fn summary(&self) -> Summary {
        let s = &self.0.summary;
        Summary {
            constant_hartree: s.constant,
            mean_hartree: s.mean,
            mean_density_hartree: s.mean_density,
            coulomb_hartree: s.coulomb,
            density_per_bohr3: s.density,
            volume_bohr3: s.volume,
            cutoff_bohr: s.cutoff,
            error_hartree: s.error,
            table_error_hartree: s.table_error,
            cutoff_error_hartree: s.cutoff_error,
            integral_error_hartree: s.integral_error,
            check_error_hartree: s.check_error,
            ends_error_hartree: s.ends_error,
            inner_error_hartree: s.inner_error,
            slab_error_hartree: s.slab_error,
            dipole_hartree: s.dipole,
            gap_bohr: s.gap,
            cell_bohr: s.cell.map(Vector::from).into(),
        }
    }

    /// One object for each site, in the order of the sites.
    #[getter]
    fn spheres(&self) -> Vec<Sphere> {
        let sphere = |s: &phaseshifts::Sphere| Sphere {
            position_bohr: s.position.into(),
            radius_bohr: s.radius,
            charge: s.charge,
            step_hartree: s.step,
            coulomb_hartree: s.coulomb,
            density_per_bohr3: s.density,
            table_end_bohr: s.table_end,
            kind: s.kind,
            same_as: s.same_as,
        };
        self.0.spheres.iter().map(sphere).collect()
    }

    /// Warning codes and messages, including repeats hidden by Python.
    #[getter]
    fn warnings(&self) -> BTreeMap<i32, String> {
        self.0.warnings().map(|warning| (warning as i32, text(warning))).collect()
    }

    /// Read the radial tables of one site.
    ///
    /// Parameters
    /// ----------
    /// site : int
    ///     Index in the site list, starting at zero.
    ///
    /// Returns
    /// -------
    /// Curves
    ///     Radii, shifted potential, unshifted Coulomb term and density.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If the site does not exist.
    ///
    /// Notes
    /// -----
    /// The last point lies at the sphere radius.
    ///
    /// Examples
    /// --------
    /// >>> import phaseshifts_core as ps
    /// >>> cell = [[0, 1.8, 1.8], [1.8, 0, 1.8], [1.8, 1.8, 0]]
    /// >>> cu = ps.crystal([ps.free_atom(29).atom()], cell,
    /// ...                 [ps.Site([0, 0, 0], 0)], length_unit="angstrom")
    /// >>> bool(cu.curves(0).r_bohr[-1] == cu.spheres[0].radius_bohr)
    /// True
    fn curves(&self, py: Python, #[pyo3(from_py_with = whole::site)] site: i64) -> PyResult<Curves> {
        let curves = self.0.curves(self.index(site)?);
        let new = |values: &[f64]| array(py, values.to_vec(), &[values.len()]);
        Ok(Curves {
            r_bohr: new(curves.r)?,
            v_hartree: new(curves.v)?,
            coulomb_hartree: new(curves.coulomb)?,
            density_per_bohr3: new(curves.density)?,
        })
    }

    /// Prepare one site for a phase calculation.
    ///
    /// Parameters
    /// ----------
    /// site : int
    ///     Index in the site list, starting at zero.
    ///
    /// Returns
    /// -------
    /// Potential
    ///     Spherical potential relative to the constant between spheres.
    ///
    /// Raises
    /// ------
    /// IndexError
    ///     If the site does not exist.
    /// PhaseShiftError
    ///     If the radial table fails the checks for scattering.
    ///
    /// Notes
    /// -----
    /// Use the same energy zero for the incident electron.
    ///
    /// Examples
    /// --------
    /// >>> import phaseshifts_core as ps
    /// >>> cell = [[0, 1.8, 1.8], [1.8, 0, 1.8], [1.8, 1.8, 0]]
    /// >>> cu = ps.crystal([ps.free_atom(29).atom()], cell,
    /// ...                 [ps.Site([0, 0, 0], 0)], length_unit="angstrom")
    /// >>> isinstance(cu.potential(0), ps.Potential)
    /// True
    fn potential(&self, py: Python, #[pyo3(from_py_with = whole::site)] site: i64) -> PyResult<Potential> {
        checked(py, self.0.potential(self.index(site)?)).map(Potential)
    }

    /// Convert vacuum energies to energies inside the crystal.
    ///
    /// Parameters
    /// ----------
    /// vacuum : array_like
    ///     One-dimensional list or array of electron energies in vacuum.
    /// energy_unit : {"hartree", "rydberg", "ev"}
    ///     Unit of the vacuum energies.
    ///
    /// Returns
    /// -------
    /// ndarray
    ///     Energies in Hartree relative to the constant between spheres.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the unit is unknown or the input is not one-dimensional.
    /// TypeError
    ///     If the unit is missing or the array contains complex numbers.
    ///
    /// Notes
    /// -----
    /// Subtract the constant only here. Pass the result to ``phases`` with
    /// ``energy_unit="hartree"``.
    ///
    /// Examples
    /// --------
    /// >>> import phaseshifts_core as ps
    /// >>> cell = [[0, 1.8, 1.8], [1.8, 0, 1.8], [1.8, 1.8, 0]]
    /// >>> cu = ps.crystal([ps.free_atom(29).atom()], cell,
    /// ...                 [ps.Site([0, 0, 0], 0)], length_unit="angstrom")
    /// >>> cu.energies_hartree([50, 100], energy_unit="ev").shape
    /// (2,)
    #[pyo3(signature = (vacuum, *, energy_unit=None), text_signature = "($self, vacuum, *, energy_unit)")]
    fn energies_hartree(&self, py: Python, vacuum: &Bound<PyAny>, energy_unit: Option<&str>) -> PyResult<Py<PyAny>> {
        let vacuum = numbers("vacuum", vacuum, &[None], choose("energy_unit", ENERGIES, energy_unit)?)?;
        array(py, vacuum.iter().map(|e| self.0.energy(*e)).collect(), &[vacuum.len()])
    }
}

/// Build spherical potentials for the sites of a crystal or slab.
///
/// Parameters
/// ----------
/// atoms : sequence of Atom
///     Density tables in the order used by the site indices.
/// cell : array_like
///     One Cartesian translation per row. Use shape (3, 3) for a crystal
///     or (2, 3) for a slab.
/// sites : sequence of Site
///     Positions, atom indices and radii in a neutral repeating cell.
/// length_unit : {"bohr", "angstrom"}
///     Unit of the cell vectors, site positions and site radii.
/// bulk : Crystal, optional
///     Bulk result for a slab. Match atom indices, inner radii and exchange.
/// exchange : float, optional
///     Local exchange factor for the scattered electron, from 0 to 1.5.
///     The default is 2/3. Slater exchange uses 1.
/// points : int, optional
///     Number of logarithmically spaced radii per site, from 7 to 1000000.
/// first_radius_bohr : float, optional
///     Positive starting radius in Bohr. Each input table must start
///     at or before this radius.
/// max_error_hartree : float, optional
///     Largest accepted estimate for the constant and outer potentials.
///     The default is 1e-5 Hartree. The range is 1e-12 to 1 Hartree.
///     Rounded density tables from other programs may need about 3e-3
///     Hartree. Check the units and the reported error before using them.
/// constant : {"mean", "mean_density"}, optional
///     Average the potential between spheres or evaluate its exchange
///     term at the average density.
/// slab : {"bulk", "planes"}, optional
///     Take the constant from the bulk or average between the outer
///     planes that touch the spheres. Use the latter for a single layer.
/// allow_overlap : bool, optional
///     Accept overlap with a warning. A sphere cannot contain another centre.
///
/// Returns
/// -------
/// Crystal
///     Potentials relative to the constant, site data, checks and warnings.
///
/// Raises
/// ------
/// PhaseShiftError
///     If the cell is invalid, the bulk does not fit or the error is too large.
/// ValueError
///     If units, array shapes or option names are invalid.
///
/// Warns
/// -----
/// PhaseShiftWarning
///     If the geometry, units or numerical estimates need attention.
///
/// Notes
/// -----
/// The density is a sum of free atom densities. Charge cannot move between
/// sites. Check the bulk cell by hand. A small slab error can miss a wrong
/// layer spacing, especially for atoms with few electrons.
///
/// References
/// ----------
/// L. F. Mattheiss, Phys. Rev. 133, A1399 (1964).
/// W. Kohn and L. J. Sham, Phys. Rev. 140, A1133 (1965).
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> cu = ps.free_atom(29).atom()
/// >>> cell = [[0, 1.8, 1.8], [1.8, 0, 1.8], [1.8, 1.8, 0]]
/// >>> solid = ps.crystal([cu], cell, [ps.Site([0, 0, 0], 0)],
/// ...                    length_unit="angstrom")
/// >>> solid.spheres[0].kind
/// 0
#[pyfunction]
#[pyo3(
    signature = (
        atoms, cell, sites, *, length_unit=None, bulk=None, exchange=CrystalOptions::default().exchange,
        points=CrystalOptions::default().points as i64, first_radius_bohr=CrystalOptions::default().first_radius,
        max_error_hartree=CrystalOptions::default().max_error, constant="mean", slab="bulk", allow_overlap=false
    ),
    text_signature = "(atoms, cell, sites, *, length_unit, bulk=None, exchange=0.6666666666666666, points=600, \
        first_radius_bohr=1e-05, max_error_hartree=1e-05, constant='mean', slab='bulk', allow_overlap=False)"
)]
#[allow(clippy::too_many_arguments)]
fn crystal(
    py: Python,
    atoms: &Bound<PyAny>,
    cell: &Bound<PyAny>,
    sites: &Bound<PyAny>,
    length_unit: Option<&str>,
    bulk: Option<PyRef<Crystal>>,
    #[pyo3(from_py_with = number::exchange)] exchange: f64,
    #[pyo3(from_py_with = whole::points)] points: i64,
    #[pyo3(from_py_with = number::first_radius_bohr)] first_radius_bohr: f64,
    #[pyo3(from_py_with = number::max_error_hartree)] max_error_hartree: f64,
    constant: &str,
    slab: &str,
    allow_overlap: bool,
) -> PyResult<Crystal> {
    let bohr = choose("length_unit", LENGTHS, length_unit)?;
    let constants = [("mean", Constant::Mean), ("mean_density", Constant::MeanDensity)];
    let slabs = [("bulk", SlabConstant::Bulk), ("planes", SlabConstant::Planes)];
    let options = CrystalOptions {
        exchange,
        points: count("points", points)?,
        first_radius: first_radius_bohr,
        max_error: max_error_hartree,
        constant: choose("constant", &constants, Some(constant))?,
        slab: choose("slab", &slabs, Some(slab))?,
        allow_overlap,
    };
    let atoms = objects::<Atom>("atoms", atoms)?;
    let sites = objects::<Site>("sites", sites)?;
    // a copy of an atom needs less than 64 numbers for each point of its table
    reserve::<[f64; 64]>(&mut vec![], atoms.iter().fold(0, |sum, atom| atom.points.saturating_add(sum)))?;
    let atoms: Vec<_> = atoms.iter().map(|atom| atom.atom.clone()).collect();
    let cell = numbers("cell", cell, &[None, Some(3)], bohr)?;
    let cell: Vec<_> = cell.chunks_exact(3).map(|x| [x[0], x[1], x[2]]).collect();
    let site = |site: &PyRef<Site>| phaseshifts::Site {
        position: <[f64; 3]>::from(site.position).map(|x| x / bohr),
        radius: site.radius / bohr,
        kind: u32::try_from(site.kind).unwrap_or(u32::MAX), // never a kind which exists
    };
    let sites: Vec<_> = sites.iter().map(site).collect();
    let bulk = bulk.as_ref().map(|bulk| &bulk.0);
    let result = checked(py, py.detach(|| phaseshifts::crystal(&atoms, &cell, &sites, &options, bulk)))?;
    for warning in result.warnings() {
        let object = PhaseShiftWarning::new_err(text(warning)).into_value(py);
        object.bind(py).setattr("code", warning as i32)?;
        py.import("warnings")?.call_method1("warn", (object,))?; // from the line which calls this function
    }
    Ok(Crystal(result))
}

/// Prepare a radial potential for one scattering sphere.
///
/// Parameters
/// ----------
/// r : array_like
///     At least seven increasing, positive radii in one dimension.
/// v : array_like
///     Electron potential energy at each radius relative to the constant
///     between spheres. Attraction is negative.
/// radius : float
///     Cutoff above the first radius and at most the last by default.
/// charge : float
///     Nuclear charge Z if V tends to -Z/r in atomic units. Use zero
///     for a potential finite at the origin.
/// length_unit : {"bohr", "angstrom"}
///     Unit of both the mesh and cutoff radius.
/// energy_unit : {"hartree", "rydberg", "ev"}
///     Unit of the potential.
/// extend : bool, optional
///     Allow the last spline segment to extend by up to one mesh interval.
///
/// Raises
/// ------
/// PhaseShiftError
///     If the mesh, charge or cutoff is inconsistent.
/// ValueError
///     If array shapes or units are invalid.
///
/// Notes
/// -----
/// Continue the same smooth curve even beyond the cutoff. The solver
/// sets the exterior potential to zero after interpolation.
///
/// References
/// ----------
/// F. Salvat et al., Computer Physics Communications 90, 151 (1995).
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> well = ps.Potential(range(1, 8), [-0.1] * 7, 7, charge=0,
/// ...                     length_unit="bohr", energy_unit="hartree")
#[pyclass(frozen, module = "phaseshifts_core")]
struct Potential(phaseshifts::Potential);

#[pymethods]
impl Potential {
    #[new]
    #[pyo3(
        signature = (r, v, radius, *, charge, length_unit=None, energy_unit=None, extend=false),
        text_signature = "(r, v, radius, *, charge, length_unit, energy_unit, extend=False)"
    )]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python,
        r: &Bound<PyAny>,
        v: &Bound<PyAny>,
        #[pyo3(from_py_with = number::radius)] radius: f64,
        #[pyo3(from_py_with = number::charge)] charge: f64,
        length_unit: Option<&str>,
        energy_unit: Option<&str>,
        extend: bool,
    ) -> PyResult<Self> {
        let bohr = choose("length_unit", LENGTHS, length_unit)?;
        let hartree = choose("energy_unit", ENERGIES, energy_unit)?;
        let r = numbers("r", r, &[None], bohr)?;
        let v = numbers("v", v, &[Some(r.len())], hartree)?;
        checked(py, phaseshifts::Potential::new(&r, &v, charge, radius / bohr, extend)).map(Potential)
    }
}

/// Read-only phase tables with one row per energy and one column per l.
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
struct Phases {
    /// The energies of the rows, counted from the constant between the spheres.
    energies_hartree: Py<PyAny>,
    /// Largest orbital angular momentum index included.
    l_max: usize,
    /// Phase for j = l + 1/2, between -pi/2 and pi/2.
    up_rad: Py<PyAny>,
    /// Phase for j = l - 1/2, the value nearest to `up_rad`, and equal to it for l = 0.
    down_rad: Py<PyAny>,
    /// One phase for both spins, half of the angle of the average S of exp(2i phase).
    mean_rad: Py<PyAny>,
    /// Absolute value of S, 1 for equal phases. If it is clearly smaller, use both phases.
    coherence: Py<PyAny>,
    /// Limit of the numerical error of the phases without the interpolation of the potential.
    error_rad: Py<PyAny>,
    /// Estimated effect of the interpolation of the potential on the phases.
    mesh_error_rad: Py<PyAny>,
}

impl Phases {
    fn new(py: Python, energies: Vec<f64>, l_max: usize, table: &[Phase]) -> PyResult<Self> {
        let shape = [energies.len(), l_max + 1];
        let part = |value: fn(&Phase) -> f64| array(py, table.iter().map(value).collect(), &shape);
        Ok(Phases {
            energies_hartree: array(py, energies, &shape[..1])?,
            l_max,
            up_rad: part(|p| p.up)?,
            down_rad: part(|p| p.down)?,
            mean_rad: part(|p| p.mean)?,
            coherence: part(|p| p.coherence)?,
            error_rad: part(|p| p.error)?,
            mesh_error_rad: part(|p| p.mesh_error)?,
        })
    }
}

/// Calculate phase shifts in radians for one scattering sphere.
///
/// Parameters
/// ----------
/// potential : Potential
///     Electron potential energy relative to the constant between spheres.
/// energies : array_like
///     Positive energies above that constant in a one-dimensional array.
///     Exclude rest energy. Use ``Crystal.energies_hartree`` for vacuum inputs.
/// l_max : int
///     Highest orbital angular momentum index, from 0 to 100 inclusive.
/// energy_unit : {"hartree", "rydberg", "ev"}
///     Unit of the input energies.
/// speed_of_light : float, optional
///     Speed in atomic units, larger than the absolute nuclear charge.
/// relativistic_outside : bool, optional
///     Use the relativistic wave number outside the sphere. False matches
///     the exterior slope to a Schrödinger wave.
/// tolerance : float, optional
///     Relative size of neglected series terms, from 1e-15 to 1e-3.
///
/// Returns
/// -------
/// Phases
///     One row per energy and one column per l, including zero.
///
/// Raises
/// ------
/// PhaseShiftError
///     If an energy, the angular momentum or a solver option is out of range.
/// ValueError
///     If the energies have the wrong shape or the unit is unknown.
///
/// Notes
/// -----
/// A phase is defined up to multiples of pi. Use ``make_continuous`` for
/// a dense energy scan. Check coherence before using a single mean phase.
///
/// References
/// ----------
/// P. Strange, Relativistic Quantum Mechanics (1998).
/// J. B. Pendry, Low Energy Electron Diffraction (1974).
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> well = ps.Potential(range(1, 8), [-0.1] * 7, 7, charge=0,
/// ...                     length_unit="bohr", energy_unit="hartree")
/// >>> ps.phases(well, [1, 2], 3, energy_unit="hartree").mean_rad.shape
/// (2, 4)
#[pyfunction]
#[pyo3(
    signature = (
        potential, energies, l_max, *, energy_unit=None, speed_of_light=Options::default().speed_of_light,
        relativistic_outside=true, tolerance=Options::default().tolerance
    ),
    text_signature = "(potential, energies, l_max, *, energy_unit, speed_of_light=137.035999177, \
        relativistic_outside=True, tolerance=1e-13)"
)]
#[allow(clippy::too_many_arguments)]
fn phases(
    py: Python,
    potential: &Potential,
    energies: &Bound<PyAny>,
    #[pyo3(from_py_with = whole::l_max)] l_max: i64,
    energy_unit: Option<&str>,
    #[pyo3(from_py_with = number::speed_of_light)] speed_of_light: f64,
    relativistic_outside: bool,
    #[pyo3(from_py_with = number::tolerance)] tolerance: f64,
) -> PyResult<Phases> {
    let hartree = choose("energy_unit", ENERGIES, energy_unit)?;
    let energies = numbers("energies", energies, &[None], hartree)?;
    let l_max = count("l_max", l_max)?;
    let options = Options { speed_of_light, relativistic_outside, tolerance };
    reserve::<Phase>(&mut vec![], energies.len().saturating_mul(l_max.min(L_LIMIT) + 1))?;
    let run = |energies: &[f64]| phaseshifts::phases(&potential.0, energies, l_max, &options);
    // the core does not say which energy is wrong
    let find = |error| {
        let about_energy = matches!(error, Error::Energy | Error::EnergyRange);
        let first = energies.iter().position(|e| about_energy && run(&[*e]).err() == Some(error));
        Fault { which: [first.map_or(-1, |i| i as i32), -1], ..error.into() }
    };
    let table = checked(py, py.detach(|| run(&energies).map_err(find)))?;
    Phases::new(py, energies, l_max, &table)
}

/// Unwrap each phase curve by adding multiples of pi.
///
/// Parameters
/// ----------
/// phases : Phases
///     Result on a strictly increasing grid of closely spaced energies.
///
/// Returns
/// -------
/// curves : Phases
///     A new table. Each curve starts at its original first value.
/// largest_change : float
///     Largest remaining step in radians across all curves.
///
/// Raises
/// ------
/// PhaseShiftError
///     If energies do not increase.
/// ValueError
///     If a modified array has the wrong shape or contains nonfinite values.
///
/// Notes
/// -----
/// The two spin channels and their mean are unwrapped separately.
/// If the largest step is near pi/2, repeat with closer energies. A narrow
/// resonance can also fall entirely between two samples.
///
/// References
/// ----------
/// J. B. Pendry, Low Energy Electron Diffraction (1974), for the phase convention.
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> well = ps.Potential(range(1, 8), [-0.1] * 7, 7, charge=0,
/// ...                     length_unit="bohr", energy_unit="hartree")
/// >>> table = ps.phases(well, [1, 1.01], 2, energy_unit="hartree")
/// >>> curves, change = ps.make_continuous(table)
/// >>> change < 0.1
/// True
#[pyfunction]
fn make_continuous(py: Python, phases: &Phases) -> PyResult<(Phases, f64)> {
    let finite = |name, values: &Py<PyAny>, shape: &[Option<usize>]| {
        let values = numbers(name, values.bind(py), shape, 1.0)?;
        let good = values.iter().all(|x| x.is_finite());
        good.then_some(values).ok_or_else(|| PyValueError::new_err(format!("{name} has a value which is not finite")))
    };
    let energies = finite("energies_hartree", &phases.energies_hartree, &[None])?;
    let shape = [Some(energies.len()), Some(phases.l_max + 1)];
    let part = |name, values| finite(name, values, &shape);
    let (up, down) = (part("up_rad", &phases.up_rad)?, part("down_rad", &phases.down_rad)?);
    let (mean, coherence) = (part("mean_rad", &phases.mean_rad)?, part("coherence", &phases.coherence)?);
    let (error, mesh_error) = (part("error_rad", &phases.error_rad)?, part("mesh_error_rad", &phases.mesh_error_rad)?);
    let phase = |i| Phase {
        up: up[i],
        down: down[i],
        mean: mean[i],
        coherence: coherence[i],
        error: error[i],
        mesh_error: mesh_error[i],
    };
    let mut table: Vec<Phase> = (0..up.len()).map(phase).collect();
    let change = checked(py, phaseshifts::make_continuous(&mut table, &energies, phases.l_max))?;
    Ok((Phases::new(py, energies, phases.l_max, &table)?, change))
}

pyo3::create_exception!(
    phaseshifts_core,
    SurfaceError,
    PyValueError,
    "There are no tables. `code`: the reason as a word. `stage`: input, bulk, slab, atom or phase. `ids`: the rows \
    which it is about, B0 is the first bulk row and O0 the first overlayer row. `core`: number of the error of the \
    core, or None. `forbidden`: the spheres overlap, the structure is not allowed and nothing went wrong."
);

/// Makes the Python exception from a failure of the job.
fn refused(py: Python, failure: FailureV1) -> PyErr {
    let error = SurfaceError::new_err(failure.message.clone());
    let set = |object: &Bound<PyAny>| {
        object.setattr("code", failure.code)?;
        object.setattr("stage", failure.stage)?;
        object.setattr("ids", PyTuple::new(py, &failure.ids)?)?;
        object.setattr("core", failure.core)?;
        object.setattr("forbidden", failure.forbidden())
    };
    set(error.value(py)).err().unwrap_or(error)
}

fn unsigned(name: &str, given: i64) -> PyResult<u32> {
    u32::try_from(given).map_err(|_| PyValueError::new_err(format!("{name} must not be negative or above 2**32 - 1")))
}

/// Rows of (label, z, position in Å, radius in Å).
fn surface_sites(name: &str, given: &Bound<PyAny>) -> PyResult<Vec<SiteV1>> {
    let (py, mut sites) = (given.py(), vec![]);
    reserve(&mut sites, named(py, name, given.len())?)?;
    for row in named(py, name, given.try_iter())? {
        type Row<'py> = (String, Bound<'py, PyAny>, Bound<'py, PyAny>, Bound<'py, PyAny>);
        let (label, z, position, radius): Row = named(py, name, row?.extract())?;
        let position = numbers("position", &position, &[Some(3)], 1.0)?;
        reserve(&mut sites, 1)?;
        sites.push(SiteV1 {
            label,
            z: unsigned("protons", whole::protons(&z)?)?,
            position: [position[0], position[1], position[2]],
            radius: number::radius(&radius)?,
        });
    }
    Ok(sites)
}

/// The tables of one trial of a `Surface`.
#[pyclass(frozen, get_all, module = "phaseshifts_core")]
struct SurfaceTables {
    /// The request with the positions of this trial, the canonical bytes `PSQ1` (Å, eV, Hartree).
    request: Py<PyBytes>,
    /// The canonical bytes `PSR1`, the same as from Rust, C and WebAssembly (Å, eV, Hartree, radian).
    response: Py<PyBytes>,
    /// Constant between the spheres of the bulk in Hartree.
    constant_hartree: f64,
    /// Energies inside in Hartree, one more below and one above the requested ones.
    energies_hartree: Py<PyAny>,
    /// A `Phases` for each row, phases in radian: the bulk rows, then the overlayer rows.
    sites: Py<PyTuple>,
    /// Sum of the warning numbers of the core for the bulk crystal, 0 without a warning.
    bulk_warnings: u32,
    /// The same sum for the slab of this trial.
    slab_warnings: u32,
}

/// One surface, ready for trials: phase shifts from the positions of its atoms.
///
/// Parameters
/// ----------
/// a_angstrom : array_like
///     Three rows: a1 and a2 in the surface plane (z = 0) and a3 into the bulk
///     (z < 0, x and y are free), in Å.
/// bulk, overlayer : sequence of (label, protons, position, radius)
///     The atoms of one bulk cell and of one cell of the superstructure above
///     it. Positions are cartesian in Å, radius is the muffin-tin radius in Å.
/// repeats : int
///     Number of copies of the bulk atoms along a3 below the overlayer.
/// start_ev, step_ev : float
///     First energy and difference of two energies in eV against the vacuum.
/// count : int
///     Number of energies, 2 to 1000.
/// vr_ev : float
///     Real part of the inner potential in eV. The energy inside is E - vr.
/// l_max : int
///     Highest orbital angular momentum of the tables.
/// superstructure : ((int, int), (int, int)), optional
///     b1 = m11 a1 + m12 a2 and b2 = m21 a1 + m22 a2 of the overlayer.
/// constant_hartree : float, optional
///     Constant between the spheres of the bulk in Hartree. Without it, it is
///     calculated. A given one must have the bits of the calculated one.
///
/// Raises
/// ------
/// TypeError
///     If an argument has the wrong type.
/// ValueError
///     If an argument cannot be converted, such as a wrong shape or a negative
///     number of repeats.
/// SurfaceError
///     If the input is refused or a calculation fails. It is a subclass of
///     ValueError. Three warnings of the core stop a calculation, with the code
///     "slab_not_bulk", "thin_slab" or "inner_error". With several of them the
///     code is the first one in this order and the message has all of them, so
///     the code alone does not say all that is wrong. All other warnings are
///     numbers in the tables.
///
/// Notes
/// -----
/// The constants are those of CLEED: 27.2113962 eV in one Hartree and
/// 0.529177249 Å in one Bohr. They differ a little from those of the other
/// functions of this package. Recomputing phases follows the geometry of frozen
/// atomic densities and can lower R without improving the true structure,
/// because it neither relaxes bonding charge nor measures the error of the
/// potential model.
///
/// Examples
/// --------
/// >>> import phaseshifts_core as ps
/// >>> surface = ps.Surface(
/// ...     a_angstrom=[[2.9, 0, 0], [0, 2.7, 0], [0, 0, -2.54]],
/// ...     bulk=[("Al", 13, (0, 0, 0), 1.15)],
/// ...     overlayer=[("Al", 13, (0, 0, 2.54), 1.16), ("Ni", 28, (0, 0, 4.95), 1.1),
/// ...                ("O", 8, (0, 0, 6.95), 0.8)],
/// ...     repeats=3, start_ev=40, step_ev=10, count=2, vr_ev=-9, l_max=2)
/// >>> surface.evaluate([[0, 0, 2.54], [0, 0, 4.95], [0, 0, 6.97]]).sites[1].up_rad.shape
/// (4, 3)
#[pyclass(frozen, module = "phaseshifts_core")]
struct Surface(PreparedV1);

#[pymethods]
impl Surface {
    #[new]
    #[pyo3(signature = (
        *, a_angstrom, bulk, overlayer, repeats, start_ev, step_ev, count, vr_ev, l_max,
        superstructure=[[1, 0], [0, 1]], constant_hartree=None
    ), text_signature = "(*, a_angstrom, bulk, overlayer, repeats, start_ev, step_ev, count, vr_ev, l_max, \
        superstructure=((1, 0), (0, 1)), constant_hartree=None)"
    )]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python,
        a_angstrom: &Bound<PyAny>,
        bulk: &Bound<PyAny>,
        overlayer: &Bound<PyAny>,
        repeats: i64,
        start_ev: f64,
        step_ev: f64,
        count: i64,
        vr_ev: f64,
        l_max: i64,
        superstructure: [[i32; 2]; 2],
        constant_hartree: Option<f64>,
    ) -> PyResult<Self> {
        let a = numbers("a_angstrom", a_angstrom, &[Some(3), Some(3)], 1.0)?;
        let request = RequestV1 {
            a: std::array::from_fn(|i| std::array::from_fn(|x| a[3 * i + x])),
            superstructure,
            repeats: unsigned("repeats", repeats)?,
            bulk: surface_sites("bulk", bulk)?,
            overlayer: surface_sites("overlayer", overlayer)?,
            energies: EnergiesV1 { start: start_ev, step: step_ev, count: unsigned("count", count)?, vr: vr_ev },
            l_max: unsigned("l_max", l_max)?,
            constant: constant_hartree,
        };
        let prepared = py.detach(|| match request.constant {
            Some(_) => prepare(&request),
            None => prepare(&seal(&request)?),
        });
        prepared.map(Surface).map_err(|failure| refused(py, failure))
    }

    /// The sealed request with the start positions, the canonical bytes `PSQ1` (Å, eV, Hartree).
    #[getter]
    fn request<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &encode_request(self.0.request()))
    }

    /// Constant between the spheres of the bulk in Hartree.
    #[getter]
    fn constant_hartree(&self) -> Option<f64> {
        self.0.request().constant
    }

    /// The tables of one trial. Nothing is kept from one call to the next one.
    ///
    /// Parameters
    /// ----------
    /// positions_angstrom : array_like
    ///     Cartesian position of each overlayer row in Å, shape (rows, 3).
    ///
    /// Raises
    /// ------
    /// SurfaceError
    ///     With `forbidden` set if the spheres of this trial overlap. With the
    ///     code of a warning which stops, see the class, without `forbidden`.
    fn evaluate(&self, py: Python, positions_angstrom: &Bound<PyAny>) -> PyResult<SurfaceTables> {
        let flat = numbers("positions_angstrom", positions_angstrom, &[None, Some(3)], 1.0)?;
        let positions: Vec<[f64; 3]> = flat.chunks_exact(3).map(|p| [p[0], p[1], p[2]]).collect();
        let done = py.detach(|| {
            let tables = self.0.evaluate(&positions)?;
            Ok((encode_response(&tables), tables))
        });
        let (bytes, tables) = done.map_err(|failure| refused(py, failure))?;
        let l_max = tables.request.l_max as usize;
        let sites: Vec<Phases> = tables
            .sites
            .iter()
            .map(|site| Phases::new(py, tables.energies.clone(), l_max, &site.phases))
            .collect::<PyResult<_>>()?;
        Ok(SurfaceTables {
            request: PyBytes::new(py, &encode_request(&tables.request)).unbind(),
            response: PyBytes::new(py, &bytes).unbind(),
            constant_hartree: tables.constant,
            energies_hartree: array(py, tables.energies.clone(), &[tables.energies.len()])?,
            sites: PyTuple::new(py, sites)?.unbind(),
            bulk_warnings: tables.bulk_warnings,
            slab_warnings: tables.slab_warnings,
        })
    }
}

/// Calculate single-site scattering for low-energy electron diffraction.
///
/// Use ``free_atom`` for the electron density, ``crystal`` for the spherical
/// potentials and ``phases`` for the phase shifts. Supply units for lengths
/// and energies. Results use Bohr, Hartree and radians.
#[pymodule]
mod phaseshifts_core {
    #[pymodule_export]
    use super::{
        configuration, crystal, free_atom, make_continuous, phases, Atom, AtomSummary, Crystal, Curves, FreeAtom,
        Level, PhaseShiftError, PhaseShiftWarning, Phases, Potential, Site, Sphere, Summary, Surface, SurfaceError,
        SurfaceTables,
    };
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Without a real shortage of memory.
    #[test]
    fn missing_memory_is_a_memory_error() {
        Python::initialize();
        Python::attach(|py| {
            let raised = |error| checked::<()>(py, Err(error)).unwrap_err();
            let memory = raised(Error::Memory);
            assert!(memory.get_type(py).is(py.get_type::<PyMemoryError>()));
            assert_eq!(memory.value(py).to_string(), Error::Memory.to_string());
            assert!(raised(Error::Site).get_type(py).is(py.get_type::<PhaseShiftError>()));
        });
    }
}
