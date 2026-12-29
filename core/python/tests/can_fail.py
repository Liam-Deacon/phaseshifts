"""Proves that each test can fail: makes one change in a copy of the bindings and expects that the test
fails. Exit status 0 if all do. Needs maturin, and the results of tests/interfaces/check.sh for the bits.
python3 python/tests/can_fail.py folder-for-the-copy python [first last]"""
import glob, os, shutil, subprocess, sys

BITS, LIB = 'bits', 'python/src/lib.rs'
CHANGES = [  # test, old text, new text
    ('', 'Dirac', 'Dirac'),  # nothing changed: must pass
    (BITS, 'Dirac', 'Dirac'),
    # units
    ('Units', '0.529177210544', '0.52917721067'),
    ('Units', '27.211386245981', '27.21138602'),
    ('Units', '("rydberg", 2.0)', '("rydberg", 0.5)'),
    ('Units', '.unwrap()) / unit)', '.unwrap()) * unit)'),
    ('Units', '1.0 / (bohr * bohr * bohr)', '1.0 / (bohr * bohr)'),
    ('Units', '1.0 / (bohr * bohr * bohr)', 'bohr * bohr * bohr'),
    ('Units', '(site.position).map(|x| x / bohr)', '(site.position)'),
    ('Units', 'site.radius / bohr', 'site.radius'),
    ('Units', 'charge, radius / bohr, extend', 'charge, radius, extend'),
    ('Units', 'self.0.energy(*e)', '*e'),
    ('Units', 'let Some(given) = given else {', 'let given = given.unwrap_or(choices[0].0); if false {'),
    # axes, indices and names
    ('Arrays', '[x[0], x[1], x[2]]).collect();', '[x[0], x[1], x[2]]).collect(); let cell = [0, 1, 2].map(|k| [cell[0][k], cell[1][k], cell[2][k]]);'),
    ('Interface', '"reshape", (shape,))?', '"reshape", (shape.iter().rev().copied().collect::<Vec<_>>(),))?.call_method0("transpose")?'),
    ('Interface', '.filter(|i| *i < sites)', '.filter(|i| *i <= sites)'),
    ('Interface', 'self.0.curves(self.index(site)?)', 'self.0.curves(self.index(site)? * 0)'),
    ('Interface', 'self.0.potential(self.index(site)?)', 'self.0.potential(self.index(site)? * 0)'),
    (BITS, 'v_hartree: new(curves.v)?', 'v_hartree: new(curves.coulomb)?'),
    (BITS, 'down_rad: part(|p| p.down)?', 'down_rad: part(|p| p.up)?'),
    (BITS, 'mean_density_hartree: s.mean_density', 'mean_density_hartree: s.mean'),
    ('Interface', '("hartree_fock", AtomModel::HartreeFock)', '("hartree_fock", AtomModel::Relativistic)'),
    (BITS, 'inner_error_hartree: s.inner_error', 'inner_error_hartree: s.error'),
    (BITS, '("mean_density", Constant::MeanDensity)', '("mean_density", Constant::Mean)'),
    (BITS, 'bulk.as_ref().map(|bulk| &bulk.0)', 'bulk.as_ref().map(|bulk| &bulk.0).filter(|_| false)'),
    ('Interface', 'mean: mean[i],', 'mean: up[i],'),
    ('Interface', '&table)?, change))', '&table)?, 0.0 * change))'),
    ('Interface', 'tolerance=1e-13)"', 'tolerance=1e-12)"'),
    ('Interface', 'speed_of_light, relativistic_outside, tolerance };', 'speed_of_light, relativistic_outside: relativistic_outside || true, tolerance };'),
    ('Interface', 'radius / bohr, extend)', 'radius / bohr, false)'),
    ('Interface', '"warn", (object,))', '"warn", (object, py.None(), 2))'),
    ('Interface', '"code", warning as i32', '"code", 0'),
    ('Interface', 'x.is_finite()', '!x.is_infinite()'),
    # errors
    ('Errors', 'fault.error as i32', 'fault.error as i32 + 1'),
    ('Errors', 'filter(|i| *i >= 0)', 'filter(|i| *i > 0)'),
    ('Errors', '"value", fault.value', '"value", 0.0'),
    ('Errors', '"same_kind"))', '"unsafe"))'),
    ('Errors', 'u32::try_from(site.kind).unwrap_or(u32::MAX)', 'site.kind as u32'),
    ('Errors', '|| !shape.iter().zip(&found).all(fits)', '|| shape.iter().zip(&found).all(fits) && false'),
    # free atoms
    (BITS, 'coulomb_hartree: s.hartree', 'coulomb_hartree: s.nuclear'),
    (BITS, 'total_error_hartree: s.total_error', 'total_error_hartree: s.level_error'),
    (BITS, 'two_j: x.two_j', 'two_j: 2 * x.l + 1'),
    (BITS, '("local", AtomModel::Local)', '("local", AtomModel::Relativistic)'),
    (BITS, 'l: whole(x[1]), electrons', 'l: whole(x[1]).min(2), electrons'),
    ('Interface', 'map(|x| (x[0], x[1])),', 'map(|x| (x[0], 1.01 * x[1])),'),
    ('Interface', '("exchange_only", AtomModel::ExchangeOnly)', '("exchange_only", AtomModel::Relativistic)'),
    ('Interface', 'checked(py, self.0.atom())?', 'checked(py, phaseshifts::Atom::new(&self.0.r[1..], &self.0.density[1..], self.0.summary.charge, self.0.summary.electrons))?'),
    ('Interface', "step=0.0125, max", "step=0.0124, max"),
    ('Errors', 'x as u32 } else { u32::MAX }', 'x as u32 } else { x as u32 }'),
    ('Errors', 'u32::try_from(protons).unwrap_or(0)', 'protons as u32'),
    ('Errors', '#[pyo3(from_py_with = number::step)] step: f64', 'step: f64'),
    ('Errors', '36, 37 and 43, a length', '36 and 37, a length'),
    ('Threads', 'py.detach(|| phaseshifts::free_atom(protons, charge, shells.as_deref(), &options))', 'phaseshifts::free_atom(protons, charge, shells.as_deref(), &options)'),
    # memory and threads
    ('Arrays', '?.call_method0("copy")?;', '?;'),
    ('Arrays', '"writeable", false', '"writeable", true'),
    ('Arrays', 'type Vector = (f64, f64, f64);', 'type Vector = [f64; 3];'),
    ('Arrays', '(masks,))?.is_truthy()?', '(masks,))?.is_none()'),
    ('Arrays', 'if shape.len() > 1 {', 'if false {'),
    ('Arrays', '(given,))?.is_truthy()? {', '(given,))?.is_none() {'),
    ('Memory', '    let array = py.import("numpy")?.call_method1("array"', '    std::mem::forget(py.import("numpy")?.call_method1("zeros", (1,))?); let array = py.import("numpy")?.call_method1("array"'),
    ('Memory', '    Ok(values)', '    std::mem::forget(values.clone()); Ok(values)'),
    ('Errors', 'fault.error == Error::Memory', 'false'),
    ('Errors', 'reserve(&mut list, named(py, name, given.len())?)?;', 'list.reserve(given.len()?);'),
    ('Errors', 'ElectronsRadial => TABLE_UNITS', 'ElectronsRadial => ""'),
    ('Errors', 'warning == Warning::AtomSize', 'false'),
    ('Errors', '(exchange: 0 to 1.5', '(exchange: 0 to 1'),
    ('Errors', 'factor alpha, 0 to 1.5, for example 2/3 (Kohn and Sham) or 1 (Slater).\n/// points', 'factor alpha, 0 to 1.\n/// points'),
    ('Errors', 'factor alpha, 0 to 1.5, for example 2/3 (Kohn and Sham) or 1 (Slater). Not', 'factor alpha, 0 to 1. Not'),
    ('Errors', 'about_energy && run', 'false && run'),
    ('Errors', 'error.is_instance_of::<PyTypeError>(py)', 'false'),
    ('Errors', 'if complex { error }', 'if false { error }'),
    ('Errors', 'a number of neighbours for', 'or'),
    ('Threads', 'py.detach(|| phaseshifts::crystal(&atoms, &cell, &sites, &options, bulk))', 'phaseshifts::crystal(&atoms, &cell, &sites, &options, bulk)'),
    ('Threads', 'py.detach(|| run(&energies).map_err(find))', 'run(&energies).map_err(find)'),
]

here = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
interfaces = os.path.join(os.environ.get('CARGO_TARGET_DIR', os.path.join(here, 'target')), 'interfaces')
copy = os.path.join(os.path.abspath(sys.argv[1]), 'phaseshifts-python-can-fail')
shutil.rmtree(copy, ignore_errors=True)
shutil.copytree(here, copy, ignore=shutil.ignore_patterns('.git', 'target'))
os.environ['CARGO_TARGET_DIR'] = build = copy + '-build'  # never mixed with the normal build
python = os.path.join(copy, 'environment', 'bin', 'python')
subprocess.run([sys.argv[2], '-m', 'venv', os.path.join(copy, 'environment')], check=True)
subprocess.run([python, '-m', 'pip', 'install', '--quiet', '--no-cache-dir', 'numpy'], check=True)


def run(*command):
    done = subprocess.run(command, cwd='/', capture_output=True, text=True)
    return done.returncode, done.stdout, done.stderr


first, last = (int(x) for x in sys.argv[3:5]) if len(sys.argv) > 4 else (1, len(CHANGES))
bad = 0
for number, (test, old, new) in list(enumerate(CHANGES, 1))[first - 1:last]:
    text = open(os.path.join(here, LIB)).read()
    same = old == new
    assert same or text.count(old) == 1, (old, text.count(old))
    with open(os.path.join(copy, LIB), 'w') as f:
        f.write(text.replace(old, new))
    wheels = os.path.join(copy, 'wheels')
    shutil.rmtree(wheels, ignore_errors=True)
    code, _, errors = run('maturin', 'build', '--manifest-path', os.path.join(copy, 'python/Cargo.toml'), '--out', wheels)
    assert code == 0, errors  # a change which cannot be compiled proves nothing
    code, _, errors = run(python, '-m', 'pip', 'install', '--force-reinstall', '--no-deps', *glob.glob(wheels + '/*.whl'))
    assert code == 0, errors
    if test == BITS:
        rust = os.path.join(interfaces, 'rust.txt')
        script, folder = os.path.join(here, 'python/tests/bits.py'), os.path.join(here, 'tests/reference')
        code, output, errors = run(python, '-I', script, rust, folder, interfaces)
        found = code != 0 or output != open(rust).read()
    else:
        code, output, errors = run(python, '-I', os.path.join(here, 'python/tests/test_python.py'), *test.split())
        found = code != 0
    bad += found == same
    reason = [x.strip() for x in errors.splitlines() if 'Error' in x or 'Exception' in x or x.startswith('FAIL')]
    print(f'{number:2} {"fails" if found else "passes"}: {old} -> {new}\n     {test or "all"}: {" | ".join(reason)[:170]}', flush=True)
shutil.rmtree(copy, ignore_errors=True)
shutil.rmtree(build, ignore_errors=True)
print('as expected' if bad == 0 else f'{bad} NOT AS EXPECTED')
sys.exit(bad)
