"""Proves that each test can fail: makes one change in a copy of the program and expects that the
test fails. Exit status 0 if all do.   python3 tests/can_fail.py folder-for-the-copy [first last]"""
import os, re, shutil, subprocess, sys
from collections import Counter

RUST, CHECK = 'cargo test --release --quiet --test ', 'tests/interfaces/check.sh'
LIB, HARD = 'cargo test --release --quiet --lib', RUST + 'hard_cases '
ATOM = RUST + 'free_atom '
JOB, PHSH = 'cargo test --release --quiet -p phsh-job --test ', 'job/src/lib.rs'
FOCK, EXACT = RUST + 'hartree_fock ', 'src/free_atom/hartree_fock.rs'
GAMMA = '((kappa.abs() * c - z.abs()) * (kappa.abs() * c + z.abs())).sqrt() / c'
JOB_C = 'cargo test --release --quiet -p phsh-job-c'
PARITY = 'sh job-c/tests/parity.sh "$(mktemp -d "${TMPDIR:-/tmp}/parity.XXXXXX")"'
INPUT = '"${NODE:-node}" --experimental-strip-types --no-warnings --test job-c/tests/input.test.mjs'
SURFACE = 'sh python/tests/surface_wheel.sh '  # a real wheel of the copy, only the named tests
WARNED, ARRAYS = 'test_warnings_which_do_not_stop', 'test_arrays_are_the_numbers_of_the_response'
MEAN = 'mean_rad: part(|p| p.mean)?,'
LABELS = '("bulk", response.bulk_warnings), ("slab", response.slab_warnings)'
# what job-c/tests/drivers/cli.py prints as it goes, each line once
PROGRESS = [f'left out: {way}' for way in ('c', 'node', 'python')] + [
    f'cli {name}: ' for name in ('column', 'surface', 'surface_deep', 'fcc111', 'thin', 'one_repeat', 'several')]
# wrong warning labels: the bulk of the surface "several" then has warning 16, its slab 8 and 16 (core/src/error.rs)
SPACE = ('there is much empty space, more than 3 Bohr from the nearest sphere, or equal layers with one larger distance: '
         'a mean value over a vacuum is not the constant of a crystal, and an atom alone in the vacuum is not described')
SIZE = ('the electrons of an atom are much nearer to the nucleus, or much farther away, than in a real atom: '
        'are the radii of its table in Bohr?')
WRONG = repr(f'phsh: warning: bulk: {SIZE}\nphsh: warning: slab: {SPACE}\nphsh: warning: slab: {SIZE}\n')
SWAPPED = ([f'cli DIFFERENT: several: warning lines of seal are {WRONG}'] * 2  # phsh seal runs twice
           + [f'cli DIFFERENT: several: {trial}: warning lines are {WRONG}' for trial in ('A', 'start')]
           + ['cli: 235 checks, 4 not passed'])
# wrong tables: each table of each trial, then phsh check which stops at the first one
TABLED = (('column', 'start A B A2', 'B0 O0 O1 O2'), ('surface_deep', 'start A B A2', 'B0 B1 O0 O1'),
          ('fcc111', 'start A B A2', 'B0 O0'), ('several', 'A start', 'B0 B1 O0'))
FOUND = 'exit 4, not 0: phsh: check failed: B0.phs'
TABLES = ([f'cli DIFFERENT: {s}: {t}: {row}.phs has other bits'
           for s, trials, rows in TABLED for t in trials.split() for row in rows.split()]
          + [f'cli DIFFERENT: {s}: phsh check {t}: {FOUND}' for s, trials, _ in TABLED for t in trials.split()]
          # the driver also changes a table of column: another message than it expects, and one more failure after it
          + ["cli DIFFERENT: column: phsh check A: says 'phsh: check failed: B0.phs\\n', without 'check failed: O0.phs'",
             f'cli DIFFERENT: column: phsh check A: {FOUND}', 'cli: 235 checks, 62 not passed'])
CLI = 'PARITY_WITHOUT="c node python" ' + PARITY  # only the program phsh against the Rust calls
# what parity.sh prints after the driver when all passed: its report of the direct Rust calls, no diagnostic
FILES = 'failures.txt request.bin response-A.bin response-A2.bin response-B.bin warnings.txt '
REFUSALS = ['overlap code=overlap stage=slab ids=O0,B0 core=22 forbidden=1',
            'constant code=constant stage=input ids= core=- forbidden=0']
STOPPED = 'A code=slab_not_bulk stage=slab ids= core=- forbidden=0'
REPORT = ['parity: all bytes equal: rust =',
          f'column: {FILES}', 'bulk=0 slab=0', REFUSALS[0].replace('O0,B0', 'O1,O2'), REFUSALS[1],
          'bad code=l_max stage=input ids= core=- forbidden=0',
          f'fcc111: {FILES}', 'bulk=0 slab=0', *REFUSALS, 'bad code=l_max stage=input ids= core=- forbidden=0',
          'one_repeat: failures.txt request.bin ', STOPPED,
          'several: request.bin response-A.bin warnings.txt ', 'bulk=24 slab=16',
          'surface: failures.txt request.bin ', STOPPED,
          f'surface_deep: {FILES}', 'bulk=0 slab=0', *REFUSALS, 'bad code=energies stage=input ids= core=- forbidden=0',
          'thin: failures.txt request.bin ', STOPPED.replace('slab_not_bulk', 'thin_slab')]
CHANGES = [  # test, file, old text, new text
    (RUST + 'phases', 'README.md', 'Dirac', 'Dirac'),  # nothing changed: must pass
    (CHECK, 'README.md', 'Dirac', 'Dirac'),
    (RUST + 'phases no_potential', 'src/lib.rs', 'potential.radius * (energy + 2.0 * c * c) / c', 'potential.radius * 2.0 * c'),
    (RUST + 'phases constant_potential', 'src/bessel.rs', '(sin / x - cos) / x', '(sin / x + cos) / x'),
    (RUST + 'phases constant_potential', 'src/dirac.rs', 'let lower = energy / c;', 'let lower = 1.0001 * energy / c;'),
    (RUST + 'phases coulomb_potential', 'src/dirac.rs', GAMMA, 'kappa.abs()'),
    (RUST + 'phases coulomb_potential', 'src/dirac.rs', GAMMA, '(kappa * kappa - a0 * a0).sqrt()'),
    (RUST + 'phases polynomial', 'src/dirac.rs', 'self.small == 4', 'self.small == 2'),
    (RUST + 'phases very_high', 'src/dirac.rs', 'let h = next - r;', 'let h = (piece.end - r) / parts;'),
    (RUST + 'phases very_high', 'src/lib.rs', 'result.iter().all(|x| x.is_finite())', 'phase.is_finite()'),
    (RUST + 'phases screened_coulomb', 'src/spline.rs', '6.0 * (slope[i] - ', '5.99 * (slope[i] - '),
    (RUST + 'phases smaller_tolerance', 'src/dirac.rs', 'let tail = 2.0', 'let tail = 0.0'),
    (RUST + 'phases other_meshes', 'src/dirac.rs', '/ 6.0 / next', '/ 600.0 / next'),
    (RUST + 'phases screened_coulomb', 'src/spline.rs', '2.0 * m[i] + m[i + 1]', '2.0 * m[i] + 0.9 * m[i + 1]'),
    (RUST + 'phases rounded_potential', 'src/dirac.rs', '/ 6.0 / next', '/ 600.0 / next'),
    (RUST + 'phases radius_and_mesh_end', 'src/potential.rs', 'p.end = radius;', '();'),
    (RUST + 'phases radius_and_mesh_end', 'src/potential.rs', 'u: around(u)', 'u'),
    (RUST + 'phases values_beyond', 'src/dirac.rs', '/ 6.0 / next', '/ 600.0 / next'),
    (RUST + 'phases wave_number', 'src/lib.rs', 'if relativistic_outside {', 'if relativistic_outside || true {'),
    (RUST + 'phases mean_gives', 'src/lib.rs', '0.5 * libm::atan(im / re)', 'l * (down[0] - up[0]) / (2.0 * l + 1.0)'),
    (RUST + 'phases mean_gives', 'src/lib.rs', 'nearest(down[0], up[0])', 'down[0]'),
    (RUST + 'phases mean_gives', 'src/lib.rs', '/ (2.0 * l + 1.0),', '/ (2.0 * l + 1.0 + 1e-9),'),
    ('cargo test --release --quiet --lib', 'src/lib.rs', '.max(by_up * up[i] + by_down * down[i])', ''),
    (RUST + 'phases continuous', 'src/lib.rs', ', (&mut now.mean, before.mean)', ''),
    (RUST + 'phases continuous', 'src/lib.rs', 'e[0] < e[1]', 'e[0] <= e[1]'),
    (RUST + 'phases wrong_charge', 'src/potential.rs', '0.3 + 4.0 * bend.abs()', '0.1 * charge.abs().max(1.0)'),
    (RUST + 'phases wrong_input', 'src/potential.rs', 'if r[i] <= t[i]', 'if r[i] < t[i]'),
    (RUST + 'phases wrong_input', 'src/potential.rs', 'n < 7', 'n < 6'),
    (RUST + 'mesh_error distribution', 'src/dirac.rs', '/ 6.0 / next', '/ 60.0 / next'),
    (RUST + 'mesh_error single_cases', 'src/potential.rs', '3.0 * x', '0.3 * x'),
    (RUST + 'mesh_error distribution', 'src/potential.rs', '[n % 2, 1 - n % 2]', '[1 - n % 2, 1 - n % 2]'),
    (RUST + 'random_input', 'src/dirac.rs', 'let tail = 2.0', 'let tail = 0.02'),
    (CHECK, 'include/phaseshifts.h', 'double up; ', 'double down2; double up; '),
    (CHECK, 'include/phaseshifts.h', 'double tolerance; ', ''),
    (CHECK, 'src/bessel.rs', '(libm::sin(x), libm::cos(x))', '(x.sin(), x.cos())'),
    (CHECK, 'src/c_interface.rs', ' && largest_change.is_aligned()', ''),
    (CHECK, 'tests/interfaces/check.mjs', 'lib.phaseshifts_free(start, bytes);', ''),
    # table of an atom
    (LIB, 'src/atom.rs', 'let mut sum = tail;', 'let mut sum = 0.0;'),
    (LIB, 'src/atom.rs', 'cubic(part, x[i + 1] - x[i])', '0.9999 * cubic(part, x[i + 1] - x[i])'),
    (LIB, 'src/atom.rs', 'self.inner * (outside - inside)', '0.0 * (outside - inside)'),
    (LIB, 'src/atom.rs', 'factor *= -r *', 'factor *= r *'),
    (RUST + 'crystal t1', 'src/atom.rs', '- (self.charge - self.electrons) / r', '+ (self.charge - self.electrons) / r'),
    (LIB, 'src/spline.rs', '(t[3] - t[0])', '(t[2] - t[0])'),
    (HARD + 'number_of', 'src/atom.rs', 'table.scale(electrons / counted);', '();'),
    (HARD + 'number_of', 'src/atom.rs', 'piece.log[0] += libm::log(factor);', ''),
    (HARD + 'completely', 'src/atom.rs', '1.7937 * nucleus', '1.0 * nucleus'),
    (HARD + 'incomplete', 'src/atom.rs', 'let core = 0.5 *', 'let core = 0.0 *'),
    (HARD + 'noise', 'src/atom.rs', 'const NOISE: f64 = 1e-5;', 'const NOISE: f64 = 1e-2;'),
    (HARD + 'noise', 'src/atom.rs', 'position(|n| !(*n > 0.0))', 'position(|n| *n == 0.0)'),
    (HARD + 'noise', 'src/atom.rs', 'self.missing.abs() + self.cut', 'self.missing.abs()'),
    (HARD + 'missing', 'src/atom.rs', ' * all / self', ' * all / 3.0 / self'),
    (HARD + 'missing', 'src/crystal.rs', 'atom.missing.abs() > 1e-3', 'atom.missing.abs() > 1e-4'),
    (HARD + 't15', 'src/atom.rs', 'near(counted / cube) || ', ''),
    # averages over spheres
    (LIB, 'src/atom.rs', '(v1 - v2) / (2.0 * r * d)', '(v1 + v2) / (2.0 * r * d)'),
    (LIB, 'src/atom.rs', '(n1 - n2) / (2.0 * r * d)', '(n1 - n2) / (r * d)'),
    (LIB, 'src/atom.rs', 'const NEAR: f64 = 0.05;', 'const NEAR: f64 = 1.0;'),
    (LIB, 'src/atom.rs', 'weight * s / d * n', 'weight * n'),
    (LIB, 'src/atom.rs', '- near[i][2] + far[i][2]', '+ near[i][2] - far[i][2]'),
    (LIB, 'src/atom.rs', ' - r * surface[i][0]', ''),
    (RUST + 'crystal t6', 'src/atom.rs', 'FOUR_PI * (j0 + j1 / r) / r * step', 'FOUR_PI * j0 / r * step'),
    # neighbours and radii
    (LIB, 'src/lattice.rs', '-dot(place, self.dual[i])', 'dot(place, self.dual[i])'),
    (LIB, 'src/lattice.rs', 'distance * length(self.dual[i])', 'distance / length(self.vectors[i])'),
    (LIB, 'src/lattice.rs', 'nearest = nearest.min(d);', '();'),
    (RUST + 'crystal', 'src/setup.rs', 'self.places[i].position), cutoff, |_, d|', 'self.places[i].position), 0.7 * cutoff, |_, d|'),
    (RUST + 'crystal', 'src/setup.rs', 'shell.count += 1.0', 'shell.count = 1.0'),
    (RUST + 'crystal', 'src/setup.rs', 'if rest < allowed {', 'if rest < 1e4 * allowed {'),
    (RUST + 'crystal t8', 'src/setup.rs', 'crossing(&atom.table, &other.table, d)', '0.5 * d'),
    (RUST + 'crystal t8b', 'src/setup.rs', 'second.potential(d - middle)', 'second.potential(1.01 * d - middle)'),
    (HARD + 't15', 'src/setup.rs', 'options.allow_overlap && a < d && b < d', 'options.allow_overlap'),
    (HARD + 'atoms_at', 'src/setup.rs', 'if !(d >= 0.1) {', 'if false {'),
    (HARD + 'radii_are', 'src/setup.rs', 'if !(radius > 0.0) {', 'if false {'),
    (HARD + 'radii_of', 'src/crystal.rs', '!r.windows(2).all(|r| r[0] < r[1])', 'false'),
    (HARD + 'table_must', 'src/crystal.rs', 'atom.table.first > first_radius * (1.0 + 1e-9)', 'false'),
    # space between the spheres
    (LIB, 'src/cell.rs', '2.0 * self.height * self.area() *', 'self.height * self.area() *'),
    (LIB, 'src/cell.rs', 'weight * weight_t * t * t', 'weight * weight_t * t'),
    (RUST + 'crystal t12', 'src/cell.rs', '(radius / length(p)).min(1.0)', '(0.999 * radius / length(p)).min(1.0)'),
    (HARD + 't18', 'src/cell.rs', '[(0.0, enter), (leave, 1.0)]', '[(leave, 1.0)]'),
    (RUST + 'crystal t12', 'src/setup.rs', '0.5 * (d + (place.radius - other.radius) * (place.radius + other.radius) / d)', '0.5 * d'),
    (RUST + 'crystal t12', 'src/setup.rs', 'let exact = !self.overlap;', 'let exact = true;'),
    (HARD + 'long_flat', 'src/setup.rs', 'const DIVISIONS: usize = 500;', 'const DIVISIONS: usize = 0;'),
    (RUST + 'crystal', 'src/setup.rs', 'sum[0] - FOUR_PI * FOUR_PI * v', 'sum[0] - 2.0 * PI * FOUR_PI * v'),
    (RUST + 'crystal t10', 'src/setup.rs', '2.0 * PI * FOUR_PI * (v - v_z)', '2.0 * PI * FOUR_PI * (v + v_z)'),
    # exchange and the constant
    (RUST + 'crystal t11', 'src/exchange.rs', '-1.5 * alpha', '-0.75 * alpha'),
    (RUST + 'crystal t5', 'src/crystal.rs', 'between.coulomb + exchange(alpha, between.density)', 'between.coulomb + between.exchange'),
    (RUST + 'crystal t6', 'src/crystal.rs', '== Constant::Mean {', '!= Constant::Mean {'),
    (RUST + 'crystal phases_of', 'src/crystal.rs', '*v -= summary.constant', '*v += summary.constant'),
    (RUST + 'crystal phases_of', 'src/crystal.rs', 'vacuum - self.summary.constant', 'vacuum + self.summary.constant'),
    (RUST + 'crystal phases_of', 'src/crystal.rs', '*v -= summary.constant', '*v = 2.0 * (*v - summary.constant)'),
    (RUST + 'crystal t10', 'src/crystal.rs', 'mean: from.mean + shift', 'mean: from.coulomb + shift'),
    # ions
    (LIB, 'src/ewald.rs', '-2.0 * split / PI.sqrt()', '-split / PI.sqrt()'),
    (LIB, 'src/ewald.rs', '8.0 * PI / lattice.volume', '4.0 * PI / lattice.volume'),
    (LIB, 'src/ewald.rs', '+ decay(size, -z, split)', ''),
    (LIB, 'src/ewald.rs', 'PI.sqrt() * z * libm::erf(zs)', '0.999 * PI.sqrt() * z * libm::erf(zs)'),
    (LIB, 'src/ewald.rs', 'if argument > 26.0 {', 'if false {'),
    (LIB, 'src/setup.rs', 'sum[0] -= ions.ewald.at', 'sum[0] += ions.ewald.at'),
    (HARD + 't19', 'src/setup.rs', 'PI * ions.charges[i] * z * z', '0.0 * ions.charges[i] * z * z'),
    (HARD + 't19', 'src/setup.rs', '- 2.0 * PI * ions.charges[i] * r * r', '+ 2.0 * PI * ions.charges[i] * r * r'),
    (RUST + 'crystal t9', 'src/setup.rs', 'ions.shift[i] - ions.charges[i] / r', 'ions.shift[i] + ions.charges[i] / r'),
    (HARD + 't19', 'src/setup.rs', 'part - part.floor() - 0.5', 'part - part.floor()'),
    (HARD + 'ions_in', 'src/setup.rs', '.fold(0, gcd)', '.fold(1, gcd)'),
    (HARD + 'ions_in', 'src/setup.rs', '(part - part.round()).abs() < 1e-3', 'part.is_finite()'),
    (HARD + 'ions_on', 'src/setup.rs', 'charge * (place.height - middle).abs()', '0.0 * charge * place.height'),
    (HARD + 'ions_on', 'src/setup.rs', 'self.charge(b.kind as usize) != 0.0', 'true'),
    (HARD + 'ions_on', 'src/setup.rs', '.filter(|i| in_bulk(self.places[*i].kind))', ''),
    (HARD + 'charged', 'src/setup.rs', '(sum.abs() < 1e-6)', '(sum.abs() < 1e6)'),
    (HARD + 'charged', 'src/setup.rs', 'self.dipole.abs() > 0.1', 'self.dipole.abs() > 1e6'),
    (HARD + 'ions_on', 'src/setup.rs', '0.0 - FOUR_PI * moment', 'FOUR_PI * moment'),
    # bulk of a slab
    (HARD + 'bulk_must', 'src/setup.rs', '(b.step + from.constant - self.at_radius(b)).abs() < 1e-9', 'true'),
    (HARD + 'bulk_must', 'src/setup.rs', ' && (0..self.places.len()).any(|i| self.equal(i, b))', ''),
    (HARD + 'neutral_planes', 'src/setup.rs', ' || below_surface(i) && depth(i) < next', ''),
    (HARD + 'neutral_planes', 'src/setup.rs', 'below_surface(i) && depth(i) < next', 'depth(i) < next'),
    (HARD + 'atom_far', 'src/setup.rs', 'if let Some(i) = deepest.iter().find(', 'if let Some(i) = deepest[..0].iter().find('),
    (HARD + 'radii_of_the_bulk', 'src/setup.rs', 'bulk.iter().all(|b| deepest.iter()', 'bulk.iter().all(|b| inner.iter()'),
    (HARD + 'radii_of_the_bulk', 'src/setup.rs', ' || layers.len() > 2 && self.repeat(&from.cell, bulk, middle).is_ok()', ''),
    (HARD + 'radii_of_the_bulk', 'src/setup.rs', '|| layers.len() > 2 && ', '|| '),
    ('cargo test --release --quiet --test crystal t10b', 'src/setup.rs', 'below_surface(i) && self.equal(*i, b)', 'self.equal(*i, b)'),
    (HARD + 'radii_of_the_bulk', 'src/setup.rs', '!(low - TOLERANCE..high + TOLERANCE).contains(&middle)', 'false'),
    (HARD + 'the_plane_after', 'src/setup.rs', '(0..plane).all(again)', '(0..0).all(again)'),
    (HARD + 'the_plane_after', 'src/setup.rs', 'found.get(start..start + count + plane)', 'found.get(start..start + count)'),
    (HARD + 'order_of', 'src/setup.rs', '0.5 * (ends[0] + ends[1])', '0.0 * (ends[0] + ends[1])'),
    (HARD + 'order_of', 'src/setup.rs', 'let up = up[up.len() / 2];', 'let up = dot(shift, normal);'),
    (HARD + 'order_of', 'src/setup.rs', 'length(away) < 2.0 * TOLERANCE', 'length(away) < TOLERANCE'),
    (HARD + 'order_of', 'src/setup.rs', 'best.0 <= away', 'best.0 >= 0.0'),
    (HARD + 'ions_in', 'src/setup.rs', '(1..=6).find(whole)', '(1..=1).find(whole)'),
    (HARD + 'ions_in', 'src/setup.rs', '/ (all as f64 * self.lattice.volume)', '/ self.lattice.volume'),
    (HARD + 'ions_in', 'src/setup.rs', '(copy == 0).then_some(i)', 'Some(i)'),
    (HARD + 'wrong_bulk', 'src/setup.rs', 'self.at_radius(&spheres[*i]) - self.at_radius(b)', 'spheres[*i].coulomb - b.coulomb'),
    (HARD + 'wrong_bulk', 'src/crystal.rs', 'fit.layers < 2', 'fit.layers < 1'),
    (HARD + 'slabs_of_ions_contain', 'src/setup.rs', 'self.places.iter().filter(between).count() * all as usize != part.len()', 'false'),
    (HARD + 'order_of', 'src/setup.rs', 'length(plus(x.1, -1.0, shift)) < TOLERANCE', 'length(x.1) < 0.6'),
    (CHECK, 'src/setup.rs', 'memory(sites.len(), 20_000)?;', ''),
    (RUST + 'memory', 'src/setup.rs', 'memory(sites.len(), 20_000)?;', ''),
    (RUST + 'memory', 'src/crystal.rs', 'memory(sites.len(), 32 * points)?;', ''),
    (HARD + 'order_of', 'src/setup.rs', 'self.places[i].height - dot(away, normal)', 'self.places[i].height'),
    (HARD + 'gap_of', 'src/setup.rs', 'top = top.max(high);', 'top = high;'),
    (HARD + 'vacuum_between', 'src/crystal.rs', 'gap > 3.0', 'gap > 6.0'),
    (HARD + 'vacuum_between', 'src/crystal.rs', ' || setup.hidden_vacuum()', ''),
    (HARD + 'vacuum_between', 'src/setup.rs', '0.15 * usual', '0.05 * usual'),
    (HARD + 'crystals_without', 'src/setup.rs', '(1.4 * usual).max(usual + 1.5)', '1.05 * usual'),
    # estimate of the error
    (HARD + 'noise_at', 'src/crystal.rs', 'let table_error = change(&coarse)', 'let table_error = 0.0'),
    (HARD + 'rounded', 'src/crystal.rs', ' + setup.places.iter().map(rounding).fold(0.0, f64::max)', ''),
    (HARD + 'rounded', 'src/atom.rs', 'alpha.max(2.0 / 3.0)', 'alpha.max(0.0)'),
    (HARD + 't17', 'src/setup.rs', 'mean + single', '0.0 * (mean + single)'),
    (HARD + 'noise_at', 'src/atom.rs', 'changes.iter().copied().chain(jumps)', 'jumps'),
    (HARD + 'noise_at', 'src/atom.rs', ' && decay(&every_second(r), &every_second(density)).is_some()', ''),
    (HARD + 'noise_at', 'src/crystal.rs', 'const OUTSIDE: f64 = 0.5;', 'const OUTSIDE: f64 = 0.0;'),
    (HARD + 'missing', 'src/atom.rs', 'let all = if from > 0.0 {', 'let all = if from > 1.0 {'),
    (HARD + 'incomplete', 'src/setup.rs', 'atom.core * (atom.table.first / from).min(1.0)', 'atom.core'),
    (HARD + 'rounded', 'src/crystal.rs', 'summary.inner_error > 1e-2', 'summary.inner_error > 1.0'),
    (HARD + 'incomplete', 'src/crystal.rs', 'if !(summary.error <= max_error) {', 'if false {'),
    # C interface
    (CHECK, 'include/phaseshifts.h', '    double first_radius;', '    double unused, first_radius;'),
    (CHECK, 'include/phaseshifts.h', '    double inner_error; ', '    double unused, inner_error; '),
    (CHECK, 'src/c_interface.rs', 'const INTERFACE: i32 = 3;', 'const INTERFACE: i32 = 2;'),
    (CHECK, 'src/atom.rs', 'libm::exp(cubic(piece.log, s))]', 'cubic(piece.log, s).exp()]'),
    (CHECK, 'src/c_interface/crystal.rs', '&& usable(curves, curves_length)', ''),
    (CHECK, 'src/c_interface/crystal.rs', 'first: problem.which[0], second: problem.which[1]', 'first: problem.which[1], second: problem.which[0]'),
    (CHECK, 'src/c_interface/crystal.rs', '1 => Constant::MeanDensity', '1 => Constant::Mean'),
    (CHECK, 'src/c_interface/crystal.rs', 'fault.write(CFault { value: 0.0, first: -1, second: -1 });', ''),
    # levels of a free atom
    (LIB + ' a1', 'src/bound.rs', '((kappa.abs() - charge / c) * (kappa.abs() + charge / c)).sqrt()', 'kappa.abs()'),
    (LIB + ' a1', 'src/bound.rs', 'q - orbital[middle][1];', 'q + orbital[middle][1];'),
    (LIB + ' a1', 'src/bound.rs', 'zeros != n - l - 1', 'zeros != n - l'),
    (LIB + ' orbitals', 'src/bound.rs', 'const FAR: f64 = 42.0;', 'const FAR: f64 = 10.0;'),
    (LIB + ' level_in', 'src/bound.rs', 'if inside { sphere * knots[i] / radius } else { sphere }', 'sphere'),
    (LIB + ' level_in', 'src/bound.rs', '1.001 * (point + self.lowest)', '1.001 * point'),
    (ATOM + 'nodes', 'src/bound.rs', '0.9 * r[r.len() - 1]', '0.99999 * r[r.len() - 1]'),
    (ATOM + 'nodes', 'src/bound.rs', '1e-11 * -energy', '1e-11 * energy.abs().max(1.0)'),
    (LIB + ' integrals', 'src/mesh.rs', '68323.0', '68322.0'),
    (LIB + ' integrals', 'src/mesh.rs', '(i as f64 - below)', '(i as f64 - below - 0.5)'),
    (LIB + ' integrals', 'src/mesh.rs', '2.0 * (length / (2.0 * step)).ceil()', '(length / step).ceil()'),
    (LIB + ' integrals', 'src/mesh.rs', 'let step = length / above;', ''),
    (LIB + ' integrals', 'src/mesh.rs', '+ first / (power + 1.0)', '+ 0.5 * first'),
    (LIB + ' a4', 'src/exchange.rs', '(1.0 - 1.5 * a * a)', '(1.0 - a * a)'),
    (LIB + ' a4', 'src/exchange.rs', '(-1.0 / 5.0 + ', '(1.0 / 5.0 + '),
    (LIB + ' a4', 'src/exchange.rs', 'energy - x / 6.0 * slope', 'energy - x / 3.0 * slope'),
    (LIB + ' a20', 'src/configuration.rs', 'Pt [Yb+2] 5d9 6s1', 'Pt [Yb+2] 5d8 6s1'),
    (LIB + ' a20', 'src/configuration.rs', 'Tb+3 [Xe] 4f8', 'Tb+3 [Xe] 4f9'),
    (LIB + ' a13', 'src/free_atom.rs', '(charge + 1.0).max(1.0)', '(charge + 1.0).max(0.0)'),
    (LIB + ' a13', 'src/free_atom.rs', 'if charge < 0.0 && fault.error', 'if false && fault.error'),
    (ATOM + 'end_of', 'src/free_atom.rs', 'charge < 0.0 && fault.error == Error::NotBound', 'charge < 0.0 && matches!(fault.error, Error::NotBound | Error::LongTail)'),
    (ATOM + 'wrong_input', 'src/free_atom.rs', '!charge.is_finite()', 'charge.is_nan()'),
    # density of a free atom
    (ATOM + 'a2', 'src/free_atom.rs', 'electrons * places as f64 / (4 * l + 2) as f64', '0.5 * electrons * (places as f64).min(1.0) * (l.max(1) as f64)'),
    (ATOM + 'a5', 'src/free_atom.rs', 'let light = if light {', 'let light = if true {'),
    (ATOM + 'a5', 'src/free_atom.rs', 'if options.model == AtomModel::ExchangeOnly {', 'if false {'),
    (ATOM + 'a6', 'src/free_atom.rs', 'else { (0.4, 6) }', 'else { (0.4, 0) }'),
    (ATOM + 'first_steps', 'src/free_atom.rs', 'if largest < 1.0 && before >= 1.0 {', 'if false {'),
    (ATOM + 'second', 'src/free_atom.rs', 'if !last(fault.error)', 'if false && !last(fault.error)'),
    (ATOM + 'a8', 'src/free_atom.rs', ' - sphere + hartree', ' + hartree'),
    (ATOM + 'a8', 'src/free_atom.rs', 'let push = charge *', 'let push = 0.0 *'),
    (ATOM + 'a8', 'src/free_atom.rs', 'force - pull - own', 'force - own'),
    (ATOM + 'a8', 'src/free_atom.rs', '(summary.total - other.total).abs() / 14.0', '(summary.total - other.total).abs() / 20.0'),
    (ATOM + 'a8', 'src/free_atom.rs', 'changes.fold(0.0, f64::max) / 14.0', 'changes.fold(0.0, f64::max) / 15.0'),
    (ATOM + 'a8', 'src/free_atom.rs', 'total_error.max(summary.virial.abs())', 'total_error'),
    (ATOM + 'end_of', 'src/free_atom.rs', 'end < END[1] =>', 'end < 0.0 =>'),
    (ATOM + 'end_of', 'src/free_atom.rs', 'few * electrons.min(1.0)', 'few'),
    (ATOM + 'end_of', 'src/free_atom.rs', '[1e-10, 1e-8]', '[1e-10, 1e-10]'),
    (ATOM + 'nodes', 'src/free_atom.rs', 'INTERPOLATION: f64 = 1e-5', 'INTERPOLATION: f64 = 1.0'),
    (ATOM + 'nodes', 'src/free_atom.rs', 'fault.error == Error::SelfTest && step', 'false && step'),
    (ATOM + 'last_iteration', 'src/free_atom.rs', '(i == iterations && largest < enough[1])', '(i == iterations && largest < enough[1] && { self.x.iter_mut().zip(&change).for_each(|(x, d)| *x += 0.4 * d); true })'),
    (ATOM + 'parts', 'src/free_atom.rs', 'd / (4.0 * PI * r * r)).collect();', 'd / (4.0 * PI)).collect();'),
    (ATOM + 'wrong_input', 'src/free_atom.rs', 'if !fits || before.is_some()', 'if !fits'),
    (ATOM + 'wrong_input', 'src/free_atom.rs', '(options.sphere.is_none() || sphere > 0.0)', 'true'),
    (ATOM + 'wrong_input', 'src/free_atom.rs', '(charge >= 0.0 || ', '(false || '),
    (ATOM + 'wrong_input', 'src/free_atom.rs', '.at(n as usize, Some(l as usize))', '.at(l as usize, Some(n as usize))'),
    (CHECK, 'include/phaseshifts.h', '    double sphere_charge; ', '    double unused, sphere_charge; '),
    (CHECK, 'include/phaseshifts.h', '    uint32_t two_j; ', '    uint32_t unused[3], two_j; '),
    (CHECK, 'src/c_interface/free_atom.rs', '(needed <= points).then_some(atom)', 'Some(atom)'),
    (CHECK, 'src/c_interface/free_atom.rs', 'fault.write(details(Error::NoResult.into()));', ''),
    (CHECK, 'src/c_interface/free_atom.rs', 'usable(levels, 1) && ', ''),
    (CHECK, 'src/free_atom.rs', 'libm::exp(-b * r * libm::cbrt(setting.z) / 0.88534)', '(-b * r * libm::cbrt(setting.z) / 0.88534).exp()'),
    # Hartree-Fock: angular coefficients, pairs in an open shell, terms of the exchange
    (LIB + ' b1_', EXACT, 'let sign = if s % 2 == 0 { 1.0 } else { -1.0 };', 'let sign = 1.0;'),
    (LIB + ' b1_', EXACT, 'factorial(a + b - 1 - k)', 'factorial(a + b - k)'),
    (FOCK + 'b2', EXACT, '(parity + k) % 2 == 0', '(parity + k) % 2 != 0'),
    (FOCK + 'b2', EXACT, 'in multipoles(a, b) {', 'in multipoles(a, b).take(1) {'),
    (LIB + ' numbers_of', EXACT, '(electrons * (places - 1.0))', '(electrons * places)'),
    (LIB + ' b7', EXACT, 'm * (m - 1.0 + 2.0 * (electrons - m))', 'electrons * (electrons - 1.0)'),
    (FOCK + 'b2', EXACT, 'if (a.n, a.l) != (b.n, b.l) {', 'if true {'),
    (FOCK + 'b2', EXACT, 'add(&mut source[j], first, |t| two * exchange[t] / r[t]);', ''),
    (FOCK + 'b2', EXACT, 'local[i].iter_mut().zip(&exchange).for_each(|(x, y)| *x -= number * y);', ''),
    # multipliers, the solution of the linear equations, and which level it is
    (LIB + ' b8', EXACT, 'let factor = self.levels[j].electrons * multipliers[j][i] / a.electrons;', 'let factor = 0.0;'),
    (LIB + ' b8', EXACT, '[self.partners(i, false), vec![i]].concat()', 'vec![i]'),
    (LIB + ' b11', EXACT, '>= PIVOT', '>= 0.0'),
    (LIB + ' green', 'src/bound.rs', '(w / (energy * slope)).abs()', 'w.abs()'),
    (LIB + ' green', 'src/bound.rs', '(start + inside[i])) / self.w', '(start - inside[i])) / self.w'),
    (LIB + ' b12', EXACT, 'u[..=largest].windows(2)', 'u.windows(2)'),
    (FOCK + 'b12', EXACT, 'zeros(u) == a.n - a.l - 1', 'zeros(u) < 100'),
    # the mean values, the start, and what is refused
    (FOCK + 'b9', EXACT, 'energy * 4.0 / 3.0', 'energy'),
    (FOCK + 'second', 'src/free_atom.rs', 'most * 5 / 2', 'most'),
    (FOCK + 'b10', 'src/free_atom.rs', '(step <= 0.025 || options.model != AtomModel::HartreeFock)', 'true'),
    (FOCK + 'b11', EXACT, 'filter(|level| level.energy >= 0.0)', 'filter(|level| level.energy >= 1e9)'),
    (FOCK + 'b11', 'src/free_atom.rs', 'slope.max(1.0 / r[end])', '1e9'),
    (FOCK + 'b6', EXACT, 'a.l == b.l || (fraction(a) && fraction(b))', 'a.l == b.l'),
    (FOCK + 'b6', EXACT, 'a.l == b.l || (fraction(a) && fraction(b))', 'fraction(a) && fraction(b)'),
    (FOCK + 'b6', 'src/free_atom.rs', 'electrons: whole(shell.electrons)', 'electrons: shell.electrons'),
    (CHECK, 'src/c_interface/free_atom.rs', 'AtomModel::ExchangeOnly, AtomModel::HartreeFock', 'AtomModel::ExchangeOnly'),
    # found in a review of Hartree-Fock
    (ATOM + 'end_of_the_mesh', 'src/free_atom.rs', 'let beyond = if self.setting.exact {', 'let beyond = if true {'),
    (ATOM + 'order_of', 'src/free_atom.rs', '    shells.sort_by_key(', '    shells.clone().sort_by_key('),
    (ATOM + 'sum_of', 'src/free_atom.rs', '    shells.sort_by_key(', '    shells.clone().sort_by_key('),
    (FOCK + 'b6', EXACT, 'a.electrons.fract() != 0.0', '(a.electrons.fract() - 0.5).abs() < 0.499'),
    (ATOM + 'wrong_input', 'src/free_atom.rs', 'c >= 1.1 * z as f64', 'c >= 1.09 * z as f64'),
    (FOCK + 'nearly', 'src/free_atom.rs', 'self.shell()[1] - self.shell()[0] < 1e-3', 'self.shell()[1] == self.shell()[0]'),
    (FOCK + 'nearly', EXACT, 'if slow || ', 'if '),
    (FOCK + 'nearly', EXACT, '[1e-4, 0.1]', '[1e-4, 0.0998]'),
    (FOCK + 'b10', 'src/free_atom.rs', 'changes.fold(0.0, f64::max) / 14.0', 'changes.fold(0.0, f64::max) / 140.0'),
    (FOCK + 'several', 'src/free_atom.rs', 'for start in OTHER_STARTS {', 'for start in [[1.0; 2]; 0] {'),
    (FOCK + 'several', 'src/free_atom.rs', 'radius > WIDE', 'radius > 9.0'),
    (FOCK + 'several', EXACT, 'libm::log(factor)', 'libm::log(factor.max(1.0))'),
    (FOCK + 'several', EXACT, 'let last = self.levels.iter().max_by(', 'let last = self.levels.iter().min_by('),
    # phsh-job: a trial gets the tables of its own positions, radii, elements and cell
    (JOB + 'aba', PHSH, 'CLEED', 'CLEED'),  # nothing changed: must pass
    (JOB + 'aba', PHSH, 'zip(overlayer) {', 'zip({ static F: std::sync::OnceLock<Vec<[f64; 3]>> = std::sync::OnceLock::new(); F.get_or_init(|| overlayer.to_vec()) }) {'),
    (JOB + 'aba', PHSH, 'site.position = position.map(|x| x + 0.0);', 'let _ = (site, position);'),
    (JOB + 'rows', PHSH, 'table(&slab, i,', 'table(&slab, (i + 1) % po,'),
    (JOB + 'aba', PHSH, 'tables.push(table(&slab, i, &self.energies, request.l_max, format!("O{i}"))?);',
     'let was: Vec<[f64; 3]> = self.request.overlayer.iter().map(|s| s.position).collect(); tables.push(if overlayer[i] == was[i] && overlayer != was.as_slice() '
     '{ self.evaluate(&was)?.sites[request.bulk.len() + i].clone() } else { table(&slab, i, &self.energies, request.l_max, format!("O{i}"))? });'),
    (JOB + 'aba', PHSH, 'muffin_tin(&self.z, s, s.position)).collect();', 'Site { radius: request.bulk[0].radius / BOHR_ANGSTROM, ..muffin_tin(&self.z, s, s.position) }).collect();'),
    (JOB + 'aba', PHSH, 'muffin_tin(&self.z, s, s.position)).collect();', 'Site { kind: 0, ..muffin_tin(&self.z, s, s.position) }).collect();'),
    (JOB + 'aba', PHSH, 'k as f64 * a3[x]', 'k as f64 * [0.0, 0.0, -a1[0]][x]'),
    (JOB + 'aba', PHSH, 'position.map(|x| x + 0.0);', 'position.map(|x| (x * 100.0).round() / 100.0);'),
    (JOB + 'surface', PHSH, 'k as f64 * a3[x]', 'k as f64 * [0.0, 0.0, a3[2]][x]'),
    (JOB + 'surface', PHSH, 'in &self.copies {', 'in &self.copies[..1] {'),
    (JOB + 'surface', PHSH, 'same_constant(&request, &crystal)?;\n    let energies', 'same_constant(&request, &crystal)?;\n    let [[a, b], [c, d]] = request.superstructure;\n    let request = RequestV1 { superstructure: [[a, c], [b, d]], ..request };\n    let energies'),
    (JOB + 'surface', PHSH, 'table(&crystal, i,', 'table(&crystal, 0,'),
    (JOB + 'aba', PHSH, 'Some(&self.bulk))', 'Some(&self.bulk)).and_then(|_| crystal(&self.atoms, &cell, &sites, &CrystalOptions { slab: phaseshifts::SlabConstant::Planes, ..CrystalOptions::default() }, None))'),
    (JOB + 'aba', PHSH, 'list.push(energy - vr);', 'list.push(energy + vr);'),
    (JOB + 'aba', PHSH, 'let mut list = vec![energy - step - vr];\n    for _ in 0..=energies.count {', 'let mut list = vec![];\n    for _ in 0..energies.count {'),
    (JOB + 'bytes', PHSH, 'c.to_bits() != crystal.summary.constant.to_bits()', '(c - crystal.summary.constant).abs() > 1e-6'),
    (JOB + 'bytes', PHSH, '*x += 0.0);', '*x += -0.0);'),
    (JOB + 'bytes', PHSH, 'floats(out, &[x + 0.0])', 'floats(out, &[*x])'),
    (JOB + 'refuse', PHSH, 'Error::Overlap | Error::SamePlace', 'Error::Overlap'),
    (JOB + 'refuse', PHSH, '== ("overlap", "slab")', '== ("overlap", "bulk")'),
    (JOB + 'refuse', PHSH, 'coherence >= 0.99', 'coherence >= 0.9'),
    (JOB + 'refuse', PHSH, 'FRAC_PI_4', 'PI'),
    (JOB + 'refuse', PHSH, 'x.abs() > 100.0), "position", "a cell', 'x.abs() > 1e13), "position", "a cell'),
    # phsh-job: the warnings of the core stop a calculation or are handed on
    (JOB + 'warnings', PHSH, 'const STOP', 'const STOP'),  # nothing changed: must pass
    (JOB + 'warnings', PHSH, 'sum & *warning as i32 != 0).collect()', 'sum & *warning as i32 == -1).collect()'),
    (JOB + 'warnings', PHSH, 'warnings("slab", slab.summary.warnings)?', '0'),
    (JOB + 'warnings', PHSH, 'warnings("bulk", crystal.summary.warnings)?', '0'),
    (JOB + 'warnings', PHSH, '(Warning::ThinSlab, "thin_slab")', '(Warning::ThinSlab, "slab_not_bulk")'),
    (JOB + 'warnings', PHSH, 'int(&mut out, r.slab_warnings);', 'int(&mut out, r.bulk_warnings);'),
    ('cargo test --release --quiet -p phsh-job --lib', PHSH, '(Warning::InnerError, "inner_error")', '(Warning::Dipole, "inner_error")'),
    # phsh-job-c and the ways of job-c/tests/parity.sh.
    (JOB_C, 'job-c/src/lib.rs', 'PSF1', 'PSF1'),  # nothing changed: must pass
    (JOB_C, 'job-c/src/lib.rs', 'r.0.is_empty().then_some(request)', 'Some(request)'),
    (JOB_C, 'job-c/src/lib.rs', '_ => return None,', '_ => None,'),
    (JOB_C, 'job-c/src/lib.rs', 'out.push(failure.forbidden() as u8);', 'out.push(0);'),
    (JOB_C, 'job-c/src/lib.rs', 'core.to_be_bytes()', 'core.to_le_bytes()'),
    (JOB_C, 'job-c/src/lib.rs', 'let bytes = std::slice::from_raw_parts(request, length);\n    status(failure',
     'let bytes = std::slice::from_raw_parts(request, length - 1);\n    status(failure'),
    (JOB_C, 'job-c/src/lib.rs', 'if !(usable(prepared, 1) && usable(positions, atoms)) {',
     'if !(usable(prepared, 1) && !positions.is_null()) {'),
    (PARITY, 'job-c/tests/drivers/direct.rs', 'phsh_job', 'phsh_job') ,  # nothing changed: must pass
    (PARITY, 'job-c/tests/drivers/c.c', 'size_t vr_at = length;\n        put_float(number());',
     'size_t vr_at = length;\n        put_float(-number());'),  # vr with the other sign
    (PARITY, 'job-c/tests/drivers/direct.rs', 'radius: next(words) }',
     'radius: f64::from_bits(next::<f64>(words).to_bits() + 1) }'),  # one ulp in a radius
    (PARITY, 'job-c/tests/drivers/node.mjs', 'surface.evaluate(c.B).bytes', 'a'),  # the trial before
    (PARITY, 'job-c/web/job.ts', 'return this.wasm.memory.buffer;',
     'return ((this as any).seen ??= this.wasm.memory.buffer);'),  # a view from before the memory grew
    (PARITY, 'job-c/tests/drivers/c.c', 'if (phsh_job_interface() != PHSH_JOB_INTERFACE) {',
     'if (0) {'),  # another interface is not refused
    (PARITY, 'job-c/tests/drivers/c.c', 'line(stop, "A", result);', 'line(stop, "a", result);'),
    (PARITY, 'job-c/tests/drivers/node.mjs', 'bulk=${t.bulkWarnings} slab=${t.slabWarnings}',
     'bulk=${t.slabWarnings} slab=${t.bulkWarnings}'),
    (PARITY, 'job-c/tests/drivers/direct.rs', 'response.bulk_warnings, response.slab_warnings',
     'response.slab_warnings, response.bulk_warnings'),  # not the expected numbers
    (PARITY, 'job-c/tests/cases.json', '"stops": "thin_slab"', '"stops": "slab_not_bulk"'),  # another stop
    # job.ts with a stand-in for the module, no cargo
    (INPUT, 'job-c/web/job.ts', 'export function encodeRequest', 'export function encodeRequest'),  # must pass
    (INPUT, 'job-c/web/job.ts', ' && value.length === 3 ?', ' ?'),
    (INPUT, 'job-c/web/job.ts', 'if (typeof value !== "number")', 'if (value === null)'),
    # without the array check, but no read of a missing a: only the object like an array passes
    (INPUT, 'job-c/web/job.ts', '!Array.isArray(a) || a.length !== 3', '(a as any)?.length !== 3'),
    (INPUT, 'job-c/web/job.ts', 'vector(`${list}[${String(i)}].position`, site.position)', 'site.position'),
    (INPUT, 'job-c/web/job.ts', 'view.setFloat64(0, x + 0);', 'view.setFloat64(0, x || 0);'),  # NaN lost
    (INPUT, 'job-c/web/job.ts', 'view.setFloat64(0, x + 0);', 'view.setFloat64(0, x);'),  # -0 kept
    (INPUT, 'job-c/web/job.ts', 'view.setFloat64(8 * i, x, true);', 'view.setFloat64(8 * i, x || 0, true);'),
    (INPUT, 'job-c/web/job.ts', 'Array.from(positions, (row, i) =>', 'positions.map((row, i) =>'),
    (INPUT, 'job-c/web/job.ts', 'if (pointer === 0) {', 'if (pointer === 0 && held) {'),
    (INPUT, 'job-c/web/job.ts', 'this.cleanup(() => this.wasm.phsh_job_free(...held), true);', ''),
    (INPUT, 'job-c/web/job.ts', 'this.stopped = true;', ''),
    (INPUT, 'job-c/web/job.ts', 'if (this.stopped) return;', ''),
    (INPUT, 'job-c/web/job.ts', 'if (!failed) throw error;', 'throw error;'),
    (INPUT, 'job-c/web/job.ts', 'const length = this.enter(() => this.wasm.phsh_job_length(result));',
     'const length = this.wasm.phsh_job_length(result);'),
    (INPUT, 'job-c/web/job.ts', 'this.cleanup(() => this.wasm.phsh_job_free_prepared(prepared), false);',
     'this.wasm.phsh_job_free_prepared(prepared);'),
    (INPUT, 'job-c/web/job.ts', 'x.length !== 2', 'x.length < 2'),  # long rows pass
    (INPUT, 'job-c/web/job.ts', '!Array.isArray(x) || x.length !== 2', '(x as any)?.length !== 2'),
    (INPUT, 'job-c/web/job.ts', 'number("each entry of superstructure", x)', '(x as number)'),
    (INPUT, 'job-c/web/job.ts', 'request.superstructure === undefined', '!request.superstructure'),  # null passes
    (INPUT, 'job-c/web/job.ts', 'pair(value)\n    .flatMap(pair)', 'pair(value)\n    .reverse()\n    .flatMap(pair)'),
    (INPUT, 'job-c/web/job.ts', 'if (typeof label !== "string")', 'if (label === undefined)'),
    # the number 2 of the interface and the two warning numbers behind the rows
    (INPUT, 'job-c/web/job.ts', 'phsh_job_interface() !== 2)', 'phsh_job_interface() < 1)'),
    (INPUT, 'job-c/web/job.ts', 'if (r.left() !== 8)', 'if (r.left() < 0)'),
    (INPUT, 'job-c/web/job.ts', 'bulkWarnings: r.int(), slabWarnings: r.int()',
     'slabWarnings: r.int(), bulkWarnings: r.int()'),
    (INPUT, 'job-c/include/phsh_job.h', '#define PHSH_JOB_INTERFACE 2', '#define PHSH_JOB_INTERFACE 1'),
    (JOB_C, 'job-c/src/lib.rs', 'const INTERFACE: i32 = 2;', 'const INTERFACE: i32 = 1;'),
    # Wrong output mappings of the class Surface and of the program phsh. Only the intended failure counts: a fifth
    # value has the lines which the output must have and the only form of a line with FAIL:, ERROR: or cli DIFFERENT,
    # or, for phsh, all of its lines
    (SURFACE + f'{WARNED} {ARRAYS}', 'python/src/lib.rs', MEAN, MEAN,  # must pass
     ([rf'{WARNED} \(.*\) \.\.\. ok', rf'{ARRAYS} \(.*\) \.\.\. ok', r'Ran 2 tests in .*', r'OK'], None)),
    (SURFACE + WARNED, 'python/src/lib.rs',
     'bulk_warnings: tables.bulk_warnings,\n            slab_warnings: tables.slab_warnings,',
     'bulk_warnings: tables.slab_warnings,\n            slab_warnings: tables.bulk_warnings,',
     ([rf'{WARNED} \(.*\) \.\.\. FAIL', rf'FAIL: {WARNED} .*', r'Ran 1 test in .*', r'FAILED \(failures=1\)',
       r'AssertionError: Tuples differ: \(16, 24\) != \(24, 16\)'], rf'FAIL: {WARNED} .*')),
    (SURFACE + ARRAYS, 'python/src/lib.rs', MEAN, 'mean_rad: part(|p| p.up)?,',
     ([rf'{ARRAYS} \(.*\) \.\.\. FAIL', rf'FAIL: {ARRAYS} .*', r'Ran 1 test in .*', r'FAILED \(failures=1\)',
       r'Arrays are not equal', r'mean_rad'], rf'FAIL: {ARRAYS} .*')),
    (CLI, 'cli/src/check.rs', LABELS, LABELS,  # must pass
     ([], None, ['cli: 235 checks, 0 not passed', *REPORT])),
    (CLI, 'cli/src/check.rs', LABELS, '("bulk", response.slab_warnings), ("slab", response.bulk_warnings)',
     ([], None, SWAPPED)),
    (CLI, 'cli/src/tables.rs', '.map(|p| p.mean).collect();', '.map(|p| p.up).collect();', ([], None, TABLES)),
]


def unintended(run, passes, needed, allowed, whole=None):
    """Why the run of a test is not the intended one, or None. Each pattern is for a whole line. `whole`: all lines
    of the output besides PROGRESS, each as often as it is there, in any order."""
    lines = (run.stdout + run.stderr).splitlines()
    if any('could not compile' in line for line in lines):
        return 'nothing was built'
    if run.returncode != (0 if passes else 1):
        return f'exit {run.returncode}'
    for pattern in needed:
        if not any(re.fullmatch(pattern, line) for line in lines):
            return f'no line {pattern}'
    if whole is not None:
        for start in PROGRESS:
            first = next((line for line in lines if line.startswith(start)), None)
            if first is None:
                return f'no line {start}'
            lines.remove(first)
        more, less = Counter(lines) - Counter(whole), Counter(whole) - Counter(lines)
        if more or less:
            return f'{sum(more.values())} lines too many, {sum(less.values())} missing: {next(iter(more or less))}'
        return None
    other = [line for line in lines if re.match('FAIL:|ERROR:|cli DIFFERENT', line)]
    other = [line for line in other if not (allowed and re.fullmatch(allowed, line))]
    return f'another failure: {other[0]}' if other else None


here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
copy = os.path.join(os.path.abspath(sys.argv[1]), 'phaseshifts-can-fail')
os.environ['CARGO_TARGET_DIR'] = build = copy + '-build'  # never mixed with the normal build
texts = {file: open(os.path.join(here, file)).read() for _, file, *_ in CHANGES}
wrong = [f'change {number}: {texts[file].count(old)} times in {file}: {old}'
         for number, (_, file, old, new, *_) in enumerate(CHANGES, 1) if old != new and texts[file].count(old) != 1]
if wrong:
    sys.exit('Each old text must be there exactly once, otherwise the change proves nothing:\n' + '\n'.join(wrong))
first, last = (int(x) for x in sys.argv[2:4]) if len(sys.argv) > 3 else (1, len(CHANGES))
bad = 0
for number, (test, file, old, new, *intended) in list(enumerate(CHANGES, 1))[first - 1:last]:
    shutil.rmtree(copy, ignore_errors=True)
    # copy() gives new times to all files, otherwise cargo keeps the build of the change before
    shutil.copytree(here, copy, ignore=shutil.ignore_patterns('.git', 'target'), copy_function=shutil.copy)
    path = os.path.join(copy, file)
    open(path, 'w').write(texts[file].replace(old, new))
    run = subprocess.run(test, shell=True, cwd=copy, capture_output=True, text=True)
    output = run.stdout + run.stderr
    found = run.returncode != 0 and 'could not compile' not in output
    why = unintended(run, old == new, *intended[0]) if intended else None
    bad += why is not None if intended else found == (old == new)
    reason = [x.strip() for x in output.splitlines() if 'panicked' in x or 'different' in x or 'status' in x or 'rror:' in x]
    print(f'{number:2} {"fails" if found else "passes"}: {file}: {old} -> {new}\n     {test}: {" | ".join(reason)[:170]}')
    if intended:
        print(f'     {"as intended" if why is None else "NOT AS INTENDED: " + why}')
shutil.rmtree(copy, ignore_errors=True)
shutil.rmtree(build, ignore_errors=True)
print('as expected' if bad == 0 else f'{bad} NOT AS EXPECTED')
sys.exit(bad)
