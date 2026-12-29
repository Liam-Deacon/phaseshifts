// Same output as examples/dump.rs, from the WebAssembly module: node check.mjs module folder names...
// With "time" as the only name it measures the time per phase, with "crystals" as the first name
// the other names are crystals which examples/dump.rs wrote into the folder, and with "atoms" the folder
// is a file with free atoms.
import { readFileSync } from 'node:fs';

const [, , file, folder, ...names] = process.argv;
const { instance } = await WebAssembly.instantiate(readFileSync(file), {});
const lib = instance.exports;
if (lib.phaseshifts_interface() !== 3) throw new Error('the structures below are of another version');

function check(status) {
  if (status === 0) return;
  const text = new Uint8Array(lib.memory.buffer).subarray(lib.phaseshifts_message(status));
  throw new Error(new TextDecoder().decode(text.subarray(0, text.indexOf(0))));
}

function solve(charge, radius, c, r, v, energies, lMax, continuous) {
  if (r.length !== v.length) throw new Error('one potential value for each radius is needed');
  const values = energies.length * (lMax + 1);
  const bytes = 8 * (r.length + v.length + energies.length) + 24 + 48 * values;
  const start = bytes < 2 ** 31 ? lib.phaseshifts_alloc(bytes) : 0; // larger numbers lose bits in the call
  if (start === 0) throw new Error('not enough memory');
  try {
    const pr = start;
    const pv = pr + 8 * r.length;
    const pe = pv + 8 * v.length;
    const options = pe + 8 * energies.length;
    const out = options + 24;
    new Float64Array(lib.memory.buffer, start, r.length + v.length + energies.length).set([...r, ...v, ...energies]);
    lib.phaseshifts_defaults(options);
    new Float64Array(lib.memory.buffer, options, 1)[0] = c;
    check(lib.phaseshifts_solve(pr, pv, r.length, charge, radius, pe, energies.length, lMax, options, out));
    if (continuous) check(lib.phaseshifts_make_continuous(out, pe, energies.length, lMax, 0));
    return new DataView(lib.memory.buffer.slice(out, out + 48 * values)); // a copy
  } finally {
    lib.phaseshifts_free(start, bytes);
  }
}

const bits = (view, at, count) =>
  Array.from({ length: count }, (_, k) => ` ${view.getBigUint64(at + 8 * k, true).toString(16).padStart(16, '0')}`).join('');

// Potentials of the crystals in the text files, see tests/common/crystals.rs. The structures
// have the layout of include/phaseshifts.h with pointers of 4 bytes.
function crystals(names) {
  const lines = [];
  let before = null; // copies of the summary and the spheres of the crystal before
  for (const name of names) {
    const x = readFileSync(`${folder}/${name}.txt`, 'utf8').trim().split(/\s+/).map(Number);
    let at = 0;
    const take = (k) => x.slice(at, (at += k));
    const pointers = [];
    const alloc = (bytes) => {
      const start = lib.phaseshifts_alloc(bytes);
      if (start === 0) throw new Error('not enough memory');
      pointers.push([start, bytes]);
      return start;
    };
    const doubles = (list) => {
      const start = alloc(8 * list.length);
      new Float64Array(lib.memory.buffer, start, list.length).set(list);
      return start;
    };
    const copy = (bytes) => {
      const start = alloc(bytes.length);
      new Uint8Array(lib.memory.buffer, start, bytes.length).set(bytes);
      return start;
    };
    const [atomCount, vectorCount, siteCount] = take(3);
    const atoms = Array.from({ length: atomCount }, () => {
      const [points, charge, electrons] = take(3);
      return { points, charge, electrons, r: doubles(take(points)), density: doubles(take(points)) };
    });
    const pa = alloc(32 * atomCount);
    const cell = doubles(take(3 * vectorCount));
    const sites = Array.from({ length: siteCount }, () => take(5));
    const ps = alloc(40 * siteCount);
    const [exchange, first, maxError, points, constant, slab, overlap, bulk] = take(8);
    const po = alloc(40);
    const input = alloc(36);
    const summary = alloc(216);
    const spheres = alloc(80 * siteCount);
    const length = 4 * points * siteCount;
    const curves = alloc(8 * length);
    const fault = alloc(16);
    const bulkSummary = bulk ? copy(before.summary) : 0;
    const bulkSpheres = bulk ? copy(before.spheres) : 0;
    let view = new DataView(lib.memory.buffer);
    atoms.forEach((a, i) => {
      [a.r, a.density, a.points].forEach((value, k) => view.setUint32(pa + 32 * i + 4 * k, value, true));
      [a.charge, a.electrons].forEach((value, k) => view.setFloat64(pa + 32 * i + 16 + 8 * k, value, true));
    });
    sites.forEach(([a, b, c, radius, kind], i) => {
      [a, b, c, radius].forEach((value, k) => view.setFloat64(ps + 40 * i + 8 * k, value, true));
      view.setUint32(ps + 40 * i + 32, kind, true);
    });
    lib.phaseshifts_crystal_defaults(po);
    if (view.getInt32(po + 24, true) !== 600) throw new Error('wrong default options');
    [exchange, first, maxError].forEach((value, k) => view.setFloat64(po + 8 * k, value, true));
    [points, constant, slab, overlap].forEach((value, k) => view.setInt32(po + 24 + 4 * k, value, true));
    const values = [pa, atomCount, cell, vectorCount, ps, siteCount, po, bulkSummary, bulkSpheres];
    values.forEach((value, k) => view.setUint32(input + 4 * k, value, true));
    const status = lib.phaseshifts_crystal(input, summary, spheres, curves, length, fault);
    view = new DataView(lib.memory.buffer); // the memory can have grown
    if (status !== 0) {
      const [i, j] = [8, 12].map((k) => view.getInt32(fault + k, true));
      lines.push(`${name} status ${status} ${i} ${j}${bits(view, fault, 1)}`);
    } else {
      const integers = (start) => ` ${view.getInt32(start, true)} ${view.getInt32(start + 4, true)}`;
      lines.push(`${name}${bits(view, summary, 26)}${integers(summary + 208)}`);
      for (let i = 0; i < siteCount; i++) {
        const sphere = spheres + 80 * i;
        lines.push(`${name}${bits(view, sphere, 9)}${integers(sphere + 72)}`);
        for (let k = 0; k < points; k++)
          lines.push(name + [0, 1, 2, 3].map((part) => bits(view, curves + 8 * ((4 * i + part) * points + k), 1)).join(''));
      }
      const last = siteCount - 1;
      const charge = view.getFloat64(spheres + 80 * last + 32, true);
      const radius = view.getFloat64(spheres + 80 * last + 24, true);
      const zero = view.getFloat64(summary, true);
      const part = (k) => Array.from(new Float64Array(lib.memory.buffer, curves + 8 * (4 * last + k) * points, points));
      const phases = solve(charge, radius, 137.035999177, part(0), part(1), [1 - zero, 4 - zero], 4, false);
      for (let k = 0; k < phases.byteLength; k += 48) lines.push(`${name}${bits(phases, k, 6)}`);
      const memory = (start, size) => new Uint8Array(lib.memory.buffer.slice(start, start + size));
      before = { summary: memory(summary, 216), spheres: memory(spheres, 80 * siteCount) };
    }
    pointers.forEach(([start, bytes]) => lib.phaseshifts_free(start, bytes));
  }
  process.stdout.write(lines.join('\n') + '\n');
}

// The shells of the table, and the free atoms of a file. Structures as in include/phaseshifts.h.
function freeAtoms(file) {
  const lines = [];
  const [shells, options, summary, levels, fault] = [16 * 26, 48, 112, 32 * 44, 16].map(lib.phaseshifts_alloc);
  for (let z = 0; z <= 104; z++) {
    for (let charge = -2; charge <= 7; charge++) {
      const count = lib.phaseshifts_configuration(z, charge, shells);
      const view = new DataView(lib.memory.buffer, shells);
      const text = Array.from({ length: count }, (_, i) => {
        const [n, l] = [0, 4].map((k) => view.getUint32(16 * i + k, true));
        return ` ${n} ${l} ${view.getFloat64(16 * i + 8, true)}`;
      });
      lines.push(`shells ${z} ${charge}${text.join('')}`);
    }
  }
  for (const line of readFileSync(file, 'utf8').trim().split('\n').slice(1)) {
    const [name, ...x] = line.split(' ').map((word, i) => (i === 0 ? word : Number(word)));
    const count = (x.length - 9) / 3;
    lib.phaseshifts_free_atom_defaults(options);
    let view = new DataView(lib.memory.buffer);
    if (view.getInt32(options + 44, true) !== 100) throw new Error('wrong default options');
    x.slice(2, 7).forEach((value, k) => view.setFloat64(options + 8 * k, value, true));
    x.slice(7, 9).forEach((value, k) => view.setInt32(options + 40 + 4 * k, value, true));
    for (let i = 0; i < count; i++) {
      const [n, l, electrons] = x.slice(9 + 3 * i);
      view.setUint32(shells + 16 * i, n, true);
      view.setUint32(shells + 16 * i + 4, l, true);
      view.setFloat64(shells + 16 * i + 8, electrons, true);
    }
    const room = 12500;
    const table = lib.phaseshifts_alloc(16 * room);
    const density = table + 8 * room;
    const given = count ? shells : 0;
    const status = lib.phaseshifts_free_atom(x[0], x[1], given, count, options, summary, levels, table, density, room, fault);
    view = new DataView(lib.memory.buffer);
    const integers = (start, k) => Array.from({ length: k }, (_, i) => ` ${view.getInt32(start + 4 * i, true)}`).join('');
    if (status !== 0) {
      lines.push(`${name} status ${status}${integers(fault + 8, 2)}${bits(view, fault, 1)}`);
    } else {
      lines.push(`${name}${bits(view, summary, 12)}${integers(summary + 96, 3)}`);
      const [points, levelCount] = [100, 104].map((at) => view.getInt32(summary + at, true));
      for (let i = 0; i < levelCount; i++)
        lines.push(`${name}${integers(levels + 32 * i, 3)}${bits(view, levels + 32 * i + 16, 2)}`);
      for (let i = 0; i < points; i++) lines.push(name + bits(view, table + 8 * i, 1) + bits(view, density + 8 * i, 1));
    }
    lib.phaseshifts_free(table, 16 * room);
  }
  process.stdout.write(lines.join('\n') + '\n');
}

/** Status for so many atoms that the arrays fit into the memory, but not the calculation. */
function manyAtoms(sites) {
  const mesh = Array.from({ length: 100 }, (_, i) => 0.001 * 1.1 ** i);
  const sizes = [800, 800, 32, 72, 40 * sites, 40, 36, 216, 80 * sites, 224 * sites];
  const [r, density, atom, cell, ps, po, input, summary, spheres, curves] = sizes.map(lib.phaseshifts_alloc);
  new Float64Array(lib.memory.buffer, r, 100).set(mesh);
  new Float64Array(lib.memory.buffer, density, 100).fill(0);
  new Float64Array(lib.memory.buffer, atom, 4).fill(0);
  new Uint32Array(lib.memory.buffer, atom, 3).set([r, density, 100]);
  new Float64Array(lib.memory.buffer, cell, 9).set([1, 0, 0, 0, 1, 0, 0, 0, 1]);
  new Float64Array(lib.memory.buffer, ps, 5 * sites).fill(0);
  lib.phaseshifts_crystal_defaults(po);
  new Int32Array(lib.memory.buffer, po + 24, 1)[0] = 7;
  new Uint32Array(lib.memory.buffer, input, 9).set([atom, 1, cell, 3, ps, sites, po, 0, 0]);
  const status = lib.phaseshifts_crystal(input, summary, spheres, curves, 28 * sites, 0);
  [r, density, atom, cell, ps, po, input, summary, spheres, curves].forEach((p, i) => lib.phaseshifts_free(p, sizes[i]));
  return status;
}

function read(name) {
  const x = readFileSync(`${folder}/${name}.txt`, 'utf8').trim().split(/\s+/).map(Number);
  const [charge, radius, c, n, m, lMax] = x;
  let at = 6;
  const take = (k) => x.slice(at, (at += k));
  return { charge, radius, c, lMax, r: take(n), v: take(n), energies: take(m) };
}

if (names[0] === 'crystals') {
  crystals(names.slice(1));
} else if (names[0] === 'atoms') {
  freeAtoms(folder);
} else if (names[0] === 'time') {
  const { charge, radius, r, v } = read('z29');
  const half = (list) => list.filter((_, i) => i % 2 === 0);
  const energies = Array.from({ length: 100 }, (_, i) => (20 + (580 * i) / 99) / 27.211386);
  let best = Infinity;
  for (let i = 0; i < 40; i++) {
    const start = performance.now();
    solve(charge, radius, 137.035999177, half(r), half(v), energies, 10, false);
    best = Math.min(best, performance.now() - start);
  }
  console.log(`WebAssembly in Node: ${best.toFixed(1)} ms for 100 energies and l = 0 to 10, ${((best / 2100) * 1e3).toFixed(1)} us for each of the 2100 phases`);
} else {
  const mesh = Array.from({ length: 1000 }, (_, i) => 0.001 * (i + 1));
  const flat = mesh.map(() => 0);
  const fails = (text, ...input) => {
    try {
      solve(0, 1, 137, ...input, 2, false);
    } catch (e) {
      if (e.message.includes(text)) return;
      throw e;
    }
    throw new Error(`no error: ${text}`);
  };
  fails('one potential value', mesh, flat.slice(1), [1]);
  fails('not enough memory', mesh, flat, { length: 5e7 });
  fails('finite number', [...mesh.slice(1), NaN], flat, [1]);
  const before = lib.memory.buffer.byteLength;
  for (let i = 0; i < 500; i++) fails('finite number', [...mesh.slice(1), NaN], flat, [1]);
  if (lib.memory.buffer.byteLength > before) throw new Error('memory is not free after a failed call');
  // after the test above, because it makes the memory much larger
  if (manyAtoms(250000) !== 34) throw new Error('too many atoms for the memory must be an error');
  const lines = [];
  for (const name of names) {
    const { charge, radius, c, lMax, r, v, energies } = read(name);
    for (const continuous of [false, true]) {
      const view = solve(charge, radius, c, r, v, energies, lMax, continuous);
      for (let at = 0; at < view.byteLength; at += 48) {
        lines.push(name + bits(view, at, 6));
      }
    }
  }
  process.stdout.write(lines.join('\n') + '\n');
}
