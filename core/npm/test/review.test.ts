import assert from "node:assert/strict";
import { test } from "node:test";
import {
  Atom,
  Site,
  Potential,
  crystal,
  freeAtom,
  phases,
  makeContinuous,
  init,
  configuration,
} from "../.work/package/dist/index.js";

await init();
const length = { lengthUnit: "angstrom" } as const;
const energy = { energyUnit: "hartree" } as const;
const h = 3.615 / 2;
const cell = [
  [0, h, h],
  [h, 0, h],
  [h, h, 0],
] as const;
const copper = freeAtom(29);
const atom = copper.atom();
const site = new Site([0, 0, 0], 0);
const solid = crystal([atom], cell, [site], length);
const potential = solid.potential(0);
const energies = solid.energiesHartree([50, 100], { energyUnit: "ev" });

const mistakes: [string, string, () => unknown][] = [
  ["modle", "model", () => freeAtom(29, 0, null, { ...{ modle: "hartree_fock" }, step: 0.0125 })],
  [
    "sphere",
    "sphereBohr",
    () => freeAtom(9, -1, null, { model: "hartree_fock", ...{ sphere: [1, 2] } }),
  ],
  [
    "speed_of_light",
    "speedOfLight",
    () => phases(potential, energies, 1, { ...energy, ...{ speed_of_light: 1e6 } }),
  ],
  [
    "relativistic_outside",
    "relativisticOutside",
    () => phases(potential, energies, 1, { ...energy, ...{ relativistic_outside: false } }),
  ],
  ["exchnage", "exchange", () => crystal([atom], cell, [site], { ...length, ...{ exchnage: 1 } })],
  [
    "raduis",
    "radius",
    () =>
      crystal([atom], cell, [{ position: site.position, kind: 0, radius: 0, ...{ raduis: 2 } }], length),
  ],
  [
    "electons",
    "electrons",
    () => crystal([Object.assign({}, atom, { electons: 28 })], cell, [site], length),
  ],
  ["length_unit", "lengthUnit", () => new Atom([], [], 1, 1, { ...length, ...{ length_unit: "bohr" } })],
  [
    "exetnd",
    "extend",
    () => new Potential([], [], 1, { ...length, ...energy, charge: 0, ...{ exetnd: true } }),
  ],
  [
    "energy_unit",
    "energyUnit",
    () => solid.energiesHartree([1], { ...energy, ...{ energy_unit: "ev" } }),
  ],
  [
    "raduisBohr",
    "radiusBohr",
    () => phases(Object.assign({}, potential, { raduisBohr: 1 }), energies, 0, energy),
  ],
  ["unrelatedName", "", () => freeAtom(1, 0, null, { step: 0.0125, ...{ unrelatedName: 0 } })],
];
for (const [key, correct, call] of mistakes) {
  await test("reject unknown key " + key, () => {
    assert.throws(call, (e: unknown) => {
      assert.ok(e instanceof TypeError);
      assert.ok(e.message.includes(key), e.message);
      assert.ok(e.message.includes(correct), e.message);
      return true;
    });
  });
}

await test("assigning any field of a calculation record throws", () => {
  for (const record of [
    site,
    site.position,
    atom,
    potential,
    copper,
    copper.summary,
    copper.levels,
    ...copper.levels,
    solid,
    solid.summary,
    solid.summary.cellBohr,
    ...solid.summary.cellBohr,
    solid.spheres,
    ...solid.spheres,
    solid.spheres[0].positionBohr,
    solid.curves(0),
  ]) {
    for (const key of Object.keys(record)) {
      assert.throws(() => Object.assign(record, { [key]: 123 }), TypeError, key);
    }
    assert.ok(Object.isFrozen(record));
  }
  const changed = new Site(site.position, site.kind, 1);
  assert.equal(crystal([atom], cell, [changed], length).spheres[0].radiusBohr, 1 / 0.529177210544);
});

await test("repeated reads return one copy per array", () => {
  const p = phases(potential, energies, 1, energy);
  const [continuous] = makeContinuous(p);
  for (const item of [site, atom, potential, copper, solid, solid.curves(0), p, continuous]) {
    for (const key of Object.keys(item)) {
      const copies = new Set(Array.from({ length: 10 }, () => Reflect.get(item, key) as unknown));
      assert.equal(copies.size, 1, key);
    }
  }
  assert.equal(solid.curves(0).vHartree, solid.curves(0).vHartree);
});

await test("reading a phase in a loop costs at most 20 times a cached read", (t) => {
  const well = new Potential([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7], new Float64Array(7).fill(-1), 0.65, {
    ...energy,
    lengthUnit: "bohr",
    charge: 0,
  });
  const p = phases(
    well,
    Array.from({ length: 5000 }, (_, i) => 1 + i * 0.001),
    10,
    energy,
  );
  const column = p.meanRad;
  assert.ok(column === p.meanRad, "a second read must not copy 55000 values");
  const sum = (cached: boolean) => {
    let total = 0;
    for (let i = 0; i < column.length; i++) total += cached ? column[i] : p.meanRad[i];
    return total;
  };
  const expected = sum(true);
  assert.equal(sum(false), expected);
  const time = (cached: boolean) => {
    const start = performance.now();
    for (let i = 0; i < 50; i++) assert.equal(sum(cached), expected);
    return performance.now() - start;
  };
  // Use the fastest of three runs so a pause on a busy machine does not fail the test.
  const cached = Math.min(time(true), time(true), time(true));
  const direct = Math.min(time(false), time(false), time(false));
  t.diagnostic(
    `50 reads of 55000 phases: ${direct.toFixed(2)} ms direct, ${cached.toFixed(2)} ms cached`,
  );
  assert.ok(direct <= 20 * cached);
});

await test("plotting a crystal cannot edit its potential or energy reference", () => {
  const sample = crystal([atom], cell, [site], length);
  const run = () => phases(sample.potential(0), energies, 1, energy).meanRad;
  const before = run();
  const c = sample.curves(0);
  const v = c.vHartree;
  for (let i = 0; i < v.length; i++) v[i] += sample.summary.constantHartree;
  assert.deepEqual(run(), before);
  assert.equal(c, sample.curves(0));
  const info = sample.summary;
  assert.equal(Reflect.set(info, "constantHartree", 123), false);
  Reflect.set(info.cellBohr[0], 0, 123);
  assert.equal(sample.summary.cellBohr[0][0], 0);
  assert.deepEqual(sample.energiesHartree([50, 100], { energyUnit: "ev" }), energies);
  const spheres = sample.spheres;
  assert.equal(Reflect.set(spheres[0], "radiusBohr", 123), false);
  Reflect.set(spheres[0].positionBohr, 0, 123);
  assert.equal(sample.spheres[0].positionBohr[0], 0);
  assert.deepEqual(run(), before);
});

await test("free atom data and retained crystal inputs are separate", () => {
  const a = freeAtom(1);
  const expected = a.atom();
  a.rBohr.fill(0);
  a.densityPerBohr3.fill(0);
  assert.equal(Reflect.set(a.summary, "charge", 0), false);
  assert.equal(Reflect.set(a.levels[0], "n", 10), false);
  assert.equal(a.levels[0].n, 1);
  const input = a.atom();
  assert.deepEqual(input.rBohr, expected.rBohr);
  assert.deepEqual(input.densityPerBohr3, expected.densityPerBohr3);
  assert.equal(input.protons, 1);
  const origin = new Site([0, 0, 0], 0);
  const run = () => crystal([input], cell, [origin], length).summary;
  const before = run();
  input.rBohr.fill(0);
  input.densityPerBohr3.fill(0);
  Reflect.set(origin.position, 0, 1);
  assert.deepEqual(run(), before);
});

await test("edits to public arrays leave the potential intact and reach makeContinuous", () => {
  const v = solid.potential(0);
  const run = () => phases(v, energies, 1, energy);
  const p = run();
  const before = p.meanRad.slice();
  v.vHartree.fill(0);
  assert.deepEqual(run().meanRad, before);
  p.meanRad[0] += Math.PI;
  assert.equal(p.meanRad[0], before[0] + Math.PI);
  for (const key of Object.keys(p) as (keyof typeof p)[]) {
    if (key === "lMax") continue;
    p[key] = p[key].slice();
    p[key][0] += 0.01;
    const [continuous] = makeContinuous(p);
    assert.equal(continuous[key][0], p[key][0], key);
    assert.notEqual(continuous[key].buffer, p[key].buffer);
  }
  p.lMax = 0;
  assert.throws(() => makeContinuous(p), /finite values/);
  assert.deepEqual(run().meanRad, before);
});

await test("loader accepts string URLs", async () => {
  await init(new URL("../.work/package/dist/core.wasm", import.meta.url).href);
  assert.deepEqual(configuration(1), [[1, 0, 1]]);
});
await test("loader identifies HTML and suggests how to fix the URL", async () => {
  await assert.rejects(
    init(new TextEncoder().encode("  <!doctype html><title>app</title>")),
    /HTML.*\.wasm/i,
  );
});
await test("loader identifies invalid binary data", async () => {
  await assert.rejects(init(Uint8Array.of(1, 2, 3)), /3 bytes.*\.wasm/i);
});
await test("negative angular momentum reports the lower limit", () => {
  assert.throws(() => phases(potential, energies, -1, energy), /0 to 100/);
});

await test("options must be plain objects, including when a name is inherited", () => {
  class Options {
    get modle() {
      return "hartree_fock";
    }
  }
  const plain = /options.*plain object/i;
  const inherited = { ...energy, ...length, charge: 0 };
  Object.setPrototypeOf(inherited, { modle: "local" });
  assert.throws(() => freeAtom(1, 0, null, Object.create({ modle: "local" }) as object), plain);
  // @ts-expect-error Check a class instance passed from JavaScript.
  assert.throws(() => freeAtom(1, 0, null, new Options()), plain);
  assert.throws(() => new Atom([], [], 1, 1, inherited), plain);
  assert.throws(() => new Potential([], [], 1, inherited), plain);
  assert.throws(() => crystal([atom], cell, [site], inherited), plain);
  assert.throws(() => solid.energiesHartree([1], inherited), plain);
  assert.throws(() => phases(potential, energies, 0, inherited), plain);
  const bare = { ...energy };
  Object.setPrototypeOf(bare, null);
  assert.deepEqual(phases(potential, energies, 0, bare), phases(potential, energies, 0, energy));
});

await test("missing or invalid options identify the expected object", () => {
  // @ts-expect-error JavaScript callers can omit the energy options.
  assert.throws(() => phases(potential, energies, 0), /options.*plain object.*energyUnit/i);
  for (const bad of [null, 7, "ev", []]) {
    // @ts-expect-error Check invalid options before reading keys.
    assert.throws(() => crystal([atom], cell, [site], bad), /options.*plain object.*lengthUnit/i);
  }
  assert.throws(
    () => phases(potential, energies, 0, { ...energy, ...{ typo: true } }),
    /typo.*energyUnit.*speedOfLight.*tolerance.*relativisticOutside/,
  );
});

await test("loader preserves a browser policy error and identifies the WebAssembly directive", async (t) => {
  const reason = "WebAssembly.compile(): call to WebAssembly.compile() blocked by CSP";
  const error = new WebAssembly.CompileError(reason);
  t.mock.method(WebAssembly, "compile", () => {
    throw error;
  });
  await assert.rejects(init(), (e: unknown) => {
    assert.ok(e instanceof WebAssembly.CompileError);
    assert.equal(e.cause, error);
    assert.ok(e.message.includes(reason), e.message);
    assert.match(e.message, /'wasm-unsafe-eval'/);
    assert.doesNotMatch(e.message, /bundler|invalid WebAssembly/);
    return true;
  });
});
