import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { test } from "node:test";
import {
  Atom,
  Site,
  Potential,
  PhaseShiftError,
  init,
  configuration,
  crystal,
  freeAtom,
  phases,
  makeContinuous,
} from "../.work/package/dist/index.js";

const length = { lengthUnit: "bohr" } as const;
const energy = { energyUnit: "hartree" } as const;
const mesh = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7];
const potential = new Potential(mesh, new Float64Array(7).fill(-1), 0.65, {
  ...length,
  ...energy,
  charge: 0,
});
const cell = [
  [0, 4, 4],
  [4, 0, 4],
  [4, 4, 0],
] as const;
const site = new Site([0, 0, 0], 0);

function fails(run: () => unknown, code: number, which?: number[]) {
  assert.throws(run, (e: unknown) => {
    assert.ok(e instanceof PhaseShiftError);
    assert.equal(e.code, code);
    assert.ok(e.message.length > 0);
    if (which) assert.deepEqual(e.which, which);
    return true;
  });
}

await test("initialisation accepts a file URL and bytes and checks the interface", async () => {
  const url = new URL("../.work/package/dist/core.wasm", import.meta.url);
  await init(url);
  assert.deepEqual(configuration(1), [[1, 0, 1]]);
  // An empty, valid module has no interface function.
  await assert.rejects(init(Uint8Array.of(0, 97, 115, 109, 1, 0, 0, 0)), /interface/);
  await init(readFileSync(url));
  assert.deepEqual(configuration(2), [[1, 0, 2]]);
});

await test("shells, charges and limits are checked before integers can wrap", () => {
  assert.equal(configuration(1, 7), null);
  assert.throws(() => configuration(1, 0.25), RangeError);
  assert.throws(() => configuration(2 ** 32 + 1), RangeError);
  assert.throws(() => freeAtom(1, 0, [[1.5, 0, 1]]), RangeError);
  assert.throws(() => freeAtom(1, 0, null, { sphereBohr: [0, 2] }), RangeError);
  fails(() => freeAtom(104), 35);
  fails(
    () =>
      freeAtom(3, 0, [
        [2, 0, 1],
        [1, 0, 1],
        [2, 0, 1],
      ]),
    36,
    [2, 0],
  );
  try {
    freeAtom(9, 0.5);
    assert.fail("A fractional charge needs shells");
  } catch (error) {
    assert.ok(error instanceof PhaseShiftError);
    assert.equal(error.code, 38);
    assert.equal(error.value, 0.5);
  }
});

await test("explicit units and copies for atom, site, crystal and potential", () => {
  const angstrom = 0.529177210544;
  const r = [angstrom];
  const density = [1 / (angstrom * angstrom * angstrom)];
  const atom = new Atom(r, density, 1, 1, { lengthUnit: "angstrom" });
  r[0] = 0;
  density[0] = 0;
  assert.equal(atom.rBohr[0], 1);
  assert.equal(atom.densityPerBohr3[0], 1);
  assert.throws(() => new Atom(mesh, [1], 1, 1, length), RangeError);
  assert.throws(() => new Site([0, 0, 0], 2 ** 32), RangeError);
  assert.throws(() => new Potential(mesh, [1], 1, { ...length, ...energy, charge: 0 }), RangeError);
  const v = new Potential([angstrom], [-2], angstrom, {
    charge: 0,
    lengthUnit: "angstrom",
    energyUnit: "rydberg",
  });
  assert.equal(v.rBohr[0], 1);
  assert.equal(v.radiusBohr, 1);
  assert.equal(v.vHartree[0], -1);
  const h = freeAtom(1);
  const input = h.atom();
  h.rBohr.fill(0);
  const solid = crystal([input], cell, [site], length);
  const inside = solid.energiesHartree([27.211386245981], { energyUnit: "ev" });
  assert.equal(inside[0], 1 - solid.summary.constantHartree);
  assert.deepEqual(inside, solid.energiesHartree([2], { energyUnit: "rydberg" }));
  const copy = solid.potential(0);
  solid.curves(0).rBohr.fill(0);
  assert.ok(copy.rBohr[0] > 0);
  assert.throws(() => solid.curves(1), RangeError);
  assert.throws(() => solid.potential(-1), RangeError);
  fails(() => crystal([input], cell, [site, site], length), 21);
  fails(() => crystal([input], cell, [site], { ...length, points: 1_000_001 }), 31);
});

await test("reject wrong or missing units even in plain JavaScript", () => {
  // @ts-expect-error Check the runtime guard for an absent unit.
  assert.throws(() => phases(potential, [1], 0, {}), /energyUnit/);
  // @ts-expect-error An energy cannot specify a lattice length.
  assert.throws(() => crystal([], cell, [site], { lengthUnit: "ev" }), /lengthUnit/);
  // @ts-expect-error The constructor needs both length and energy units.
  assert.throws(() => new Potential(mesh, mesh, 1, { charge: 0, lengthUnit: "bohr" }), /energyUnit/);
  // @ts-expect-error Reject coercion of text into a number.
  assert.throws(() => phases(potential, ["1"], 0, energy), TypeError);
  // @ts-expect-error A density requires a length unit.
  assert.throws(() => new Atom(mesh, mesh, 1, 1, { lengthUnit: "hartree" }), TypeError);
});

await test("phase errors identify the energy and continuity needs ordered, complete tables", () => {
  fails(() => phases(potential, [1, 0], 0, energy), 6, [1]);
  fails(() => phases(potential, [1, 1e30], 0, energy), 10, [1]);
  fails(() => phases(potential, [1], 101, energy), 9);
  fails(() => phases(potential, [1], 0, { ...energy, tolerance: 0 }), 8);
  assert.throws(() => phases(potential, [1], 2 ** 32, energy), RangeError);
  const input = [1, 2];
  const p = phases(potential, input, 2, energy);
  input[0] = 10;
  assert.equal(p.energiesHartree[0], 1);
  const before = p.meanRad.slice();
  const [next, step] = makeContinuous(p);
  assert.ok(step > 0 && step < Math.PI / 2);
  next.meanRad.fill(0);
  assert.deepEqual(p.meanRad, before);
  assert.throws(() => makeContinuous({ ...p, upRad: new Float64Array(0) }), RangeError);
  const downRad = p.downRad;
  downRad[0] = NaN;
  assert.throws(() => makeContinuous({ ...p, downRad }), RangeError);
  fails(() => makeContinuous(phases(potential, [2, 1], 0, energy)), 6);
});

await test("WebAssembly memory stays fixed and a trap discards the instance", async (t) => {
  const Original = WebAssembly.Instance;
  const memories: WebAssembly.Memory[] = [];
  const live = new Map<number, number>();
  let failAllocation = false;
  let stop: Error | undefined;
  let wrongVersion = false;
  // Observe actual release instances without exposing any test hooks to callers.
  class Observed {
    readonly exports: WebAssembly.Exports;
    constructor(module: WebAssembly.Module) {
      const core = new Original(module).exports;
      assert.ok(core.memory instanceof WebAssembly.Memory);
      memories.push(core.memory);
      if (wrongVersion) {
        this.exports = { ...core, phaseshifts_interface: () => -1 };
        return;
      }
      const configure = core.phaseshifts_configuration;
      assert.ok(typeof configure === "function");
      const alloc = core.phaseshifts_alloc as (bytes: number) => number;
      const free = core.phaseshifts_free as (p: number, bytes: number) => void;
      this.exports = {
        ...core,
        phaseshifts_alloc(bytes: number) {
          if (failAllocation && live.size === 2) return 0;
          const p = alloc(bytes) >>> 0;
          assert.ok(p && !live.has(p));
          live.set(p, bytes);
          return p;
        },
        phaseshifts_free(p: number, bytes: number) {
          assert.equal(live.get(p), bytes);
          live.delete(p);
          free(p, bytes);
        },
        phaseshifts_configuration: (...args: number[]): number => {
          if (stop) {
            const cause = stop;
            stop = undefined;
            throw cause;
          }
          return (configure as (...values: number[]) => number)(...args);
        },
      };
    }
  }
  Object.defineProperty(WebAssembly, "Instance", { value: Observed });
  t.after(() => {
    Object.defineProperty(WebAssembly, "Instance", { value: Original });
  });
  await init();
  function round() {
    configuration(29);
    phases(potential, [1, 2], 2, energy);
    fails(() => freeAtom(0), 35);
    fails(() => phases(potential, [0], 0, energy), 6);
    assert.equal(live.size, 0);
  }
  for (let i = 0; i < 10; i++) round();
  const before = memories[0].buffer.byteLength;
  for (let i = 0; i < 1000; i++) round();
  assert.equal(memories.length, 1);
  assert.equal(memories[0].buffer.byteLength, before);
  t.diagnostic(`WebAssembly memory stayed at ${String(before)} bytes for 1000 rounds`);
  const atoms = [freeAtom(1).atom()];
  const solid = crystal(atoms, cell, [site], length);
  makeContinuous(phases(solid.potential(0), [1, 2], 3, energy));
  fails(() => crystal(atoms, cell, [site, site], length), 21);
  assert.equal(live.size, 0);
  failAllocation = true;
  fails(() => freeAtom(1), 34);
  assert.equal(live.size, 0);
  failAllocation = false;
  stop = new WebAssembly.RuntimeError("unreachable");
  assert.throws(() => configuration(1), { name: "PhaseShiftError", code: 13, message: /next call/ });
  // The stopped instance must never be called again, even to free its last allocation.
  assert.equal(live.size, 1);
  live.clear();
  assert.deepEqual(configuration(1), [[1, 0, 1]]);
  assert.equal(memories.length, 2);
  assert.notEqual(memories[0], memories[1]);
  for (const unexpected of [
    new RangeError("Maximum call stack size exceeded"),
    new Error("interrupted"),
  ]) {
    const old: number = memories.length;
    stop = unexpected;
    assert.throws(() => configuration(1), unexpected);
    assert.equal(live.size, 1, "no free on a stopped instance");
    live.clear();
    assert.deepEqual(configuration(1), [[1, 0, 1]]);
    assert.equal(memories.length, old + 1);
  }
  wrongVersion = true;
  await assert.rejects(init(), /interface/);
});
