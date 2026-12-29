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
  type Crystal,
  type Phases,
  type Shell,
} from "../.work/package/dist/index.js";

const folder = "../target/interfaces";
const read = (file: string) => readFileSync(file, "utf8").trim();
const length = { lengthUnit: "bohr" } as const;
const energy = { energyUnit: "hartree" } as const;

// Read the same inputs as check.sh. Compare individual lines so a failure shows
// the first differing word without printing the rest of the file.
function inputs(path: string) {
  const data = read(path).split(/\s+/).map(Number);
  let i = 0;
  return (n: number) => {
    const start = i;
    i += n;
    return data.slice(start, i);
  };
}

function bits(...values: number[]) {
  const view = new DataView(new ArrayBuffer(8));
  return values
    .map((value) => {
      view.setFloat64(0, value);
      return view.getBigUint64(0).toString(16).padStart(16, "0");
    })
    .join(" ");
}

await test("every line from the Rust release dump matches exactly", async (t) => {
  await init();
  const expected = read(folder + "/rust.txt").split("\n");
  let index = 0;
  function line(...parts: (number | string)[]) {
    assert.equal(parts.join(" "), expected[index], `rust.txt line ${String(index + 1)}`);
    index++;
  }
  function fault(name: string, error: unknown) {
    if (!(error instanceof PhaseShiftError)) throw error;
    line(name, "status", error.code, error.which[0] ?? -1, error.which[1] ?? -1, bits(error.value));
  }
  function table(name: string, source: Phases) {
    const p = { ...source };
    for (let i = 0; i < p.upRad.length; i++) {
      line(
        name,
        bits(p.upRad[i], p.downRad[i], p.meanRad[i], p.coherence[i], p.errorRad[i], p.meshErrorRad[i]),
      );
    }
  }

  const script = read("../tests/interfaces/check.sh");
  const cases = (key: string) => {
    const match = new RegExp("^" + key + '="([^"]+)"', "m").exec(script);
    assert.ok(match);
    return match[1].split(/\s+/);
  };
  for (const name of cases("names")) {
    const take = inputs(`../tests/reference/${name}.txt`);
    const [charge, radius, speedOfLight, n, m, lMax] = take(6);
    const potential = new Potential(take(n), take(n), radius, { ...length, ...energy, charge });
    const p = phases(potential, take(m), lMax, { ...energy, speedOfLight });
    table(name, p);
    table(name, makeContinuous(p)[0]);
  }

  let previous: Crystal | undefined;
  for (const name of cases("crystals")) {
    const take = inputs(`${folder}/${name}.txt`);
    const [kinds, vectors, count] = take(3);
    const atoms = Array.from({ length: kinds }, () => {
      const [n, z, electrons] = take(3);
      return new Atom(take(n), take(n), z, electrons, length);
    });
    const cell = Array.from({ length: vectors }, () => take(3) as [number, number, number]);
    const sites = Array.from({ length: count }, () => {
      const [x, y, z, radius, kind] = take(5);
      return new Site([x, y, z], kind, radius);
    });
    const [exchange, firstRadiusBohr, maxErrorHartree, points, constant, slab, overlap, bulk] = take(8);
    if (bulk) assert.ok(previous);
    try {
      previous = crystal(atoms, cell, sites, {
        ...length,
        exchange,
        firstRadiusBohr,
        maxErrorHartree,
        points,
        constant: constant ? "mean_density" : "mean",
        slab: slab ? "planes" : "bulk",
        allowOverlap: Boolean(overlap),
        ...(bulk && previous ? { bulk: previous } : {}),
      });
    } catch (error) {
      fault(name, error);
      previous = undefined;
      continue;
    }
    const { summary: s, warnings, spheres } = previous;
    const mask = Array.from(warnings.keys()).reduce((a, b) => a | b, 0);
    for (const message of warnings.values())
      assert.ok(message.length > 0 && message !== "unknown warning");
    line(
      name,
      bits(
        s.constantHartree,
        s.meanHartree,
        s.meanDensityHartree,
        s.coulombHartree,
        s.densityPerBohr3,
        s.volumeBohr3,
        s.cutoffBohr,
        s.errorHartree,
        s.tableErrorHartree,
        s.cutoffErrorHartree,
        s.integralErrorHartree,
        s.checkErrorHartree,
        s.endsErrorHartree,
        s.innerErrorHartree,
        s.slabErrorHartree,
        s.dipoleHartree,
        s.gapBohr,
        ...s.cellBohr.flat(),
      ),
      mask,
      spheres.length,
    );
    for (const [i, a] of spheres.entries()) {
      line(
        name,
        bits(
          ...a.positionBohr,
          a.radiusBohr,
          a.charge,
          a.stepHartree,
          a.coulombHartree,
          a.densityPerBohr3,
          a.tableEndBohr,
        ),
        a.kind,
        a.sameAs,
      );
      const c = previous.curves(i);
      assert.equal(c.rBohr.length, points);
      for (let j = 0; j < points; j++)
        line(name, bits(c.rBohr[j], c.vHartree[j], c.coulombHartree[j], c.densityPerBohr3[j]));
    }
    table(
      name,
      phases(previous.potential(count - 1), previous.energiesHartree([1, 4], energy), 4, energy),
    );
  }

  for (let z = 0; z <= 104; z++) {
    for (let charge = -2; charge <= 7; charge++)
      line("shells", z, charge, ...(configuration(z, charge) ?? []).flat());
  }
  const models = ["relativistic", "local", "exchange_only", "hartree_fock"] as const;
  for (const entry of read("../tests/interfaces/atoms.txt").split("\n").slice(1)) {
    const [name, ...words] = entry.split(/\s+/);
    const [z, charge, exchange, speedOfLight, step, q, r, model, maxIterations, ...rest] =
      words.map(Number);
    const shells: Shell[] = [];
    for (let i = 0; i < rest.length; i += 3) shells.push([rest[i], rest[i + 1], rest[i + 2]]);
    try {
      const a = freeAtom(z, charge, shells.length ? shells : null, {
        model: models[model],
        exchange,
        speedOfLight,
        step,
        maxIterations,
        ...(q ? { sphereBohr: [q, r] as const } : {}),
      });
      const s = a.summary;
      line(
        name,
        bits(
          s.charge,
          s.electrons,
          s.totalHartree,
          s.kineticHartree,
          s.nuclearHartree,
          s.coulombHartree,
          s.exchangeCorrelationHartree,
          s.sphereHartree,
          s.squareRadiusBohr2,
          s.virialHartree,
          s.totalErrorHartree,
          s.levelErrorHartree,
        ),
        s.iterations,
        a.rBohr.length,
        a.levels.length,
      );
      for (const l of a.levels) line(name, l.n, l.l, l.twoJ, bits(l.electrons, l.energyHartree));
      const { rBohr, densityPerBohr3 } = a;
      for (let i = 0; i < rBohr.length; i++) line(name, bits(rBohr[i], densityPerBohr3[i]));
    } catch (error) {
      fault(name, error);
    }
  }
  assert.equal(index, expected.length);
  t.diagnostic(`${String(index)} matching lines`);
});
