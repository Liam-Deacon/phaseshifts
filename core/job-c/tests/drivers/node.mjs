// The Node way of parity.sh: job.ts with the WebAssembly module.
// node --experimental-strip-types node.mjs phsh_job_c.wasm cases.json folder
import assert from "node:assert/strict";
import { mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { encodeRequest, Job, JobError } from "../../web/job.ts";

const [wasm, cases, out] = process.argv.slice(2);

function failure(name, e) {
  assert(e instanceof JobError, e);
  return (
    `${name} code=${e.code} stage=${e.stage} ids=${e.ids.join(",")} core=${e.core ?? "-"} ` +
    `forbidden=${Number(e.forbidden)} message=${e.message}\n`
  );
}

function line(name, action) {
  try {
    action();
  } catch (e) {
    return failure(name, e);
  }
  throw new Error(`${name} did not fail`);
}

const warnings = (t) => `bulk=${t.bulkWarnings} slab=${t.slabWarnings}\n`;

for (const c of JSON.parse(readFileSync(cases, "utf8"))) {
  const folder = `${out}/${c.name}`;
  mkdirSync(folder, { recursive: true });
  const write = (name, bytes) => writeFileSync(`${folder}/${name}`, bytes);

  // one instance for each surface, so that its memory grows in each of them
  const job = await Job.create(readFileSync(wasm));
  const sealed = job.seal(c.request);
  write("request.bin", sealed);
  const surface = job.prepare(sealed);
  if (c.stops || c.warnings) {
    let tables;
    try {
      tables = surface.evaluate(c.A);
    } catch (e) {
      write("failures.txt", failure("A", e));
    }
    if (tables) {
      write("response-A.bin", tables.bytes);
      write("warnings.txt", warnings(tables));
    }
    surface.free();
    continue;
  }

  const first = surface.evaluate(c.A);
  const a = first.bytes;
  write("response-A.bin", a);
  write("warnings.txt", warnings(first));
  write("response-B.bin", surface.evaluate(c.B).bytes);
  let failures = line("overlap", () => surface.evaluate(c.overlap));
  write("response-A2.bin", surface.evaluate(c.A).bytes);
  surface.free();

  const wrong = sealed.slice();
  wrong[wrong.length - 1] ^= 1;
  failures += line("constant", () => job.prepare(wrong));
  const energies = { ...c.request.energies, vr: c.bad.vr };
  failures += line("bad", () => job.seal(encodeRequest({ ...c.request, lMax: c.bad.lMax, energies })));
  write("failures.txt", failures);
}
