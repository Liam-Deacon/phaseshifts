// The case loop of the browser way (browser.py).
// It imports nothing: the caller gives the API of job.ts, the bytes and the place of the files.

// write(case, file, data): data is a Uint8Array or a string, to be stored or copied at once
export async function runCases({ Job, JobError, encodeRequest }, wasm, cases, write) {
  function failure(name, e) {
    if (!(e instanceof JobError)) throw e;
    return (
      `${name} code=${e.code} stage=${e.stage} ids=${e.ids.join(",")} core=${e.core ?? "-"} ` +
      `forbidden=${Number(e.forbidden)} message=${e.message}\n`
    );
  }

  function line(name, action, cleanup = () => {}) {
    let value;
    try {
      value = action();
    } catch (e) {
      return failure(name, e);
    }
    cleanup(value);
    throw new Error(`${name} did not fail`);
  }

  const warnings = (t) => `bulk=${t.bulkWarnings} slab=${t.slabWarnings}\n`;

  for (const c of cases) {
    const put = (file, data) => write(c.name, file, data);

    // one instance for each surface, so that its memory grows in each of them
    const job = await Job.create(wasm);
    const sealed = job.seal(c.request);
    put("request.bin", sealed);
    const surface = job.prepare(sealed);
    let failures;
    try {
      if (c.stops && c.warnings) throw new Error("case has both flags");
      if (c.stops) {
        put("failures.txt", line("A", () => surface.evaluate(c.A)));
        continue;
      }
      if (c.warnings) {
        const tables = surface.evaluate(c.A);
        put("response-A.bin", tables.bytes);
        put("warnings.txt", warnings(tables));
        continue;
      }

      const first = surface.evaluate(c.A);
      put("response-A.bin", first.bytes);
      put("warnings.txt", warnings(first));
      put("response-B.bin", surface.evaluate(c.B).bytes);
      failures = line("overlap", () => surface.evaluate(c.overlap));
      put("response-A2.bin", surface.evaluate(c.A).bytes);
    } finally {
      surface.free();
    }

    const wrong = sealed.slice();
    wrong[wrong.length - 1] ^= 1;
    failures += line("constant", () => job.prepare(wrong), (prepared) => prepared.free());
    const energies = { ...c.request.energies, vr: c.bad.vr };
    failures += line("bad", () => job.seal(encodeRequest({ ...c.request, lMax: c.bad.lMax, energies })));
    put("failures.txt", failures);
  }
}
