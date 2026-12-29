import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import {
  mkdirSync,
  mkdtempSync,
  readFileSync,
  readdirSync,
  rmSync,
  statSync,
  writeFileSync,
} from "node:fs";
import { join, resolve } from "node:path";
import { test } from "node:test";

const pkg = JSON.parse(readFileSync("package.json", "utf8")) as {
  name: string;
  version: string;
};

await test("package version and licence match the Rust crate", () => {
  const manifest = readFileSync("../Cargo.toml", "utf8");
  assert.equal(pkg.version, /^version\s*=\s*"([^"]+)"/m.exec(manifest)?.[1]);
  assert.equal(readFileSync("LICENSE", "utf8"), readFileSync("../LICENSE", "utf8"));
  const lock = readFileSync("../Cargo.lock", "utf8");
  assert.match(lock, /name = "libm"\nversion = "0\.2\.16"/);
});

// The archive which `npm run package` made. The other tests use the same one, unpacked in .work/package,
// and the release uploads it.
const archives = readdirSync(".").filter((name) => name.endsWith(".tgz"));

await test("install the archive offline into an empty directory and run the README example", async (t) => {
  const folder = resolve(mkdtempSync(".work/install-"));
  t.after(() => {
    rmSync(folder, { recursive: true, force: true });
  });
  const args = ["--ignore-scripts", "--offline", "--cache", resolve(".work/cache")];
  assert.equal(archives.length, 1);
  const cwd = join(folder, "empty");
  mkdirSync(cwd);
  execFileSync("npm", [
    "install",
    ...args,
    "--no-audit",
    "--no-fund",
    "--prefix",
    cwd,
    resolve(archives[0]),
  ]);
  const installed = join(cwd, "node_modules", pkg.name);
  for (const file of ["LICENSE", "LICENSE-libm.txt", "dist/index.d.ts", "dist/core.wasm"])
    assert.ok(statSync(join(installed, file)).size > 0);
  assert.deepEqual(
    readFileSync(join(installed, "dist/core.wasm")),
    readFileSync("../target/wasm32-unknown-unknown/release/phaseshifts_core.wasm"),
  );
  const readme = readFileSync(join(installed, "README.md"), "utf8");
  await t.test("CommonJS can load and initialise the installed package", () => {
    const text = execFileSync(process.execPath, ["--input-type=commonjs"], {
      cwd,
      encoding: "utf8",
      input: `const api = require(${JSON.stringify(pkg.name)});
        api.init().then(() => console.log(api.configuration(1)[0][2]));`,
    });
    assert.equal(text.trim(), "1");
  });
  await t.test("archive includes the linked runtime notices", () => {
    const notices = readFileSync(join(installed, "LICENSE-runtime.txt"), "utf8");
    for (const name of [
      "Rust Project Developers",
      "compiler_builtins",
      "dlmalloc",
      "Alex Crichton",
      "Unicode, Inc.",
    ])
      assert.ok(notices.includes(name), name);
  });
  const example = /```ts\n([\s\S]*?)\n```/.exec(readme);
  const expected = /```text\n([\s\S]*?)\n```/.exec(readme);
  assert.ok(example);
  assert.ok(expected);
  // Resolve types through the installed package, without the browser DOM library.
  writeFileSync(join(cwd, "nickel.mts"), example[1]);
  execFileSync(
    process.execPath,
    [
      resolve("node_modules/typescript/bin/tsc"),
      "--noEmit",
      "--strict",
      "--target",
      "ES2022",
      "--module",
      "NodeNext",
      "--lib",
      "ES2022",
      "--types",
      "node",
      "nickel.mts",
    ],
    { cwd },
  );
  const output = execFileSync(process.execPath, ["--input-type=module"], {
    cwd,
    input: example[1],
    encoding: "utf8",
  });
  assert.equal(output.trim(), expected[1]);
  t.diagnostic(`Release module ${String(statSync(join(installed, "dist/core.wasm")).size)} bytes`);
});
