import { execFileSync } from "node:child_process";
import { layout, maxLevels, maxShells, version } from "../dist/abi.js";

let source = '#include "phaseshifts.h"\n';
function check(expression: string, value: number) {
  source += `_Static_assert(${expression} == ${String(value)}, "${expression}");\n`;
}

check("PHASESHIFTS_INTERFACE", version);
check("PHASESHIFTS_SHELLS", maxShells);
check("PHASESHIFTS_LEVELS", maxLevels);
for (const [name, fields] of Object.entries(layout)) {
  const type = "phaseshifts_" + name;
  for (const [field, offset] of Object.entries(fields)) {
    check(field === "size" ? `sizeof(${type})` : `offsetof(${type}, ${field})`, offset);
  }
}

// Use the target ABI even when the host has 64-bit pointers. No C runtime needed.
execFileSync(
  "clang",
  ["-target", "wasm32", "-ffreestanding", "-std=c11", "-fsyntax-only", "-I../include", "-x", "c", "-"],
  { input: source },
);
