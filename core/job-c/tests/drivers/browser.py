"""The browser way: job.ts, compiled by tsc, with the WebAssembly module in Google Chrome.

python browser.py job.js phsh_job_c.wasm cases.json parity-folder

parity-folder is what parity.sh of this tree has written. Its folder rust is the expectation.
"""

import json
import sys
from pathlib import Path

from playwright.sync_api import Error as PlaywrightError
from playwright.sync_api import sync_playwright

CHROME = "/usr/bin/google-chrome"
ORIGIN = "https://parity.invalid"
STOP_NAMES = {"surface", "thin", "one_repeat"}
WARN_NAMES = {"several"}
NORMAL_NAMES = {"column", "surface_deep", "fcc111"}
CASES = STOP_NAMES | WARN_NAMES | NORMAL_NAMES

NORMAL = {
    "request.bin",
    "response-A.bin",
    "response-B.bin",
    "response-A2.bin",
    "warnings.txt",
    "failures.txt",
}
WARNED = {"request.bin", "response-A.bin", "warnings.txt"}
STOPPED = {"request.bin", "failures.txt"}

PAGE = b'<!doctype html><meta charset="utf-8"><link rel="icon" href="data:,"><title>parity</title>'
CSP = "default-src 'none'; script-src 'self' 'wasm-unsafe-eval'; connect-src 'self'; img-src data:"
MODULE = b"""
import * as api from "./job.js";
import { runCases } from "./shared.mjs";

async function get(path) {
  const response = await fetch(path);
  if (!response.ok) throw new Error(`${path}: ${response.status}`);
  return response;
}

export async function run() {
  const wasm = new Uint8Array(await (await get("./phsh_job_c.wasm")).arrayBuffer());
  const cases = await (await get("./cases.json")).json();
  const text = new TextEncoder();
  const files = {};
  await runCases(api, wasm, cases, (name, file, data) => {
    const records = (files[name] ??= {});
    if (Object.hasOwn(records, file)) throw new Error(`duplicate ${name}/${file}`);
    records[file] = Array.from(typeof data === "string" ? text.encode(data) : data);
  });
  return files;
}
"""


def run_browser(served):
    errors = []
    result = None

    def serve(route):
        request = route.request
        if request.method == "GET" and request.url in served:
            body, kind = served[request.url]
            headers = {"content-type": kind, "content-security-policy": CSP}
            route.fulfill(status=200, headers=headers, body=body)
        else:
            errors.append(f"refused request: {request.method} {request.url}")
            route.abort("blockedbyclient")

    def refuse_socket(socket):
        errors.append(f"refused WebSocket: {socket.url}")
        socket.close()

    def console(message):
        if message.type == "error":
            errors.append(f"console: {message.text}")

    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            executable_path=CHROME,
            args=["--host-resolver-rules=MAP * ~NOTFOUND", "--disable-background-networking"],
        )
        try:
            context = browser.new_context(service_workers="block")
            context.route("**/*", serve)
            context.route_web_socket("**/*", refuse_socket)
            page = context.new_page()
            page.on("console", console)
            page.on("pageerror", lambda error: errors.append(f"page error: {error}"))
            page.on("crash", lambda _: errors.append("page crashed"))
            try:
                page.goto(f"{ORIGIN}/")
                result = page.evaluate("async () => (await import('/browser.mjs')).run()")
            except PlaywrightError as error:
                errors.append(f"run: {error}")
            context.close()
        finally:
            browser.close()
    if errors:
        raise RuntimeError("\n".join(errors))
    return result


def check(script, wasm, cases_file, parity):
    cases = json.loads(cases_file.read_bytes())
    names = [case["name"] for case in cases]
    rust = parity / "rust"
    if len(CASES) != 7 or len(set(CASES)) != 7:
        raise RuntimeError("CASES must hold seven different names")
    if sorted(names) != sorted(CASES):
        raise RuntimeError(f"cases.json has other cases: {names}")
    direct_names = sorted(path.name for path in rust.iterdir())
    for case in cases:
        name = case["name"]
        if bool(case.get("stops")) != (name in STOP_NAMES) or bool(case.get("warnings")) != (name in WARN_NAMES):
            raise RuntimeError(f"{name}: unexpected fixture classification")
    if direct_names != sorted(CASES):
        raise RuntimeError(f"the direct calls have other cases: {direct_names}")

    javascript = "text/javascript"
    shared = Path(__file__).with_name("shared.mjs")
    got = run_browser(
        {
            f"{ORIGIN}/": (PAGE, "text/html"),
            f"{ORIGIN}/browser.mjs": (MODULE, javascript),
            f"{ORIGIN}/shared.mjs": (shared.read_bytes(), javascript),
            f"{ORIGIN}/job.js": (script.read_bytes(), javascript),
            f"{ORIGIN}/phsh_job_c.wasm": (wasm.read_bytes(), "application/wasm"),
            f"{ORIGIN}/cases.json": (cases_file.read_bytes(), "application/json"),
        }
    )
    if not isinstance(got, dict):
        raise RuntimeError("browser did not complete")
    if set(got) != set(CASES):
        raise RuntimeError(f"the browser has other cases: {sorted(got)}")

    wrong = []
    count = 0
    for case in cases:
        name = case["name"]
        expected = STOPPED if name in STOP_NAMES else WARNED if name in WARN_NAMES else NORMAL
        direct = {path.name: path.read_bytes() for path in (rust / name).iterdir()}
        browser = {file: bytes(data) for file, data in got[name].items()}
        for way, files in (("direct", direct), ("browser", browser)):
            if set(files) != expected:
                wrong.append(f"{name}: {way} has the files {sorted(files)}, not {sorted(expected)}")
        for file in sorted(expected & direct.keys() & browser.keys()):
            count += 1
            if direct[file] != browser[file]:
                wrong.append(f"{name}/{file}: other bytes")
    if wrong:
        raise RuntimeError("\n".join(wrong))
    if count != 27:
        raise RuntimeError(f"browser parity: expected 27 files, found {count}")
    return count


def main():
    if len(sys.argv) != 5:
        sys.exit("usage: browser.py job.js phsh_job_c.wasm cases.json parity-folder")
    try:
        count = check(*map(Path, sys.argv[1:]))
    except Exception as error:
        print(f"browser parity: FAIL: {error}", flush=True)
        sys.exit(1)
    print(f"browser parity: PASS: {len(CASES)} cases, {count} files equal to the direct Rust calls")


if __name__ == "__main__":
    main()
