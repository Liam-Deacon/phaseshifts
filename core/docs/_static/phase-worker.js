import { init, freeAtom, Site, crystal, phases, makeContinuous } from "./solver/index.js";

let ready, cached, digest;
self.onmessage = async ({ data }) => {
  const { elements, model, cell, sites, exchange, site, energies, highest } = data;
  try {
    if (!ready) {
      const response = await fetch(new URL("./solver/core.wasm", import.meta.url));
      if (!response.ok) throw new Error(`Cannot load the module (HTTP ${response.status}).`);
      const bytes = await response.arrayBuffer();
      // A missing digest disables only the receipt.
      try {
        digest = await crypto.subtle.digest("SHA-256", bytes);
      } catch {
        digest = null;
      }
      await init(bytes);
      ready = true;
    }
    // Keep just the last set of densities when the student changes the crystal field.
    const key = [model, ...elements].join();
    if (cached?.key !== key) {
      cached = { key, atoms: elements.map(z => freeAtom(z, 0, null, { model }).atom()) };
    }
    const build = list => crystal(cached.atoms, cell, list, { lengthUnit: "angstrom", exchange });
    const solid = build(sites.map(args => new Site(...args)));
    // In salts the two automatic radii need not be equal.
    const automatic = sites[0][2] ? build(sites.map(([p, i]) => new Site(p, i))) : solid;
    // The input energy already counts from the constant between spheres.
    const [table, step] = makeContinuous(
      phases(solid.potential(site), energies, highest, { energyUnit: "ev" }));
    const warnings = [...solid.warnings.values()];
    if (step >= Math.PI / 4) warnings.push("A phase moves by at least π/4. Try a smaller energy step.");
    self.postMessage({
      phases: table.meanRad, warnings, digest,
      constant: solid.summary.constantHartree * 27.211386245981,
      radius: solid.spheres[site].radiusBohr, automatic: automatic.spheres[site].radiusBohr
    });
  } catch (error) {
    self.postMessage({ error: error.message, unavailable: !ready, retry: error.code === 13 });
  }
};
