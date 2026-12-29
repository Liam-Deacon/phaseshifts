/* From copper to its phase shifts, the example of README.md in C. Also valid C++. */
#include <phaseshifts.h>
#include <stdio.h>
#include <stdlib.h>

#define ANGSTROM (1.0 / 0.529177210544) /* in Bohr */
#define EV (1.0 / 27.211386245981)      /* in Hartree */

enum { ATOM_POINTS = 12500, POINTS = 600, L_MAX = 3, ENERGIES = 4 };

static void check(int32_t status) {
    if (status == PHASESHIFTS_OK) return;
    fprintf(stderr, "%s\n", phaseshifts_message(status));
    exit(1);
}

int main(void) {
    /* large arrays, static so that they are not on the stack */
    static double r[ATOM_POINTS], density[ATOM_POINTS], curves[4 * POINTS];

    /* the header and the library must belong together */
    if (phaseshifts_interface() != PHASESHIFTS_INTERFACE) return 1;

    /* 1. The free atom: nuclear charge 29, neutral, ground state */
    phaseshifts_free_atom_summary copper;
    phaseshifts_level levels[PHASESHIFTS_LEVELS];
    check(phaseshifts_free_atom(29, 0.0, NULL, 0, NULL, &copper, levels, r, density, ATOM_POINTS, NULL));

    /* 2. The crystal: face-centred cubic, one atom in the smallest cell. Radius 0: the default radius */
    const double half = 0.5 * 3.615 * ANGSTROM;
    const double cell[3][3] = {{0.0, half, half}, {half, 0.0, half}, {half, half, 0.0}};
    const phaseshifts_atom atom = {r, density, (size_t)copper.points, copper.charge, copper.electrons};
    const phaseshifts_site site = {{0.0, 0.0, 0.0}, 0.0, 0};
    phaseshifts_crystal_options options;
    phaseshifts_crystal_defaults(&options);
    options.points = POINTS;
    const phaseshifts_crystal_input input = {&atom, 1, cell, 3, &site, 1, &options, NULL, NULL};
    phaseshifts_summary solid;
    phaseshifts_sphere sphere;
    check(phaseshifts_crystal(&input, &solid, &sphere, curves, 4 * POINTS, NULL));
    for (int32_t i = 1; i <= 1024; i *= 2)
        if (solid.warnings & i) printf("warning: %s\n", phaseshifts_warning(i));

    /* 3. The phases for electrons with these energies in the vacuum */
    const double ev[ENERGIES] = {50.0, 100.0, 200.0, 300.0};
    double energies[ENERGIES]; /* in the crystal */
    for (int i = 0; i < ENERGIES; i++) energies[i] = ev[i] * EV - solid.constant;
    phaseshifts_phase phases[ENERGIES][L_MAX + 1];
    check(phaseshifts_solve(curves, curves + POINTS, POINTS, sphere.charge, sphere.radius, energies, ENERGIES,
                            L_MAX, NULL, phases[0]));
    printf("   eV      l = 0      l = 1      l = 2      l = 3   (rad)\n");
    for (int i = 0; i < ENERGIES; i++) {
        printf("%5.0f", ev[i]);
        for (int l = 0; l <= L_MAX; l++) printf(" %10.5f", phases[i][l].mean);
        printf("\n");
    }
    return 0;
}
