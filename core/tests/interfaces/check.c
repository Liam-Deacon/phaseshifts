/* Same output as examples/dump.rs, through the C interface. Checks the status codes too. */
#include "phaseshifts.h"
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void expect(int32_t got, int32_t wanted, const char *text) {
    if (got != wanted || !strstr(phaseshifts_message(got), text)) {
        fprintf(stderr, "status %d (%s), expected %d (%s)\n", got, phaseshifts_message(got), wanted, text);
        exit(1);
    }
}

static double *numbers(FILE *f, size_t n) {
    double *x = malloc(n * sizeof *x);
    for (size_t i = 0; i < n; i++)
        if (fscanf(f, "%lf", &x[i]) != 1) exit(2);
    return x;
}

static void print(const char *name, const phaseshifts_phase *p, size_t n) {
    for (size_t i = 0; i < n; i++) {
        double values[6] = {p[i].up, p[i].down, p[i].mean, p[i].coherence, p[i].error, p[i].mesh_error};
        uint64_t bits[6];
        memcpy(bits, values, sizeof bits);
        printf("%s", name);
        for (int k = 0; k < 6; k++) printf(" %016" PRIx64, bits[k]);
        printf("\n");
    }
}

static void wrong_input(void) {
    double r[7] = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7}, v[7] = {-1, -1, -1, -1, -1, -1, -1}, e[2] = {1.0, 1.0};
    double change[2];
    phaseshifts_phase out[6];
    phaseshifts_options o;
    memset(out, 0x55, sizeof out);
    phaseshifts_defaults(&o);
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_OK, "no error");
    expect(phaseshifts_solve(NULL, v, 7, 0, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 2, NULL, NULL), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_solve(r, v, SIZE_MAX, 0, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_POINTER, "length");
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, SIZE_MAX, NULL, out), PHASESHIFTS_POINTER, "length");
    expect(phaseshifts_solve(r, v, 6, 0, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_LENGTH, "7 points");
    expect(phaseshifts_solve(r, v, 7, 0, 0.75, e, 1, 2, NULL, out), PHASESHIFTS_RADIUS, "radius");
    expect(phaseshifts_solve(r, v, 7, 3, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_CHARGE, "charge");
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 101, NULL, out), PHASESHIFTS_TOO_MANY_L, "highest l");
    e[0] = -1;
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_ENERGY, "energies");
    e[0] = 1;
    v[2] = NAN;
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_NOT_FINITE, "finite");
    v[2] = -1;
    r[2] = 0.2;
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 2, NULL, out), PHASESHIFTS_MESH_NOT_INCREASING, "increase");
    r[2] = 0.3;
    o.tolerance = 0;
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 2, &o, out), PHASESHIFTS_TOLERANCE, "tolerance");
    phaseshifts_defaults(&o);
    o.speed_of_light = 0;
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 1, 2, &o, out), PHASESHIFTS_SPEED_OF_LIGHT, "light");
    phaseshifts_defaults(&o);
    o.extend_potential = 1;
    expect(phaseshifts_solve(r, v, 7, 0, 0.75, e, 1, 2, &o, out), PHASESHIFTS_OK, "no error");
    expect(phaseshifts_solve(r, v, 7, 0, 0.65, e, 2, 2, NULL, out), PHASESHIFTS_OK, "no error");
    expect(phaseshifts_make_continuous(NULL, e, 1, 2, NULL), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_make_continuous(out, NULL, 1, 2, NULL), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_make_continuous(out, e, 1, SIZE_MAX, NULL), PHASESHIFTS_POINTER, "length");
    expect(phaseshifts_make_continuous(out, e, 1, 2, (double *)((char *)change + 4)), PHASESHIFTS_POINTER, "aligned");
    expect(phaseshifts_make_continuous(out, e, 2, 2, change), PHASESHIFTS_ENERGY, "increase");
    e[1] = 1.1;
    expect(phaseshifts_make_continuous(out, e, 2, 2, NULL), PHASESHIFTS_OK, "no error");
    expect(-7, -7, "unknown");
}

static void bits(const double *values, size_t n) {
    for (size_t i = 0; i < n; i++) {
        uint64_t x;
        memcpy(&x, &values[i], sizeof x);
        printf(" %016" PRIx64, x);
    }
}

/* The crystals which examples/dump.rs wrote into the folder, see tests/common/crystals.rs. */
static int crystals(const char *folder, char **names, int count) {
    phaseshifts_summary before, summary;
    phaseshifts_sphere *before_spheres = NULL;
    memset(&before, 0, sizeof before);
    for (int a = 0; a < count; a++) {
        char path[1000];
        snprintf(path, sizeof path, "%s/%s.txt", folder, names[a]);
        FILE *f = fopen(path, "r");
        if (!f) return 2;
        double *head = numbers(f, 3);
        size_t atom_count = (size_t)head[0], vectors = (size_t)head[1], sites = (size_t)head[2];
        phaseshifts_atom *atoms = calloc(atom_count, sizeof *atoms);
        for (size_t i = 0; i < atom_count; i++) {
            double *x = numbers(f, 3);
            atoms[i].points = (size_t)x[0];
            atoms[i].charge = x[1];
            atoms[i].electrons = x[2];
            atoms[i].r = numbers(f, atoms[i].points);
            atoms[i].density = numbers(f, atoms[i].points);
            free(x);
        }
        double *vector = numbers(f, 3 * vectors);
        double (*cell)[3] = malloc(vectors * sizeof *cell);
        memcpy(cell, vector, vectors * sizeof *cell);
        phaseshifts_site *site = calloc(sites, sizeof *site);
        for (size_t i = 0; i < sites; i++) {
            double *x = numbers(f, 5);
            memcpy(site[i].position, x, sizeof site[i].position);
            site[i].radius = x[3];
            site[i].kind = (uint32_t)x[4];
            free(x);
        }
        double *x = numbers(f, 8);
        phaseshifts_crystal_options o;
        phaseshifts_crystal_defaults(&o);
        if (o.exchange != 2.0 / 3.0 || o.max_error != 1e-5 || o.first_radius != 1e-5 || o.points != 600) return 4;
        o.exchange = x[0], o.first_radius = x[1], o.max_error = x[2], o.points = (int32_t)x[3];
        o.constant = (int32_t)x[4], o.slab = (int32_t)x[5];
        o.allow_overlap = (int32_t)x[6];
        size_t points = (size_t)o.points, length = 4 * points * sites;
        double *curves = malloc(length * sizeof *curves);
        phaseshifts_sphere *spheres = malloc(sites * sizeof *spheres);
        phaseshifts_crystal_input input = {atoms, atom_count, (const double (*)[3])cell, vectors, site, sites, &o,
                                           NULL, NULL};
        if (x[7] != 0) input.bulk = &before, input.bulk_spheres = before_spheres;
        phaseshifts_fault fault;
        int32_t status = phaseshifts_crystal(&input, &summary, spheres, curves, length, &fault);
        if (status) {
            printf("%s status %" PRId32 " %" PRId32 " %" PRId32, names[a], status, fault.first, fault.second);
            bits(&fault.value, 1);
            printf("\n");
            free(spheres);
        } else {
            const phaseshifts_summary *s = &summary;
            const double all[17] = {s->constant, s->mean, s->mean_density, s->coulomb, s->density,
                                    s->volume, s->cutoff, s->error, s->table_error, s->cutoff_error,
                                    s->integral_error, s->check_error, s->ends_error, s->inner_error, s->slab_error,
                                    s->dipole, s->gap};
            printf("%s", names[a]);
            bits(all, 17);
            bits(s->cell[0], 9);
            printf(" %" PRId32 " %" PRId32 "\n", s->warnings, s->sites);
            for (size_t i = 0; i < sites; i++) {
                const phaseshifts_sphere *p = &spheres[i];
                const double values[6] = {p->radius, p->charge, p->step, p->coulomb, p->density, p->table_end};
                printf("%s", names[a]);
                bits(p->position, 3);
                bits(values, 6);
                printf(" %" PRId32 " %" PRId32 "\n", p->kind, p->same_as);
                for (size_t k = 0; k < points; k++) {
                    printf("%s", names[a]);
                    for (size_t part = 0; part < 4; part++) bits(&curves[(4 * i + part) * points + k], 1);
                    printf("\n");
                }
            }
            double energies[2] = {1.0 - summary.constant, 4.0 - summary.constant};
            const double *last = &curves[4 * points * (sites - 1)];
            phaseshifts_phase phases[10];
            expect(phaseshifts_solve(last, last + points, points, spheres[sites - 1].charge,
                                     spheres[sites - 1].radius, energies, 2, 4, NULL, phases),
                   PHASESHIFTS_OK, "no error");
            print(names[a], phases, 10);
            free(before_spheres);
            before = summary, before_spheres = spheres;
        }
        for (size_t i = 0; i < atom_count; i++) free((void *)atoms[i].r), free((void *)atoms[i].density);
        free(head), free(atoms), free(vector), free(cell), free(site), free(x), free(curves);
        fclose(f);
    }
    free(before_spheres);
    return 0;
}

/* Wrong pointers and lengths, and the details of an error. */
static void wrong_crystals(void) {
    double r[8], n[8], curves[2 * 4 * 7], *odd = (double *)((char *)curves + 4);
    for (int i = 0; i < 8; i++) r[i] = i + 1, n[i] = 0;
    phaseshifts_atom atom = {r, n, 8, 0, 0};
    const double cell[3][3] = {{4, 0, 0}, {0, 4, 0}, {0, 0, 4}};
    phaseshifts_site sites[2] = {{{0, 0, 0}, 1.5, 0}, {{0, 0, 2}, 0.5, 0}};
    phaseshifts_crystal_options o;
    phaseshifts_crystal_defaults(&o);
    phaseshifts_crystal_defaults(NULL);
    o.points = 7;
    phaseshifts_crystal_input good = {&atom, 1, cell, 3, sites, 2, &o, NULL, NULL}, in = good;
    phaseshifts_summary s;
    phaseshifts_sphere p[2];
    phaseshifts_fault f;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_OK, "no error");
    if (p[0].radius != 1.5 || p[1].step != 0 || curves[27] != 0 || s.sites != 2) exit(1);
    expect(phaseshifts_crystal(NULL, &s, p, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_crystal(&in, NULL, p, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_crystal(&in, &s, NULL, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_crystal(&in, &s, p, NULL, 56, NULL), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_crystal(&in, &s, p, odd, 56, NULL), PHASESHIFTS_POINTER, "aligned");
    expect(phaseshifts_crystal(&in, &s, p, curves, SIZE_MAX, NULL), PHASESHIFTS_POINTER, "length");
    expect(phaseshifts_crystal(&in, &s, p, curves, 55, NULL), PHASESHIFTS_LENGTH, "length");
    in.atoms = NULL;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    in = good, in.cell = NULL;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    in = good, in.sites = NULL;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    in = good, in.site_count = SIZE_MAX;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_POINTER, "length");
    in = good, in.vector_count = 4;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_CELL, "vectors");
    in = good, in.vector_count = 2;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_BULK, "bulk");
    in.bulk = &s;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    in = good, atom.density = NULL;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_POINTER, "null");
    atom.density = n, o.slab = 2;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_CRYSTAL_OPTIONS, "option");
    o.slab = 0, o.points = -1;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, NULL), PHASESHIFTS_CRYSTAL_OPTIONS, "option");
    o.points = 7, sites[1].position[2] = 1.9;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, &f), PHASESHIFTS_OVERLAP, "overlap");
    if (f.first != 0 || f.second != 1 || fabs(f.value - 0.1) > 1e-12) exit(1);
    /* the details of the error before must not stay */
    expect(phaseshifts_crystal(&in, &s, p, NULL, 56, &f), PHASESHIFTS_POINTER, "null");
    if (f.first != -1 || f.second != -1 || f.value != 0) exit(1);
    f.first = 5;
    expect(phaseshifts_crystal(NULL, &s, p, curves, 56, &f), PHASESHIFTS_POINTER, "null");
    if (f.first != -1) exit(1);
    sites[1].position[2] = 8;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, &f), PHASESHIFTS_SAME_PLACE, "same place");
    /* a radius of the result which is not possible */
    sites[1].position[2] = 2, o.first_radius = 1e-310;
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, &f), PHASESHIFTS_CRYSTAL_OPTIONS, "radii");
    o.first_radius = 1e-5, r[3] = r[2];
    expect(phaseshifts_crystal(&in, &s, p, curves, 56, &f), PHASESHIFTS_MESH_NOT_INCREASING, "increase");
    if (f.first != 0 || f.second != -1) exit(1);
    for (int32_t i = 1; i <= 1024; i *= 2)
        if (strstr(phaseshifts_warning(i), "unknown")) exit(1);
    if (!strstr(phaseshifts_warning(3), "unknown")) exit(1);
}

/* The shells of the table, and the free atoms of tests/interfaces/atoms.txt. */
static int atoms(const char *file) {
    phaseshifts_shell shells[PHASESHIFTS_SHELLS];
    for (int32_t z = 0; z <= 104; z++) {
        for (int32_t charge = -2; charge <= 7; charge++) {
            int32_t n = phaseshifts_configuration(z, charge, shells);
            if (phaseshifts_configuration(z, charge, NULL) != n || n > PHASESHIFTS_SHELLS) return 1;
            printf("shells %" PRId32 " %" PRId32, z, charge);
            for (int32_t i = 0; i < n; i++)
                printf(" %" PRIu32 " %" PRIu32 " %.0f", shells[i].n, shells[i].l, shells[i].electrons);
            printf("\n");
        }
    }
    FILE *f = fopen(file, "r");
    char line[1000];
    if (!f || !fgets(line, sizeof line, f)) return 2;
    while (fgets(line, sizeof line, f)) {
        char *name = strtok(line, " "), *word;
        double x[100];
        size_t n = 0;
        while ((word = strtok(NULL, " \n"))) x[n++] = atof(word);
        phaseshifts_free_atom_options o;
        phaseshifts_free_atom_defaults(&o);
        if (o.exchange != 2.0 / 3.0 || o.step != 0.0125 || o.sphere_charge != 0 || o.max_iterations != 100 ||
            o.model != PHASESHIFTS_MODEL_RELATIVISTIC || o.speed_of_light != 137.035999177)
            return 4;
        o.exchange = x[2], o.speed_of_light = x[3], o.step = x[4], o.sphere_charge = x[5], o.sphere_radius = x[6];
        o.model = (int32_t)x[7], o.max_iterations = (int32_t)x[8];
        size_t count = (n - 9) / 3, room = 12500;
        for (size_t i = 0; i < count; i++) {
            const phaseshifts_shell shell = {(uint32_t)x[9 + 3 * i], (uint32_t)x[10 + 3 * i], x[11 + 3 * i]};
            shells[i] = shell;
        }
        phaseshifts_free_atom_summary s;
        phaseshifts_level levels[PHASESHIFTS_LEVELS];
        double *r = malloc(room * sizeof *r), *density = malloc(room * sizeof *density);
        phaseshifts_fault fault;
        int32_t status = phaseshifts_free_atom((int32_t)x[0], x[1], count ? shells : NULL, count, &o, &s, levels, r,
                                               density, room, &fault);
        if (status) {
            printf("%s status %" PRId32 " %" PRId32 " %" PRId32, name, status, fault.first, fault.second);
            bits(&fault.value, 1);
            printf("\n");
        } else {
            const double all[12] = {s.charge, s.electrons, s.total, s.kinetic, s.nuclear, s.hartree,
                                    s.exchange_correlation, s.sphere, s.square_radius, s.virial, s.total_error,
                                    s.level_error};
            printf("%s", name);
            bits(all, 12);
            printf(" %" PRId32 " %" PRId32 " %" PRId32 "\n", s.iterations, s.points, s.levels);
            for (int32_t i = 0; i < s.levels; i++) {
                const phaseshifts_level *p = &levels[i];
                printf("%s %" PRIu32 " %" PRIu32 " %" PRIu32, name, p->n, p->l, p->two_j);
                bits(&p->electrons, 1), bits(&p->energy, 1);
                printf("\n");
            }
            for (int32_t i = 0; i < s.points; i++) {
                printf("%s", name);
                bits(&r[i], 1), bits(&density[i], 1);
                printf("\n");
            }
        }
        free(r), free(density);
    }
    fclose(f);
    return 0;
}

/* Wrong pointers and lengths, and the way from an element to the phases. */
static void wrong_atoms(void) {
    static double r[2000], n[2000], curves[4 * 600];
    phaseshifts_free_atom_summary s;
    phaseshifts_level levels[PHASESHIFTS_LEVELS];
    phaseshifts_fault f;
    phaseshifts_shell shell = {1, 0, 2};
    phaseshifts_free_atom_defaults(NULL);
    double *odd = (double *)((char *)r + 4);
    phaseshifts_level *odd_level = (phaseshifts_level *)((char *)levels + 4);
    expect(phaseshifts_free_atom(2, 0, NULL, 0, NULL, NULL, levels, r, n, 2000, &f), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_free_atom(2, 0, NULL, 0, NULL, &s, NULL, r, n, 2000, &f), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_free_atom(2, 0, NULL, 0, NULL, &s, odd_level, r, n, 2000, &f), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_free_atom(2, 0, NULL, 0, NULL, &s, levels, NULL, n, 2000, &f), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_free_atom(2, 0, NULL, 0, NULL, &s, levels, r, NULL, 2000, &f), PHASESHIFTS_POINTER, "null");
    expect(phaseshifts_free_atom(2, 0, NULL, 0, NULL, &s, levels, odd, n, 1000, &f), PHASESHIFTS_POINTER, "aligned");
    expect(phaseshifts_free_atom(2, 0, NULL, 0, NULL, &s, levels, r, n, SIZE_MAX, &f), PHASESHIFTS_POINTER, "length");
    expect(phaseshifts_free_atom(2, 0, &shell, SIZE_MAX, NULL, &s, levels, r, n, 2000, &f), PHASESHIFTS_POINTER, "length");
    expect(phaseshifts_free_atom(-2, 0, NULL, 0, NULL, &s, levels, r, n, 2000, NULL), PHASESHIFTS_NUCLEAR_CHARGE, "103");
    phaseshifts_free_atom_options o;
    phaseshifts_free_atom_defaults(&o);
    for (o.model = -1; o.model <= 4; o.model += 5)
        expect(phaseshifts_free_atom(2, 0, NULL, 0, &o, &s, levels, r, n, 2000, &f), PHASESHIFTS_ATOM_OPTIONS, "model");
    shell.electrons = 3;
    expect(phaseshifts_free_atom(3, 0, &shell, 1, NULL, &s, levels, r, n, 2000, &f), PHASESHIFTS_SHELL, "shell");
    if (f.first != 0 || f.second != -1 || f.value != 3) exit(1);
    /* the details of the error before must not stay */
    expect(phaseshifts_free_atom(3, 0, &shell, 1, NULL, NULL, levels, r, n, 2000, &f), PHASESHIFTS_POINTER, "null");
    if (f.first != -1 || f.value != 0) exit(1);
    /* a list without shells is not the same as NULL */
    expect(phaseshifts_free_atom(2, 0, &shell, 0, NULL, &s, levels, r, n, 2000, &f), PHASESHIFTS_ELECTRON_COUNT, "electrons");
    expect(phaseshifts_free_atom(29, 0, NULL, 0, NULL, &s, levels, r, n, 100, &f), PHASESHIFTS_LENGTH, "room");
    if (f.value != s.points || s.points < 1000 || s.levels != 10) exit(1);
    expect(phaseshifts_free_atom(29, 0, NULL, 0, NULL, &s, levels, r, n, (size_t)s.points, &f), PHASESHIFTS_OK, "no error");
    phaseshifts_atom atom = {r, n, (size_t)s.points, s.charge, s.electrons};
    const double h = 3.4157, cell[3][3] = {{0, h, h}, {h, 0, h}, {h, h, 0}};
    phaseshifts_site site = {{0, 0, 0}, 0, 0};
    phaseshifts_crystal_input in = {&atom, 1, cell, 3, &site, 1, NULL, NULL, NULL};
    phaseshifts_summary crystal;
    phaseshifts_sphere sphere;
    phaseshifts_phase p[3];
    expect(phaseshifts_crystal(&in, &crystal, &sphere, curves, 2400, &f), PHASESHIFTS_OK, "no error");
    const double energy = 1;
    expect(phaseshifts_solve(curves, curves + 600, 600, sphere.charge, sphere.radius, &energy, 1, 2, NULL, p), PHASESHIFTS_OK, "no error");
    if (fabs(p[2].mean + 0.19102529) > 1e-6 || crystal.warnings) exit(1);
}

int main(int count, char **names) {
    if (phaseshifts_interface() != PHASESHIFTS_INTERFACE) return 5;
    wrong_input();
    wrong_crystals();
    wrong_atoms();
    if (count == 3 && !strcmp(names[1], "atoms")) return atoms(names[2]);
    if (count > 3 && !strcmp(names[1], "crystals")) return crystals(names[2], names + 3, count - 3);
    for (int a = 2; a < count; a++) {
        char path[1000];
        snprintf(path, sizeof path, "%s/%s.txt", names[1], names[a]);
        FILE *f = fopen(path, "r");
        if (!f) return 2;
        double *head = numbers(f, 6);
        size_t n = (size_t)head[3], m = (size_t)head[4], l_max = (size_t)head[5], values = m * (l_max + 1);
        double *r = numbers(f, n), *v = numbers(f, n), *e = numbers(f, m);
        phaseshifts_phase *out = malloc(values * sizeof *out);
        phaseshifts_options options;
        phaseshifts_defaults(&options);
        options.speed_of_light = head[2];
        expect(phaseshifts_solve(r, v, n, head[0], head[1], e, m, l_max, &options, out), PHASESHIFTS_OK, "no error");
        print(names[a], out, values);
        double change;
        expect(phaseshifts_make_continuous(out, e, m, l_max, &change), PHASESHIFTS_OK, "no error");
        if (!(change >= 0 && change <= 1.5707963267948968)) return 3;
        print(names[a], out, values);
        fclose(f);
        free(head), free(r), free(v), free(e), free(out);
    }
    return 0;
}
