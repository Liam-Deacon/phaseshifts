/* Densities of free atoms, muffin-tin potential of a crystal or slab from them, and phase shifts of
 * one muffin-tin sphere for low-energy electron diffraction, from the radial Dirac equation.
 * MIT licence.
 *
 * Units: Bohr, Hartree, radian. The conventions are described in docs/details.md.
 * The functions are thread safe: they have no state.
 */
#ifndef PHASESHIFTS_H
#define PHASESHIFTS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Version of the structures and functions of this file. phaseshifts_interface returns the one of the
 * library: if both differ, the program must be compiled again with the right header. */
#define PHASESHIFTS_INTERFACE 3
int32_t phaseshifts_interface(void);

/* Status codes. 0 means success, for all others phaseshifts_message has a text. */
enum {
    PHASESHIFTS_OK = 0,
    PHASESHIFTS_LENGTH = 1,
    PHASESHIFTS_NOT_FINITE = 2,
    PHASESHIFTS_MESH_NOT_INCREASING = 3,
    PHASESHIFTS_RADIUS = 4,
    PHASESHIFTS_CHARGE = 5,
    PHASESHIFTS_ENERGY = 6,
    PHASESHIFTS_SPEED_OF_LIGHT = 7,
    PHASESHIFTS_TOLERANCE = 8,
    PHASESHIFTS_TOO_MANY_L = 9,
    PHASESHIFTS_ENERGY_RANGE = 10,
    PHASESHIFTS_NO_RESULT = 11,
    PHASESHIFTS_POINTER = 12,
    PHASESHIFTS_INTERNAL = 13,
    /* only from phaseshifts_crystal */
    PHASESHIFTS_DENSITY = 14,
    PHASESHIFTS_TABLE_END = 15,
    PHASESHIFTS_ELECTRONS = 16,
    PHASESHIFTS_ELECTRONS_ANGSTROM = 17,
    PHASESHIFTS_ELECTRONS_RADIAL = 18,
    PHASESHIFTS_CELL = 19,
    PHASESHIFTS_SITE = 20,
    PHASESHIFTS_SAME_PLACE = 21,
    PHASESHIFTS_OVERLAP = 22,
    PHASESHIFTS_SPHERE_RADIUS = 23,
    PHASESHIFTS_CHARGED_CELL = 24,
    PHASESHIFTS_DIPOLE = 25,
    PHASESHIFTS_BULK = 26,
    PHASESHIFTS_TABLE_START = 27,
    PHASESHIFTS_TOO_MANY_NEIGHBOURS = 28,
    PHASESHIFTS_TABLE_ACCURACY = 29,
    PHASESHIFTS_ACCURACY = 30,
    PHASESHIFTS_CRYSTAL_OPTIONS = 31,
    PHASESHIFTS_GEOMETRY = 32,
    PHASESHIFTS_BULK_CELL = 33,
    PHASESHIFTS_MEMORY = 34,
    /* only from phaseshifts_free_atom */
    PHASESHIFTS_NUCLEAR_CHARGE = 35,
    PHASESHIFTS_SHELL = 36,
    PHASESHIFTS_ELECTRON_COUNT = 37,
    PHASESHIFTS_NO_CONFIGURATION = 38,
    PHASESHIFTS_NEGATIVE_ION = 39,
    PHASESHIFTS_NOT_BOUND = 40,
    PHASESHIFTS_ATOM_OPTIONS = 41,
    PHASESHIFTS_NOT_CONVERGED = 42,
    PHASESHIFTS_LONG_TAIL = 43,
    PHASESHIFTS_SELF_TEST = 44,
    PHASESHIFTS_WATSON_SPHERE = 45,
    PHASESHIFTS_OPEN_SHELLS = 46 /* only with PHASESHIFTS_MODEL_HARTREE_FOCK */
};

typedef struct {
    double speed_of_light;        /* Hartree units */
    double tolerance;             /* 1e-15 to 1e-3 */
    int32_t relativistic_outside; /* 1: k = sqrt(2E + E^2/c^2), 0: k = sqrt(2E) */
    int32_t extend_potential;     /* 1: the radius may be beyond the last mesh point, by at most
                                   * one mesh interval, 0: this is an error (default) */
} phaseshifts_options;

/* S = ((l + 1) exp(2i up) + l exp(2i down))/(2l + 1) = coherence exp(2i mean) gives the average
 * of t = (S - 1)/(2i) over both spins. If coherence is clearly smaller than 1, no single real
 * phase does this, use up and down then. */
typedef struct {
    double up;         /* phase for j = l + 1/2, between -pi/2 and pi/2 */
    double down;       /* phase for j = l - 1/2, the value nearest to up, equal to up for l = 0 */
    double mean;       /* half of the angle of S, on the branch nearest to up */
    double coherence;  /* absolute value of S, 1 for equal phases */
    double error;      /* limit of the numerical error of the phases without the interpolation */
    double mesh_error; /* estimated effect of the interpolation of the potential on them */
} phaseshifts_phase;

/* Write the default options. */
void phaseshifts_defaults(phaseshifts_options *options);

/* Phases for all energies and l = 0 to l_max.
 *
 * r, v:     `points` radii (at least 7, larger than 0, increasing, any spacing) and V(r),
 *           attractive = negative. All must belong to one smooth curve, also beyond the radius
 * charge:   nuclear charge Z with V -> -Z/r at the origin, 0 for a potential which is finite there
 * radius:   muffin-tin radius, strictly larger than r[0] and at most r[points - 1] unless extended
 * energies: `energy_count` energies above the muffin-tin zero
 * options:  can be NULL for the default options
 * result:   room for energy_count * (l_max + 1) phases. Energy number i and l are at index
 *           i * (l_max + 1) + l. Incomplete if the status is not 0.
 */
int32_t phaseshifts_solve(const double *r, const double *v, size_t points, double charge, double radius,
                          const double *energies, size_t energy_count, size_t l_max,
                          const phaseshifts_options *options, phaseshifts_phase *result);

/* Add multiples of pi to up, down and mean, to each curve separately, so that they are continuous
 * over the energy for each l. They start with the values at energies[0]. The energies must
 * increase (status PHASESHIFTS_ENERGY) and be close enough together: largest_change (can be NULL)
 * gets the largest change between two energies which is left. If it is not much smaller than pi/2
 * the result is not reliable. */
int32_t phaseshifts_make_continuous(phaseshifts_phase *table, const double *energies, size_t energy_count,
                                    size_t l_max, double *largest_change);

/* Text for a status code. Static, must not be freed. */
const char *phaseshifts_message(int32_t status);

/* ---------------------------------------------------------------------------------------------
 * Potential of a crystal or slab. Bohr and Hartree, attraction negative, zero = vacuum. */

/* One kind of free atom. An empty sphere has the charge 0, 0 electrons and only zeros. */
typedef struct {
    const double *r;       /* radii, larger than 0 and increasing, for example logarithmic from 1e-6
                            * with steps of 0.0125 to a radius with less than 1e-7 electrons outside. It must
                            * start at or before the first radius of the results */
    const double *density; /* electrons per cubic Bohr, not multiplied with r^2 or 4 pi r^2. Noise far
                            * outside can have both signs, if it is less than 1e-5 electrons */
    size_t points;         /* at least 7 */
    double charge;         /* nuclear charge */
    double electrons;      /* equal to the charge for a neutral atom */
} phaseshifts_atom;

typedef struct {
    double position[3]; /* Cartesian */
    double radius;      /* muffin-tin radius, 0: from the potentials of the free atoms */
    uint32_t kind;      /* index in the list of atoms */
} phaseshifts_site;

typedef struct {
    double exchange;       /* alpha: usually 2/3 (default) to 1 (Slater), accepts 0 to 1.5 */
    double first_radius;   /* of the results, default 1e-5 */
    double max_error;      /* largest allowed `error` of the result, default 1e-5 */
    int32_t points;        /* radii for each sphere, default 600 */
    int32_t constant;      /* exchange between the spheres: 0 mean of V_x(n), 1 V_x(mean of n) */
    int32_t slab;          /* constant of a slab. 0: from the bulk crystal, 1: mean between its outer
                            * planes (single layer). For 0 the atoms and radii of the bulk must be
                            * in the middle of the slab, and with ions a complete repeat of its
                            * cell and one more plane */
    int32_t allow_overlap; /* 1: accept spheres which overlap */
} phaseshifts_crystal_options;

typedef struct {
    double constant;       /* the constant between the spheres which was subtracted from V */
    double mean;           /* the constant for option constant = 0 */
    double mean_density;   /* the constant for option constant = 1 */
    double coulomb;        /* mean Coulomb potential between the spheres */
    double density;        /* mean density between the spheres */
    double volume;         /* between the spheres, 0 for a slab with slab = 0 */
    double cutoff;         /* all neighbours up to this distance are included */
    double error;          /* estimated numerical error in Hartree of the constant, and of the
                            * potentials beyond 0.5 Bohr: the sum of the next five */
    double table_error;    /* from the density tables */
    double cutoff_error;   /* from the neighbours */
    double integral_error; /* from the integral between the spheres */
    double check_error;    /* difference of two different calculations */
    double ends_error;     /* from both ends of the tables */
    double inner_error;    /* the same as error, but for all radii */
    double slab_error;     /* how well a slab agrees with the bulk, not a part of error */
    double dipole;         /* potential of an electron above a slab of ions minus the one below. Above
                            * is the side to which the cross product of both vectors points */
    double gap;            /* no place is farther from the nearest sphere, for a slab with slab = 0
                            * half of the largest distance along the normal without spheres */
    double cell[3][3];     /* lattice vectors of the input, for a slab the third one is 0 */
    int32_t warnings;      /* sum of the numbers 1, 2, 4 to 1024, see phaseshifts_warning */
    int32_t sites;
} phaseshifts_summary;

typedef struct {
    double position[3]; /* as in the input */
    double radius;
    double charge;    /* nuclear charge for phaseshifts_solve */
    double step;      /* V at the radius */
    double coulomb;   /* average of the Coulomb potential at the radius, before the constant */
    double density;   /* average of the density at the radius */
    double table_end; /* last radius of the density table which was used: it ends before noise */
    int32_t kind;
    int32_t same_as;  /* first site of the same kind with the same potential, or the site itself */
} phaseshifts_sphere;

/* Which input an error is about. */
typedef struct {
    double value;   /* a distance, number of electrons or error, see the text of the status */
    int32_t first;  /* index of the site, of the atom (status 1 to 3, 14 to 18 and 27) or of the shell
                     * (status 36), or n of a level or shell (status 11, 39, 40, 43, 46), or -1 */
    int32_t second; /* second site or shell, or l of the level, or -1 */
} phaseshifts_fault;

typedef struct {
    const phaseshifts_atom *atoms;
    size_t atom_count;
    const double (*cell)[3]; /* lattice vectors in Cartesian coordinates */
    size_t vector_count;     /* 3 for a crystal, 2 for a slab */
    const phaseshifts_site *sites;
    size_t site_count;       /* no fixed limit, see docs/details.md for the time and the memory */
    const phaseshifts_crystal_options *options; /* NULL: default options */
    const phaseshifts_summary *bulk;            /* result for the bulk crystal with the same list */
    const phaseshifts_sphere *bulk_spheres;     /* of atoms, for a slab with slab = 0, or NULL */
} phaseshifts_crystal_input;

/* Write the default options. */
void phaseshifts_crystal_defaults(phaseshifts_crystal_options *options);

/* Potentials of all spheres.
 *
 * summary: room for one
 * spheres: room for site_count, in the order of the sites
 * curves:  room for curves_length = 4 * points * site_count numbers. Site number i has at
 *          4 * points * i the radii, then V relative to the constant, the Coulomb part of V before
 *          the constant is subtracted, and the density, `points` numbers each. The last radius
 *          is the muffin-tin radius.
 * fault:   gets details if the status is not 0, and 0, -1, -1 if there are none. Can be NULL
 *
 * The results are incomplete if the status is not 0. Look at summary->warnings if it is 0.
 *
 * For the phases of site i give its radii and its V to phaseshifts_solve, with points,
 * spheres[i].charge and spheres[i].radius. An electron with the energy E far away from the crystal
 * has the energy E - summary->constant there. This is the only shift, it must be made once. */
int32_t phaseshifts_crystal(const phaseshifts_crystal_input *input, phaseshifts_summary *summary,
                            phaseshifts_sphere *spheres, double *curves, size_t curves_length,
                            phaseshifts_fault *fault);

/* Text for one of the numbers in warnings. Static, must not be freed. */
const char *phaseshifts_warning(int32_t number);

/* ---------------------------------------------------------------------------------------------
 * Density of a free atom or ion. Bohr and Hartree. */

/* Electrons in one shell, for example 3d8 is {3, 2, 8}. */
typedef struct {
    uint32_t n;       /* 1 to 8 */
    uint32_t l;       /* 0 to 3 */
    double electrons; /* 0 to 2 (2 l + 1), also a fraction */
} phaseshifts_shell;

/* Exchange and correlation of the electrons of a free atom. More models can be added later as new numbers,
 * without a change of the structures. An unknown number is an error (status 41). */
enum {
    PHASESHIFTS_MODEL_RELATIVISTIC = 0, /* default: local density with the exchange of a relativistic electron
                                         * gas and the correlation of Vosko, Wilk and Nusair */
    PHASESHIFTS_MODEL_LOCAL = 1,        /* the same with the exchange without relativity */
    PHASESHIFTS_MODEL_EXCHANGE_ONLY = 2, /* this exchange without correlation (X-alpha) */
    PHASESHIFTS_MODEL_HARTREE_FOCK = 3  /* exact exchange in the free atom, relativistic, mean over all states of
                                         * the configuration, no correlation and no Breit interaction. It changes
                                         * only the density of the free atom: the exchange of the scattered
                                         * electron is the option of phaseshifts_crystal. `exchange` is not used.
                                         * Another model, not a better one in every case, see docs/details.md */
};

typedef struct {
    double exchange;        /* factor alpha of the local exchange, 0 to 1.5: 2/3 (default), 1 (Slater) */
    double speed_of_light;  /* at least 1.1 times the nuclear charge. Very large: without relativity */
    double step;            /* largest step of ln r, default 0.0125, from 0.002 to 0.05 (Hartree-Fock: to 0.025).
                             * The real one is a little smaller, so that it fits to the end of the mesh, or up
                             * to a third smaller, so that it fits to a sphere too. A few excited atoms get
                             * much smaller ones, but no ground state */
    double sphere_charge;   /* Watson sphere, only for negative ions: a positive charge, 0: none (default) */
    double sphere_radius;   /* in Bohr. With Hartree-Fock at most 5, because wider spheres can have several
                             * solutions. Crystals need about 2 to 4.3 */
    int32_t model;          /* one of the numbers above */
    int32_t max_iterations; /* default 100 */
} phaseshifts_free_atom_options;

typedef struct {
    double charge;    /* nuclear charge */
    double electrons;
    double total;     /* total energy without the rest energy and `sphere`: the sum of the next four */
    double kinetic;
    double nuclear;
    double hartree;
    double exchange_correlation; /* with Hartree-Fock only the exchange */
    double sphere;          /* energy of the electrons in the potential of the Watson sphere */
    double square_radius;   /* sum of r^2 over all electrons */
    double virial;          /* difference of both sides of the virial theorem */
    double total_error;     /* estimated numerical error of the total energy, */
    double level_error;     /* and of the levels. For excited atoms the real error of a level was up to 118 times
                             * larger, but at most 1.1e-6 Hartree (with the default step). Both are no limits */
    int32_t iterations;
    int32_t points; /* number of radii of the table */
    int32_t levels; /* number of levels */
} phaseshifts_free_atom_summary;

typedef struct {
    uint32_t n;
    uint32_t l;
    uint32_t two_j; /* 2 j: 2 l - 1 or 2 l + 1 */
    double electrons;
    double energy;
} phaseshifts_level;

#define PHASESHIFTS_SHELLS 26 /* no atom has more shells */
#define PHASESHIFTS_LEVELS 44 /* or levels */

/* Write the default options. */
void phaseshifts_free_atom_defaults(phaseshifts_free_atom_options *options);

/* Default shells for z = 1 to 103 and selected ions. Negative ions use closed shells.
 * Not every entry is a ground state. shells: room for
 * PHASESHIFTS_SHELLS, or NULL. The result is their number, 0 if the table does not have this ion. */
int32_t phaseshifts_configuration(int32_t z, int32_t charge, phaseshifts_shell *shells);

/* Density of the free atom with the nuclear charge z and z - charge electrons.
 *
 * shells:     shell_count shells, or NULL for the ones of phaseshifts_configuration
 * options:    can be NULL for the default options
 * summary:    room for one
 * levels:     room for PHASESHIFTS_LEVELS, in the order of the table and not of your shells
 * r, density: room for `points` numbers. 12500 are always enough. 25 / step (2000 for the default step)
 *             are enough for a ground state without a sphere, and 35 / step for one with a sphere. If there are too few, the status is 1 and
 *             summary->points and the value of fault say how many are needed
 * fault:      gets details if the status is not 0, can be NULL
 *
 * For phaseshifts_crystal put r, density, summary.points, summary.charge and summary.electrons into a
 * phaseshifts_atom. */
int32_t phaseshifts_free_atom(int32_t z, double charge, const phaseshifts_shell *shells, size_t shell_count,
                              const phaseshifts_free_atom_options *options,
                              phaseshifts_free_atom_summary *summary, phaseshifts_level *levels, double *r,
                              double *density, size_t points, phaseshifts_fault *fault);

#ifdef __wasm__
/* Memory for the arrays, only in the WebAssembly module. NULL if there is not enough. */
void *phaseshifts_alloc(size_t bytes);
void phaseshifts_free(void *pointer, size_t bytes);
#endif

#ifdef __cplusplus
}
#endif

#endif
