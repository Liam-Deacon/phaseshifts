/* Phase shifts for one surface, from the positions of its atoms: the C and WebAssembly interface of
 * phsh-job. Written by hand. MIT licence.
 *
 * A request and every result are bytes. Integers are u32 or i32 and floats binary64, all
 * big-endian. Text and lists start with their length as u32. -0.0 in a request is written as 0.0.
 *
 * Request "PSQ1", lengths in Angstrom, energies in eV against the vacuum:
 *   4 bytes           "PSQ1"
 *   9 floats          a1, a2 in the surface plane (z = 0), a3 into the bulk (z < 0), Angstrom
 *   4 i32             m11, m12, m21, m22 of the superstructure b1 = m11 a1 + m12 a2, b2 = ...
 *   u32               copies of the bulk atoms along a3 below the overlayer
 *   list of sites     bulk
 *   list of sites     overlayer
 *   2 floats          first energy and difference of two energies, eV
 *   u32               number of energies
 *   float             vr, real part of the inner potential, eV
 *   u32               highest l
 *   1 byte            0 without a constant, 1 with it
 *   float, after 1    constant between the spheres of the bulk, Hartree
 * A site is label (text of 1 to 24 letters, digits or _), z (u32), position (3 floats, Angstrom)
 * and muffin-tin radius (float, Angstrom).
 *
 * Tables "PSR1":
 *   4 bytes           "PSR1"
 *   u32, bytes        the request with the positions of this trial
 *   float             constant, Hartree
 *   list of floats    energies inside, Hartree, one more below and one above the requested ones
 *   list of rows      the bulk rows, then the overlayer rows
 * A row is largest step (rad), smallest coherence, largest error (rad) and a list of phases, l
 * running first. A phase is 6 floats: up, down, mean (rad), coherence, error, mesh_error (rad).
 * Behind the rows:
 *   u32               sum of the numbers of the warnings of phaseshifts-core for the bulk
 *   u32               the same sum for the slab of this trial
 * 0 is no warning. Interface 1 did not have these two numbers. A reader of interface 2 refuses
 * tables without them, because unknown is not the same as 0.
 *
 * Failure "PSF1":
 *   4 bytes           "PSF1"
 *   text              code
 *   text              stage: input, bulk, slab, atom or phase
 *                     (codes slab_not_bulk, thin_slab and inner_error: a warning which stops)
 *   list of texts     ids of the rows, B0 is the first bulk row and O0 the first overlayer row
 *   1 byte, i32       1 and the number of the error of phaseshifts-core, or 0 and nothing
 *   text              message for people
 *   1 byte            1 if the structure is forbidden (its spheres overlap), else 0
 *
 * Ownership: the arrays which you give stay yours and are only read during the call. A result is
 * yours until phsh_job_free_bytes, a prepared surface until phsh_job_free_prepared. Several threads
 * can use one prepared surface at the same time, but none while it is freed.
 *
 * Example, with a request of `length` bytes and `atoms` overlayer positions xyz in Angstrom:
 *
 *   phsh_job_prepared *prepared;
 *   phsh_job_bytes *result;
 *   if (phsh_job_prepare(request, length, &prepared, &result) == PHSH_JOB_OK) {
 *       int32_t status = phsh_job_evaluate(prepared, xyz, atoms, &result);
 *       if (status == PHSH_JOB_OK || status == PHSH_JOB_FAILURE)
 *           use(status, phsh_job_data(result), phsh_job_length(result));
 *       phsh_job_free_bytes(result);
 *       phsh_job_free_prepared(prepared);
 *   } else {
 *       phsh_job_free_bytes(result); // the failure, or null
 *   }
 */
#ifndef PHSH_JOB_H
#define PHSH_JOB_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define PHSH_JOB_INTERFACE 2

#define PHSH_JOB_OK 0
#define PHSH_JOB_FAILURE 1     /* there is no result, the bytes "PSF1" say why */
#define PHSH_JOB_BAD_BYTES 2   /* the bytes of the request cannot be read */
#define PHSH_JOB_BAD_POINTER 3 /* a pointer is null or not aligned, or a length is too large */
#define PHSH_JOB_PANIC 4       /* a fault of this library. WebAssembly stops instead, use a new instance */

typedef struct phsh_job_bytes phsh_job_bytes;
typedef struct phsh_job_prepared phsh_job_prepared;

/* The number of this interface, PHSH_JOB_INTERFACE. */
int32_t phsh_job_interface(void);

/* Calculates the constant between the spheres of the bulk (Hartree). *result gets the request with
 * it (status 0) or the failure (status 1), otherwise null. */
int32_t phsh_job_seal(const uint8_t *request, size_t length, phsh_job_bytes **result);

/* Makes what all trials of a sealed request share. *prepared gets it (status 0), otherwise null.
 * *failure gets the failure (status 1), otherwise null. */
int32_t phsh_job_prepare(const uint8_t *request, size_t length, phsh_job_prepared **prepared,
                         phsh_job_bytes **failure);

/* The tables of one trial. positions has 3 * atoms numbers, x y z of each overlayer row in Angstrom,
 * in the order of the request. *result gets "PSR1" (status 0) or "PSF1" (status 1), otherwise null.
 * Nothing is kept from one call to the next one. */
int32_t phsh_job_evaluate(const phsh_job_prepared *prepared, const double *positions, size_t atoms,
                          phsh_job_bytes **result);

/* The bytes of a result and their number. Null and 0 for null. */
const uint8_t *phsh_job_data(const phsh_job_bytes *bytes);
size_t phsh_job_length(const phsh_job_bytes *bytes);

void phsh_job_free_bytes(phsh_job_bytes *bytes);            /* null does nothing */
void phsh_job_free_prepared(phsh_job_prepared *prepared);   /* null does nothing */

#ifdef __wasm__
/* Memory in the module for the caller, `bytes` bytes aligned for double. Null if there is not
 * enough. Free it with the same number. */
uint8_t *phsh_job_alloc(size_t bytes);
void phsh_job_free(uint8_t *pointer, size_t bytes);
#endif

#ifdef __cplusplus
}
#endif
#endif
