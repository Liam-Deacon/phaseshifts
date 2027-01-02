/* A library of interface 1 which does nothing else. parity.sh links the C driver with it: the
 * driver must end with 3 before it calls anything else. */
#include <stdio.h>
#include <stdlib.h>

#include "phsh_job.h"

static void called(const char *name) {
    fprintf(stderr, "called %s\n", name);
    exit(9);
}

int32_t phsh_job_interface(void) { return 1; }

int32_t phsh_job_seal(const uint8_t *request, size_t length, phsh_job_bytes **result) {
    called("seal");
    return 0;
}

int32_t phsh_job_prepare(const uint8_t *request, size_t length, phsh_job_prepared **prepared,
                         phsh_job_bytes **failure) {
    called("prepare");
    return 0;
}

int32_t phsh_job_evaluate(const phsh_job_prepared *prepared, const double *positions, size_t atoms,
                          phsh_job_bytes **result) {
    called("evaluate");
    return 0;
}

const uint8_t *phsh_job_data(const phsh_job_bytes *bytes) {
    called("data");
    return NULL;
}

size_t phsh_job_length(const phsh_job_bytes *bytes) {
    called("length");
    return 0;
}

void phsh_job_free_bytes(phsh_job_bytes *bytes) { called("free_bytes"); }

void phsh_job_free_prepared(phsh_job_prepared *prepared) { called("free_prepared"); }
