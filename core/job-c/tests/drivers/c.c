/* The C way of parity.sh: builds the bytes of a request itself and calls phsh_job.h.
 * c_driver folder case.txt...  The folder of each case must be there. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "phsh_job.h"

#if PHSH_JOB_INTERFACE != 2
#error "this driver reads the bytes of interface 2"
#endif

#define CHECK(x) ((x) ? (void)0 : (fprintf(stderr, "line %d: %s\n", __LINE__, #x), exit(1)))
#define ATOMS 16

static FILE *words;
static uint8_t request[4096];
static size_t length;

static const char *word(void) {
    static char text[64];
    CHECK(fscanf(words, "%63s", text) == 1);
    return text;
}

static double number(void) { return strtod(word(), NULL); }

static void put(uint64_t value, int bytes) {
    CHECK(length + (size_t)bytes <= sizeof request);
    while (bytes-- > 0)
        request[length++] = (uint8_t)(value >> (8 * bytes));
}

static void put_float(double value) {
    uint64_t bits;
    value += 0.0;
    memcpy(&bits, &value, 8);
    put(bits, 8);
}

static uint64_t put_int(void) {
    long long value = strtoll(word(), NULL, 10);
    put((uint64_t)value, 4);
    return (uint64_t)value;
}

static uint64_t put_sites(void) {
    uint64_t count = put_int();
    for (uint64_t i = 0; i < count; i++) {
        const char *label = word();
        put(strlen(label), 4);
        for (const char *c = label; *c; c++)
            put((uint8_t)*c, 1);
        put_int();
        for (int x = 0; x < 4; x++)
            put_float(number());
    }
    return count;
}

static FILE *file(const char *folder, const char *name) {
    char path[4096];
    CHECK(snprintf(path, sizeof path, "%s/%s", folder, name) < (int)sizeof path);
    FILE *out = fopen(path, "wb");
    CHECK(out);
    return out;
}

static void save(const char *folder, const char *name, const phsh_job_bytes *bytes) {
    FILE *out = file(folder, name);
    size_t n = phsh_job_length(bytes);
    CHECK(fwrite(phsh_job_data(bytes), 1, n, out) == n && fclose(out) == 0);
}

static uint32_t get(const uint8_t **at) {
    uint32_t value = 0;
    for (int i = 0; i < 4; i++)
        value = value << 8 | *(*at)++;
    return value;
}

static void text(FILE *out, const uint8_t **at) {
    uint32_t n = get(at);
    CHECK(fwrite(*at, 1, n, out) == n);
    *at += n;
}

/* The warning numbers of the bulk and the slab, the last 8 bytes of PSR1. */
static void warnings(const char *folder, const phsh_job_bytes *tables) {
    size_t n = phsh_job_length(tables);
    CHECK(n >= 12 && memcmp(phsh_job_data(tables), "PSR1", 4) == 0);
    const uint8_t *at = phsh_job_data(tables) + n - 8;
    uint32_t bulk = get(&at), slab = get(&at);
    FILE *out = file(folder, "warnings.txt");
    CHECK(fprintf(out, "bulk=%u slab=%u\n", (unsigned)bulk, (unsigned)slab) > 0 && fclose(out) == 0);
}

/* The bytes PSF1 as one line. */
static void line(FILE *out, const char *name, phsh_job_bytes *failure) {
    const uint8_t *at = phsh_job_data(failure);
    CHECK(at && memcmp(at, "PSF1", 4) == 0);
    at += 4;
    fprintf(out, "%s code=", name);
    text(out, &at);
    fprintf(out, " stage=");
    text(out, &at);
    fprintf(out, " ids=");
    for (uint32_t i = 0, n = get(&at); i < n; i++) {
        if (i)
            fputc(',', out);
        text(out, &at);
    }
    fprintf(out, " core=");
    if (*at++)
        fprintf(out, "%d", (int)(int32_t)get(&at));
    else
        fputc('-', out);
    uint32_t n = get(&at);
    const uint8_t *message = at;
    fprintf(out, " forbidden=%d message=%.*s\n", message[n], (int)n, (const char *)message);
    CHECK(message + n + 1 == phsh_job_data(failure) + phsh_job_length(failure));
    phsh_job_free_bytes(failure);
}

int main(int argc, char **argv) {
    /* before anything else: the bytes of another interface must not be read */
    if (phsh_job_interface() != PHSH_JOB_INTERFACE) {
        fprintf(stderr, "the library has interface %d, not %d\n", (int)phsh_job_interface(), PHSH_JOB_INTERFACE);
        return 3;
    }
    CHECK(argc > 2);
    for (int i = 2; i < argc; i++) {
        words = fopen(argv[i], "r");
        CHECK(words);
        char folder[4096];
        const char *slash = strrchr(argv[i], '/');
        const char *name = slash ? slash + 1 : argv[i];
        CHECK(snprintf(folder, sizeof folder, "%s/%.*s", argv[1], (int)strcspn(name, "."), name) < (int)sizeof folder);

        length = 0;
        put(0x50535131, 4); /* PSQ1 */
        for (int x = 0; x < 9; x++)
            put_float(number());
        for (int x = 0; x < 4; x++)
            put_int();
        put_int(); /* repeats */
        put_sites();
        size_t atoms = (size_t)put_sites();
        CHECK(atoms <= ATOMS);
        put_float(number());
        put_float(number());
        put_int();
        size_t vr_at = length;
        put_float(number());
        size_t l_max_at = length;
        put_int();
        put(0, 1); /* no constant */

        const char *kind = word();
        int once = strcmp(kind, "once") == 0;
        CHECK(once || strcmp(kind, "full") == 0);
        double trials[3][3 * ATOMS];
        for (int t = 0; t < (once ? 1 : 3); t++)
            for (size_t x = 0; x < 3 * atoms; x++)
                trials[t][x] = number();
        uint64_t bad_l_max = once ? 0 : strtoull(word(), NULL, 10);
        double bad_vr = once ? 0 : number();
        CHECK(fclose(words) == 0);

        phsh_job_bytes *sealed = NULL, *failure = NULL, *result = NULL;
        phsh_job_prepared *prepared = NULL;
        CHECK(phsh_job_seal(request, length, &sealed) == PHSH_JOB_OK);
        save(folder, "request.bin", sealed);
        CHECK(phsh_job_prepare(phsh_job_data(sealed), phsh_job_length(sealed), &prepared, &failure) == PHSH_JOB_OK);

        if (once) {
            int status = phsh_job_evaluate(prepared, trials[0], atoms, &result);
            if (status == PHSH_JOB_OK) {
                save(folder, "response-A.bin", result);
                warnings(folder, result);
                phsh_job_free_bytes(result);
            } else {
                CHECK(status == PHSH_JOB_FAILURE);
                FILE *stop = file(folder, "failures.txt");
                line(stop, "A", result);
                CHECK(fclose(stop) == 0);
            }
            phsh_job_free_prepared(prepared);
            phsh_job_free_bytes(sealed);
            continue;
        }

        FILE *failures = file(folder, "failures.txt");
        const char *names[] = {"response-A.bin", "response-B.bin", NULL, "response-A2.bin"};
        const int trial[] = {0, 1, 2, 0};
        for (int step = 0; step < 4; step++) {
            int status = phsh_job_evaluate(prepared, trials[trial[step]], atoms, &result);
            if (names[step]) {
                CHECK(status == PHSH_JOB_OK);
                save(folder, names[step], result);
                if (step == 0)
                    warnings(folder, result);
                phsh_job_free_bytes(result);
            } else {
                CHECK(status == PHSH_JOB_FAILURE);
                line(failures, "overlap", result);
            }
        }
        phsh_job_free_prepared(prepared);

        /* the constant with one bit changed */
        uint8_t wrong[4096];
        size_t n = phsh_job_length(sealed);
        CHECK(n <= sizeof wrong);
        memcpy(wrong, phsh_job_data(sealed), n);
        wrong[n - 1] ^= 1;
        CHECK(phsh_job_prepare(wrong, n, &prepared, &failure) == PHSH_JOB_FAILURE && !prepared);
        line(failures, "constant", failure);
        phsh_job_free_bytes(sealed);

        size_t end = length;
        length = vr_at;
        put_float(bad_vr);
        length = l_max_at;
        put(bad_l_max, 4);
        length = end;
        CHECK(phsh_job_seal(request, length, &result) == PHSH_JOB_FAILURE);
        line(failures, "bad", result);
        CHECK(fclose(failures) == 0);
    }
    return 0;
}
