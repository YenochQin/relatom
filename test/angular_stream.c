/* Independent little-endian decoder for the "strong" transition and "even"
 * identity JJ2LSJ fixtures. Never read a padded C struct from disk. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static FILE *input;

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "angular stream check failed at byte %ld: %s\n", ftell(input), #expr); \
    exit(EXIT_FAILURE); \
} } while (0)

static uint64_t field(unsigned width) {
    uint64_t value = 0;
    for (unsigned i = 0; i < width; ++i) {
        int byte = fgetc(input);
        CHECK(byte != EOF);
        value |= (uint64_t)byte << (8 * i);
    }
    return value;
}

static int32_t index32(void) {
    return (int32_t)field(4);
}

static double coefficient(void) {
    uint64_t bits = field(8);
    double value;
    CHECK(sizeof value == sizeof bits);
    memcpy(&value, &bits, sizeof value);
    CHECK(isfinite(value));
    return value;
}

static void tag(const char *expected) {
    char bytes[8];
    CHECK(fread(bytes, 1, 8, input) == 8);
    CHECK(memcmp(bytes, expected, 8) == 0);
}

static void basis(void) {
    for (int i = 0; i < 64; ++i) {
        int c = fgetc(input);
        CHECK(c != EOF && c != 0 && strchr("0123456789abcdef", c));
    }
}

static void transition(int multipole, int rank) {
    int ranks = rank < 0 ? 1 : 2;
    tag("TRN--ANG");
    basis();
    basis();
    CHECK(index32() == multipole);
    CHECK(index32() == 0);
    CHECK(index32() == ranks);
    CHECK(index32() == rank);
    for (int block = 1; block <= 2; ++block) {
        CHECK(index32() == block);
        CHECK(index32() == 1);
        CHECK(index32() == 4);
        CHECK(index32() == 2);
        if (rank >= 0) {
            CHECK(index32() == ranks);
            CHECK(index32() == rank);
        }
        int groups = block == 1 ? (multipole == -1 ? 2 / ranks : 0)
                                : (multipole == 1 && rank != 1);
        CHECK(index32() == groups);
        for (int g = 0; g < groups; ++g) {
            int bra = 1 + g + (rank == 1);
            CHECK(index32() > 0);
            CHECK(index32() == 1);
            CHECK(index32() == bra);
            CHECK(index32() == 1);
            CHECK(fabs(coefficient() - 1.0) < 1e-12);
        }
    }
    long bytes = ftell(input);
    CHECK(field(8) == (uint64_t)bytes);
    tag("TRN-DONE");
}

static void jj2lsj(void) {
    const int rows[] = {16, 8, 22, 6, 16, 4, 10};
    tag("LSJ-TRAN");
    basis();
    CHECK(index32() == 1);
    CHECK(index32() == 2);
    CHECK(index32() == 82);
    CHECK(index32() == 16);
    CHECK(index32() == 7);
    for (int b = 0; b < 7; ++b) {
        CHECK(index32() == b + 1);
        CHECK(index32() == rows[b]);
        CHECK(index32() == rows[b]);
        CHECK(index32() == 2 * b + 1);
    }
    for (int b = 0; b < 7; ++b) {
        CHECK(index32() == b + 1);
        for (int j = 0; j < rows[b]; ++j) CHECK(index32() == 1);
        int count = 0;
        for (int jj = index32(); jj != 0; jj = index32()) {
            CHECK(jj == count % rows[b] + 1);
            CHECK(index32() == count / rows[b] + 1);
            double value = coefficient();
            CHECK(fabs(value) <= 1.0 + 1e-12);
            if (b == 0 && count == 0) CHECK(fabs(value - 0.816496580927726) < 1e-12);
            ++count;
        }
        CHECK(count == rows[b] * rows[b]);
    }
    tag("LSJ-DONE");
}

int main(int argc, char **argv) {
    if (argc != 2 && argc != 4) return EXIT_FAILURE;
    input = fopen(argv[1], "rb");
    if (!input) return EXIT_FAILURE;
    if (argc == 2) jj2lsj();
    else transition(atoi(argv[2]), atoi(argv[3]));
    CHECK(fgetc(input) == EOF && feof(input) && !ferror(input));
    return fclose(input) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
