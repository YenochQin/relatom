/* Independent little-endian decoder for TRN--ANG v2 and the strong fixture.
 * Never read a padded C struct from disk. */
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static FILE *input;
static uint64_t consumed;

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "angular stream check failed at byte %" PRIu64 ": %s\n", consumed, #expr); \
    exit(EXIT_FAILURE); \
} } while (0)

static int read_byte(void) {
    int byte = fgetc(input);
    CHECK(byte != EOF && consumed < UINT64_MAX);
    ++consumed;
    return byte;
}

static uint64_t field(unsigned width) {
    uint64_t value = 0;
    for (unsigned i = 0; i < width; ++i) {
        int byte = read_byte();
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
    for (int i = 0; i < 8; ++i) CHECK(read_byte() == expected[i]);
}

static void basis(void) {
    for (int i = 0; i < 64; ++i) {
        int c = read_byte();
        CHECK(c != 0 && strchr("0123456789abcdef", c));
    }
}

struct block {
    int j, parity, rows;
};

static void side(struct block *blocks, int count) {
    for (int i = 0; i < count; ++i) {
        blocks[i].j = index32();
        blocks[i].parity = index32();
        blocks[i].rows = index32();
        CHECK(blocks[i].j > 0 && blocks[i].j <= INT8_MAX && blocks[i].rows > 0);
        CHECK(blocks[i].parity == -1 || blocks[i].parity == 1);
    }
}

static void transition(int multipole, int rank, int ranks, int strong) {
    tag("TRN--ANG");
    CHECK(index32() == 2);
    CHECK(index32() == 2);
    int radix = index32(), orbitals = index32(), ni = index32(), nf = index32();
    CHECK(orbitals > 0 && orbitals < radix && (int64_t)radix * orbitals + orbitals <= INT32_MAX);
    CHECK(ni > 0 && ni <= 10 && nf > 0 && nf <= 10);
    CHECK(multipole >= -9 && multipole <= 9 && multipole && index32() == multipole);
    int different = index32();
    CHECK(!different || (different == 1 && (multipole == 1 || multipole == 2)));
    CHECK(ranks > 0 && ((rank == -1 && ranks == 1) || (rank >= 0 && rank < ranks)));
    CHECK(index32() == ranks);
    CHECK(index32() == rank);
    CHECK(coefficient() == 1.e-10);
    CHECK(field(8) == 0);  /* Final stores +0.0 for the internal cutoff. */
    basis();
    basis();
    CHECK(consumed == 192);
    if (strong) CHECK(orbitals == 4 && ni == 2 && nf == 1 && different == 0);
    int *left = calloc((size_t)orbitals + 1, sizeof *left);
    int *right = calloc((size_t)orbitals + 1, sizeof *right);
    CHECK(left && right);
    for (int a = 1; a <= orbitals; ++a) {
        int n = index32(), kappa = index32();
        left[a] = index32();
        right[a] = index32();
        CHECK(n > 0 && kappa != 0);
        CHECK(left[a] >= 0 && left[a] <= orbitals && right[a] >= 0 && right[a] <= orbitals);
        CHECK(left[a] || right[a]);
        if (strong) {
            CHECK(left[a] == (a < 4 ? a : 0));
            CHECK(right[a] == (a == 4));
        }
    }
    struct block initial[10], final[10];
    side(initial, ni);
    side(final, nf);
    for (int i = 1; i <= ni; ++i) {
        for (int f = 1; f <= nf; ++f) {
            struct block bra = initial[i-1], ket = final[f-1];
            CHECK(index32() == i);
            CHECK(index32() == f);
            int groups = index32();
            CHECK(groups >= 0 && groups <= orbitals * orbitals);
            if (bra.parity * ket.parity != (multipole > 0 ? 1 : -1) ||
                abs(bra.j - ket.j) > 2 * abs(multipole) || bra.j + ket.j - 2 < 2 * abs(multipole) ||
                (different && bra.j == ket.j)) CHECK(groups == 0);
            if (strong) {
                int expected = 0;
                if ((i == 1 && multipole == -1) || (i == 2 && multipole == 1))
                    for (int row = 1; row <= (i == 1 ? 2 : 1); ++row)
                        expected += rank < 0 || (row - 1) % ranks == rank;
                CHECK(groups == expected);
            }
            int previous = 0;
            for (int g = 0; g < groups; ++g) {
                int label = index32(), terms = index32();
                CHECK(label > previous && label / radix <= orbitals && label % radix <= orbitals);
                CHECK(left[label / radix] && right[label % radix]);
                CHECK(terms > 0 && terms <= (int64_t)bra.rows * ket.rows);
                previous = label;
                int last_row = 0, last_col = 0;
                for (int j = 0; j < terms; ++j) {
                    int row = index32(), col = index32();
                    CHECK(row > 0 && row <= bra.rows && col > 0 && col <= ket.rows);
                    CHECK(rank < 0 || (row - 1) % ranks == rank);
                    CHECK(row > last_row || (row == last_row && col > last_col));
                    last_row = row;
                    last_col = col;
                    double value = coefficient();
                    if (strong) {
                        CHECK(terms == 1 && col == 1 && fabs(value - 1.0) < 1e-12);
                        CHECK(row == 1 + (rank < 0 ? 0 : rank) + g * ranks);
                        CHECK(label == (i == 1 ? row : 3) * radix + 4);
                    }
                }
            }
        }
    }
    free(left);
    free(right);
    uint64_t bytes = consumed;
    CHECK(field(8) == bytes);
    tag("TRN-DONE");
}

int main(int argc, char **argv) {
    if (argc != 5 && argc != 6) return EXIT_FAILURE;
    input = fopen(argv[1], "rb");
    if (!input) return EXIT_FAILURE;
    if (argc == 6) CHECK(strcmp(argv[5], "strong") == 0);
    transition(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), argc == 6);
    CHECK(fgetc(input) == EOF && feof(input) && !ferror(input));
    return fclose(input) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
