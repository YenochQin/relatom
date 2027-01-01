/* Independent little-endian reader of the two cache_io.F90 fixtures. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void check(int ok, const char *field) {
    if (!ok) {
        fprintf(stderr, "Bad isotope stream: %s\n", field);
        exit(EXIT_FAILURE);
    }
}

static uint64_t word(FILE *file, unsigned width) {
    uint64_t result = 0;
    for (unsigned i = 0; i < width; ++i) {
        int byte = fgetc(file);
        check(byte != EOF, "short field");
        result |= (uint64_t)byte << (8 * i);
    }
    return result;
}

static void number(FILE *file, double expected) {
    uint64_t bits;
    _Static_assert(sizeof(double) == sizeof(bits), "requires binary64");
    memcpy(&bits, &expected, sizeof bits);
    check(word(file, 8) == bits, "binary64");
}

static void indices(FILE *file, unsigned a, unsigned b) {
    check(word(file, 4) == a && word(file, 4) == b, "indices");
}

int main(int argc, char **argv) {
    check(argc == 5, "path operator radix mode");
    FILE *file = fopen(argv[1], "rb");
    check(file != NULL, "open");
    unsigned op = (unsigned)atoi(argv[2]);
    int empty = strcmp(argv[4], "empty") == 0;
    char magic[8];
    check(fread(magic, 1, 8, file) == 8, "header");
    check(memcmp(magic, op == 1 ? "ISO-1AN2" : "ISO-2AN2", 8) == 0, "signature");
    for (int i = 0; i < 64; ++i) check(fgetc(file) == 'a', "basis");
    check(word(file, 4) == op, "operator");
    indices(file, 3, 4);
    check(word(file, 4) == (unsigned)atoi(argv[3]), "radix");
    number(file, 1e-10);
    check(word(file, 8) == 2, "angular revision");
    check(word(file, 8) == 15, "angular policy");
    number(file, 0.0);
    number(file, 1e-12);
    uint64_t footer = word(file, 8);
    if (!empty && op == 1) {
        indices(file, 1, 3);
        check(word(file, 8) == 1, "transfer");
        number(file, 0.125);
        indices(file, 4, 2);
        indices(file, 3, 3);
        check(word(file, 8) == 2, "diagonal");
        number(file, 0.5);
        number(file, -0.25);
        indices(file, 1, 3);
        indices(file, 1, 3);
    } else if (!empty) {
        for (int i = 0; i < 2; ++i) {
            indices(file, 1, 2);
            number(file, i == 0 ? 0.125 : -0.25);
            indices(file, 1, 3);
            indices(file, 2, 4);
        }
        indices(file, 3, 3);
        number(file, 0.5);
        indices(file, 4, 2);
        indices(file, 3, 1);
    }
    check(footer == (uint64_t)ftell(file), "footer");
    check(word(file, 8) == (empty ? 0u : 2u), "pairs");
    check(word(file, 8) == (empty ? 0u : 3u), "terms");
    uint64_t length = word(file, 8);
    check(length == (empty ? 160u : op == 1 ? 240u : 256u), "size");
    check(length == (uint64_t)ftell(file) && fgetc(file) == EOF && feof(file), "end");
    return fclose(file) != 0;
}
