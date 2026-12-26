/* Standalone little-endian field decoder, independent of Fortran and alignment. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t word(FILE *file, int width)
{
    uint64_t value = 0;
    for (int i = 0; i < width; ++i) {
        int byte = fgetc(file);
        if (byte == EOF) exit(EXIT_FAILURE);
        value |= (uint64_t)byte << (i * 8);
    }
    return value;
}

int main(void)
{
    FILE *f = fopen("records", "rb");
    char tag[8];
    if (!f || fread(tag, 1, 8, f) != 8 || memcmp(tag, "BIN-TEST", 8)) return 1;
    if (word(f, 8) != 72 + 70000*4 || word(f, 4) != UINT32_MAX ||
        word(f, 4) != 1 || word(f, 4) != 0 || word(f, 4) != 0x0201 ||
        word(f, 8) != UINT64_C(0x3ff8000000000000) ||
        word(f, 8) != 1 || word(f, 8) != UINT64_MAX-1 ||
        word(f, 8) != UINT64_C(0x3fe0000000000000) ||
        word(f, 8) != UINT64_C(0xc010000000000000)) return 2;
    for (unsigned i = 1; i <= 70000; ++i)
        if (word(f, 4) != i) return 3;
    for (int i = 8; i > 0; i -= 2) if (word(f, 4) != (unsigned)i) return 6;
    if (fread(tag, 1, 4, f) != 4 || memcmp(tag, "DONE", 4) ||
        fgetc(f) != EOF || !feof(f) || ferror(f)) return 4;
    return fclose(f) != 0;
}
