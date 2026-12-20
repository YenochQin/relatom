/* Independent reader for the BIO-TRAN fixtures. No Fortran runtime or struct padding. */
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void require(int ok, const char *what) {
    if (!ok) {
        fprintf(stderr, "Invalid BIO-TRAN %s\n", what);
        exit(EXIT_FAILURE);
    }
}

static void field(FILE *file, void *value, size_t bytes) {
    require(fread(value, 1, bytes, file) == bytes, "field length");
}

static int32_t integer(FILE *file) {
    int32_t value;
    field(file, &value, sizeof value);
    return value;
}

int main(int argc, char **argv) {
    require(argc == 2, "path");
    FILE *file = fopen(argv[1], "rb");
    require(file != NULL, "open");
    char magic[8], basis[64];
    field(file, magic, sizeof magic);
    require(memcmp(magic, "BIO-TRAN", 8) == 0, "magic");
    require(integer(file) == 0x01020304 && sizeof(double) == 8, "encoding");
    int side = integer(file);
    require(side == 1 || side == 2, "side");
    for (int i = 0; i < 2; ++i) {
        int order = integer(file);
        require(order == 0 || order == 1, "order");
    }
    int radix = integer(file), csfs = integer(file), orbitals = integer(file);
    int ranks = integer(file), rank = integer(file), blocks = integer(file);
    int groups = integer(file), selected = integer(file);
    require(radix > orbitals && orbitals > 0 && ranks > rank && rank >= 0, "layout");
    require(blocks > 0 && groups > 0 && selected >= -1, "dimensions");
    field(file, basis, sizeof basis);
    for (int i = 0; i < 64; ++i)
        require(strchr("0123456789abcdef", basis[i]) && basis[i], "basis digest");
    for (int i = 0; i < groups; ++i) require(integer(file) != 0, "kappa");
    for (int i = 0; i < selected; ++i) require(integer(file) > 0, "J selection");
    char layout[4];
    field(file,layout,4);
    require(memcmp(layout,"COLS",4)==0,"column layout");
    int64_t total = 0, contributions = 0;
    for (int b = 0; b < blocks; ++b) {
        int rows = integer(file);
        require(rows > 0, "block length");
        total += rows;
        for (int g = 0; g < groups; ++g) {
            int pairs = integer(file), count = integer(file), last = 0, end = 0;
            require(pairs >= 0 && count >= pairs, "group counts");
            for (int i = 0; i < pairs; ++i) {
                int label = integer(file);
                int p = label / radix, q = label % radix;
                require(label > last && p > 0 && q > 0 && p <= orbitals && q <= orbitals && p != q, "pair");
                last = label;
            }
            require(integer(file)==0,"first offset");
            for (int i=0; i<pairs; ++i) {
                int offset = integer(file);
                require(offset > end && offset <= count, "offset");
                end = offset;
            }
            require(end == count, "last offset");
            int32_t *bras = count ? malloc((size_t)count*sizeof *bras) : NULL;
            require(!count || bras != NULL, "row allocation");
            for (int i=0; i<count; ++i) bras[i]=integer(file);
            for (int i=0; i<count; ++i) {
                int bra=bras[i], ket=integer(file);
                require(bra > 0 && bra <= rows && ket > 0 && ket <= rows && bra != ket, "CSF pair");
            }
            free(bras);
            for (int i = 0; i < count; ++i) {
                double weight;
                field(file, &weight, sizeof weight);
                require(isfinite(weight) && weight != 0, "weight");
            }
            contributions += count;
        }
    }
    int64_t footer[3];
    field(file, footer, sizeof footer);
    require(total == csfs && (ranks == 1 || footer[0] || footer[1]), "identity");
    require(footer[2] == ftell(file) && fgetc(file) == EOF && !ferror(file), "completion");
    fclose(file);
    printf("%d %d %d %d %d %" PRId64 "\n", side, ranks, rank, blocks, selected, contributions);
    return 0;
}
