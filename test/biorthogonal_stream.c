/* Independent reader for the BIO-COL2 fixtures. No Fortran runtime or struct padding. */
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void require(int ok, const char *what) {
    if (!ok) {
        fprintf(stderr, "Invalid BIO-COL2 %s\n", what);
        exit(EXIT_FAILURE);
    }
}

static void field(FILE *file, void *value, size_t bytes) {
    require(fread(value, 1, bytes, file) == bytes, "field length");
}

static uint64_t word(FILE *file, int width) {
    uint64_t value = 0;
    for (int i = 0; i < width; ++i) {
        int byte = fgetc(file);
        require(byte != EOF, "missing byte");
        value |= (uint64_t)byte << (8*i);
    }
    return value;
}

static int32_t integer(FILE *file) { return (int32_t)word(file, 4); }
static int64_t wide(FILE *file) { return (int64_t)word(file, 8); }

static void align8(FILE *file) {
    if (ftell(file)%8) require(integer(file)==0, "nonzero padding");
    require(ftell(file)%8 == 0, "alignment");
}

int main(int argc, char **argv) {
    require(argc == 2, "path");
    FILE *file = fopen(argv[1], "rb");
    require(file != NULL, "open");
    require(fseek(file, 0, SEEK_END) == 0, "seek");
    long bytes = ftell(file);
    require(bytes >= 148 + 24 && fseek(file, 0, SEEK_SET) == 0, "length");
    char magic[8], basis[64];
    field(file, magic, sizeof magic);
    require(memcmp(magic, "BIO-COL2", 8) == 0, "magic");
    field(file, basis, sizeof basis);
    require(sizeof(double) == 8, "encoding");
    int side = integer(file);
    require(side == 1 || side == 2, "side");
    for (int i = 0; i < 2; ++i) {
        int order = integer(file);
        require(order == 0 || order == 1, "order");
    }
    int radix = integer(file), csfs = integer(file), orbitals = integer(file);
    int ranks = integer(file), rank = integer(file), blocks = integer(file);
    int groups = integer(file), selected = integer(file);
    require(wide(file) == 2 && wide(file) == 15, "angular rules");
    require(wide(file) == 0 && wide(file) == INT64_C(0x3d719799812dea11), "cutoff bits");
    require(radix > orbitals && orbitals > 0 && ranks > rank && rank >= 0, "layout");
    require(blocks > 0 && blocks <= csfs && groups > 0 && groups <= orbitals && selected >= -1, "dimensions");
    require((int64_t)groups + selected <= bytes/4, "selection extent");
    for (int i = 0; i < 64; ++i)
        require(strchr("0123456789abcdef", basis[i]) && basis[i], "basis digest");
    for (int i = 0; i < groups; ++i) require(integer(file) != 0, "kappa");
    for (int i = 0; i < selected; ++i) require(integer(file) > 0, "J selection");
    align8(file);
    uint64_t index_count = (uint64_t)blocks * (groups + 1ull);
    require(index_count <= SIZE_MAX / sizeof(int64_t) && index_count <= (uint64_t)(bytes-24)/8, "index length");
    size_t entries = (size_t)index_count, next = 0;
    int64_t *offsets = calloc(entries,sizeof *offsets);
    require(offsets != NULL, "index allocation");
    int64_t total = 0, contributions = 0;
    for (int b = 0; b < blocks; ++b) {
        offsets[next++] = ftell(file);
        int64_t rows = wide(file);
        require(rows > 0 && rows <= csfs - total, "block length");
        total += rows;
        for (int g = 0; g < groups; ++g) {
            offsets[next++] = ftell(file);
            int64_t pairs = wide(file), count = wide(file), last = 0, end = 0;
            require(pairs >= 0 && pairs <= (int64_t)orbitals*(orbitals-1) && count >= pairs, "group counts");
            require(count <= rows*(rows-1) && count <= bytes/16 && (uint64_t)count <= SIZE_MAX/sizeof(int32_t),
                    "column length");
            for (int64_t i = 0; i < pairs; ++i) {
                int label = integer(file);
                int p = label / radix, q = label % radix;
                require(label > last && p > 0 && q > 0 && p <= orbitals && q <= orbitals && p != q, "pair");
                last = label;
            }
            align8(file);
            require(wide(file)==0,"first offset");
            for (int64_t i=0; i<pairs; ++i) {
                int64_t offset = wide(file);
                require(offset > end && offset <= count, "offset");
                end = offset;
            }
            require(end == count, "last offset");
            int32_t *bras = count ? malloc((size_t)count*sizeof *bras) : NULL;
            require(!count || bras != NULL, "row allocation");
            for (int64_t i=0; i<count; ++i) bras[i]=integer(file);
            for (int64_t i=0; i<count; ++i) {
                int bra=bras[i], ket=integer(file);
                require(bra > 0 && bra <= rows && ket > 0 && ket <= rows && bra != ket, "CSF pair");
            }
            free(bras);
            for (int64_t i = 0; i < count; ++i) {
                double weight;
                uint64_t bits = word(file,8);
                memcpy(&weight,&bits,sizeof bits);
                require(isfinite(weight) && weight != 0, "weight");
            }
            contributions += count;
        }
    }
    for (size_t i=0; i<entries; ++i) require(wide(file)==offsets[i], "offsets");
    free(offsets);
    int64_t footer[3];
    for (int i=0; i<3; ++i) footer[i] = wide(file);
    require(total == csfs && (ranks == 1 || footer[0] || footer[1]), "identity");
    require(footer[2] == ftell(file) && fgetc(file) == EOF && !ferror(file), "completion");
    fclose(file);
    printf("%d %d %d %d %d %" PRId64 "\n", side, ranks, rank, blocks, selected, contributions);
    return 0;
}
