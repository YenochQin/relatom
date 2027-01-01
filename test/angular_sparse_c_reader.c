/* Independent C reader for the ANG-CSFS storage layout. */
#define _POSIX_C_SOURCE 200809L
#define _FILE_OFFSET_BITS 64

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

#define HEADER_BYTES 184
#define BLOCK_ENTRY_BYTES 88
#define FOOTER_BYTES 24
#define MAX_SEGMENT_CAPACITY 65536
#define MAX_LOCAL_POSITION 2147483646LL

static const char expected_magic[] = "ANG-CSFS";
static const char expected_footer[8] = {'A', 'N', 'G', '-', 'D', 'O', 'N', 'E'};

typedef struct {
    int32_t header_size, block_entry_size;
    int32_t segment_capacity, order_kind, rank, rank_count;
    int32_t orbital_radix, max_multipole_rank;
    int64_t generation, block_count, csf_count, orbital_count;
    int64_t electron_count, core_subshell_count;
    uint8_t basis_sha256[64];
    int64_t block_table_start, footer_start;
    double cutoff;
    int32_t interaction_flags, angular_convention;
} header_t;

typedef struct {
    int32_t two_j, parity;
    int64_t csf_count, cutoff, local_columns, sparse_positions;
    int64_t group_count, contribution_count;
    int64_t sparse_offset, directory_offset, data_offset, block_end;
} block_t;

static int32_t rd_i32(const uint8_t *p) {
    uint32_t value = (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
                     ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
    return (int32_t)value;
}

static int64_t rd_i64(const uint8_t *p) {
    uint64_t value = 0;
    for (int index = 7; index >= 0; --index)
        value = (value << 8) | p[index];
    return (int64_t)value;
}

static double rd_f64(const uint8_t *p) {
    uint64_t bits = (uint64_t)rd_i64(p);
    double value;
    memcpy(&value, &bits, sizeof(value));
    return value;
}

static int checked_add(int64_t a, int64_t b, int64_t *result) {
    if (a < 0 || b < 0 || a > INT64_MAX - b) return 0;
    *result = a + b;
    return 1;
}

static int checked_mul(int64_t a, int64_t b, int64_t *result) {
    if (a < 0 || b < 0) return 0;
    if (a == 0 || b == 0) {
        *result = 0;
        return 1;
    }
    if (a > INT64_MAX / b) return 0;
    *result = a * b;
    return 1;
}

static int align8(int64_t value, int64_t *result) {
    int64_t shifted;
    if (!checked_add(value, 7, &shifted)) return 0;
    *result = shifted & ~(int64_t)7;
    return 1;
}

static int read_at(FILE *file, int64_t offset, void *buffer, size_t length) {
    if (offset < 0 || fseeko(file, (off_t)offset, SEEK_SET) != 0) return 0;
    return fread(buffer, 1, length, file) == length;
}

static int fail(const char *context) {
    fprintf(stderr, "ERROR %s\n", context);
    return 0;
}

static int decode_header(const uint8_t *bytes, header_t *header) {
    memcpy(header->basis_sha256, bytes + 8, 64);
    header->header_size = rd_i32(bytes + 72);
    header->block_entry_size = rd_i32(bytes + 76);
    header->segment_capacity = rd_i32(bytes + 80);
    header->order_kind = rd_i32(bytes + 84);
    header->rank = rd_i32(bytes + 88);
    header->rank_count = rd_i32(bytes + 92);
    header->orbital_radix = rd_i32(bytes + 96);
    header->max_multipole_rank = rd_i32(bytes + 100);
    header->generation = rd_i64(bytes + 104);
    header->block_count = rd_i64(bytes + 112);
    header->csf_count = rd_i64(bytes + 120);
    header->orbital_count = rd_i64(bytes + 128);
    header->electron_count = rd_i64(bytes + 136);
    header->core_subshell_count = rd_i64(bytes + 144);
    header->block_table_start = rd_i64(bytes + 152);
    header->footer_start = rd_i64(bytes + 160);
    header->cutoff = rd_f64(bytes + 168);
    header->interaction_flags = rd_i32(bytes + 176);
    header->angular_convention = rd_i32(bytes + 180);
    return 1;
}

static int validate_header(const header_t *header, const uint8_t *bytes) {
    if (memcmp(bytes, expected_magic, 8) != 0) return fail("invalid magic");
    for (int i = 0; i < 64; ++i)
        if (!header->basis_sha256[i] || !strchr("0123456789abcdef",header->basis_sha256[i]))
            return fail("invalid basis digest");
    if (header->header_size != HEADER_BYTES || header->block_entry_size != BLOCK_ENTRY_BYTES)
        return fail("invalid header or entry size");
    if (header->block_table_start != HEADER_BYTES) return fail("invalid block table start");
    if (header->segment_capacity < 1 || header->segment_capacity > MAX_SEGMENT_CAPACITY)
        return fail("invalid segment capacity");
    if (header->order_kind < 101 || header->order_kind > 123) return fail("invalid order kind");
    if (header->rank_count < 1 || header->rank < 0 || header->rank >= header->rank_count)
        return fail("invalid rank metadata");
    if (header->orbital_radix < 2 || header->orbital_count < 1 ||
        header->orbital_count >= header->orbital_radix)
        return fail("invalid orbital metadata");
    if (header->max_multipole_rank < 1 || header->max_multipole_rank > 67) return fail("invalid multipole rank");
    if ((header->max_multipole_rank % 2) == 0)
        return fail("multipole rank must be odd");
    if (header->generation < 0 || header->block_count < 1 || header->csf_count < 1 ||
        header->electron_count < 0 || header->core_subshell_count < 0)
        return fail("invalid header counts");
    if (header->core_subshell_count > header->electron_count / 2)
        return fail("core electrons exceed electron count");
    if (header->interaction_flags < 0 || header->interaction_flags > 2)
        return fail("invalid interaction flags");
    if (header->angular_convention != 2) return fail("invalid angular convention");
    if (!isfinite(header->cutoff) || header->cutoff != 1e-12) return fail("invalid cutoff");
    if (header->footer_start < 0) return fail("invalid footer offset");
    return 1;
}

static int validate_block_metadata(const header_t *header, const block_t *block) {
    int64_t expected_columns;
    if (block->two_j < 0 || (block->two_j % 2) != header->electron_count % 2 ||
        (block->parity != 1 && block->parity != -1))
        return fail("invalid block two_j or parity");
    if (block->csf_count <= 0 || block->cutoff < 0 || block->cutoff > block->csf_count)
        return fail("invalid block CSF count or cutoff");
    if (header->interaction_flags == 0 && block->cutoff != 0)
        return fail("full interaction block cutoff must be zero");
    if ((int64_t)header->rank >= block->csf_count)
        expected_columns = 0;
    else
        expected_columns = 1 + (block->csf_count - 1 - (int64_t)header->rank) / (int64_t)header->rank_count;
    if (block->local_columns != expected_columns)
        return fail("local column count does not match rank partition");
    if (block->local_columns < 0 || block->sparse_positions < 0 ||
        block->group_count < 0 || block->contribution_count < 0)
        return fail("negative block dimension");
    if (block->local_columns == 0) {
        if (block->sparse_positions != 0 || block->group_count != 0 ||
            block->contribution_count != 0)
            return fail("empty rank must have zero local counts");
    } else {
        if (block->sparse_positions < block->local_columns ||
            block->sparse_positions > MAX_LOCAL_POSITION)
            return fail("sparse positions out of range");
    }
    if (block->group_count > block->contribution_count)
        return fail("group count exceeds contribution count");
    if ((block->group_count == 0) != (block->contribution_count == 0))
        return fail("group and contribution counts must both vanish or both be positive");
    return 1;
}

static int validate_t_label(const header_t *header, int32_t label) {
    int64_t radix = header->orbital_radix;
    int64_t value = label;
    int64_t orbital_a, orbital_b;
    if (value <= 0) return fail("nonpositive T label");
    orbital_a = value / radix;
    orbital_b = value % radix;
    if (orbital_a < 1 || orbital_b < 1 || orbital_a >= orbital_b ||
        orbital_b > header->orbital_count || orbital_a * radix + orbital_b != value)
        return fail("invalid T label");
    return 1;
}

static int validate_v_label(const header_t *header, int64_t multipole_rank, int32_t label) {
    int64_t radix = header->orbital_radix;
    int64_t base_squared = radix * radix;
    int64_t value = label;
    int64_t first_pair, second_pair;
    int64_t orbital_a, orbital_b, orbital_c, orbital_d;
    if (value <= 0) return fail("nonpositive V label");
    first_pair = value / base_squared;
    second_pair = value % base_squared;
    if (first_pair < 1 || second_pair < 1 || first_pair > second_pair ||
        first_pair >= base_squared || second_pair >= base_squared)
        return fail("invalid V label");
    orbital_a = first_pair / radix;
    orbital_c = first_pair % radix;
    orbital_b = second_pair / radix;
    orbital_d = second_pair % radix;
    if (orbital_a < 1 || orbital_a > orbital_c || orbital_c > header->orbital_count ||
        orbital_b < 1 || orbital_b > orbital_d || orbital_d > header->orbital_count)
        return fail("V label orbital out of range or unordered");
    if (first_pair * base_squared + second_pair != value)
        return fail("V label does not round trip");
    if (multipole_rank == 0 && orbital_a == orbital_c && orbital_b == orbital_d)
        return fail("direct monopole V(0) must be excluded");
    return 1;
}

static int is_diagonal_position(const int32_t *column_ends, int64_t local_columns, int64_t position) {
    int64_t low = 1, high = local_columns;
    while (low <= high) {
        int64_t middle = low + (high - low) / 2;
        int64_t value = column_ends[middle];
        if (value == position) return 1;
        if (value < position) low = middle + 1;
        else high = middle - 1;
    }
    return 0;
}

/* Independent reader for small regression fixtures. Bound every region by
   the enclosing block before indexing a dictionary, directory or segment. */
typedef struct {
    const uint8_t *data;
    int64_t remaining;
} region_t;

static const uint8_t *take(region_t *region, int64_t bytes) {
    int64_t span;
    if (!align8(bytes, &span) || span > region->remaining) return NULL;
    const uint8_t *data = region->data;
    for (int64_t i = bytes; i < span; ++i)
        if (data[i] != 0) return NULL;
    region->data += span;
    region->remaining -= span;
    return data;
}

static int decode_windows(const header_t *h, const block_t *b, int64_t number,
                          const uint8_t *data, int32_t *ends, int32_t *indices) {
    const int64_t width = INT64_C(1) << (h->order_kind - 100);
    const int64_t channels = h->max_multipole_rank + 2;
    const int64_t groups = b->group_count;
    const uint8_t *dictionary = data + (b->directory_offset - b->sparse_offset);
    const uint8_t *labels = dictionary + 8 * (channels + 1);
    const uint8_t *slots = labels + 4 * groups;
    if (rd_i64(dictionary) != 0 || rd_i64(dictionary + 8 * channels) != groups) return 0;
    for (int64_t c = 0; c < channels; ++c) {
        int64_t first = rd_i64(dictionary + 8 * c);
        int64_t stop = rd_i64(dictionary + 8 * (c + 1));
        if (first < 0 || first > stop || stop > groups) return 0;
        int32_t previous = 0;
        for (int64_t g = first; g < stop; ++g) {
            int32_t slot = rd_i32(slots + 4 * g);
            int32_t label = rd_i32(labels + 4 * g);
            if (slot < 1 || slot > groups || indices[slot] || label <= previous) return 0;
            if (c == 0 ? !validate_t_label(h, label) : !validate_v_label(h, c - 1, label)) return 0;
            indices[slot] = (int32_t)(g + 1);
            previous = label;
        }
    }
    region_t region = {data, b->directory_offset - b->sparse_offset};
    const uint8_t *columns = take(&region, 4 * (b->local_columns + 1));
    if (!columns || region.remaining != b->directory_offset - b->data_offset) return 0;
    for (int64_t i = 0; i <= b->local_columns; ++i) {
        ends[i] = rd_i32(columns + 4 * i);
        if (i && ends[i] <= ends[i - 1]) return 0;
    }
    if (ends[0] || ends[b->local_columns] != b->sparse_positions) return 0;
    int64_t column = 1, previous_row = 0, total = 0, discovered = 0;
    for (int64_t base = 0; base < b->sparse_positions; base += width) {
        const uint8_t *head = take(&region, 16);
        if (!head) return 0;
        int64_t n = rd_i32(head), records = rd_i32(head + 4);
        int64_t local = rd_i32(head + 8), field = rd_i32(head + 12);
        int64_t words = field < 0 ? -field : field;
        int64_t needed = b->sparse_positions - base;
        if (n != (needed < width ? needed : width) || local < 0 || local > records || local > groups ||
            words < local || words > 2 * local || (field < 0 && words != 2 * local) ||
            records > b->contribution_count - total) return 0;
        const uint8_t *rows = take(&region, 4 * n);
        const uint8_t *directory = take(&region, 4 * words);
        if (!rows || !directory) return 0;
        for (int64_t i = 0; i < n; ++i) {
            if (column > b->local_columns) return 0;
            int64_t row = rd_i32(rows + 4 * i);
            int64_t global = h->rank + 1LL + (column - 1) * h->rank_count;
            if (row <= previous_row || row > global ||
                ((row == global) != (base + i + 1 == ends[column]))) return 0;
            previous_row = row;
            if (row == global) { ++column; previous_row = 0; }
        }
        int64_t word = 0, left = 0, group = 0, previous = 0, seen = 0;
        for (int64_t j = 0; j < records; ) {
            int64_t count = records - j;
            if (count > h->segment_capacity) count = h->segment_capacity;
            const uint8_t *positions = take(&region, 3 * count);
            const uint8_t *values = take(&region, 8 * count);
            if (!positions || !values) return 0;
            for (int64_t k = 0; k < count; ++k, ++j) {
                if (!left) {
                    if (word >= words) return 0;
                    uint32_t raw = (uint32_t)rd_i32(directory + 4 * word++);
                    int64_t slot = field < 0 ? raw : raw & 2097151U;
                    if (slot < 1 || slot > groups || slot > discovered + 1 || indices[slot] <= group) return 0;
                    if (slot > discovered) discovered = slot;
                    group = indices[slot];
                    previous = 0;
                    ++seen;
                    left = field < 0 ? 0 : raw >> 21;
                    if (!left) {
                        if (word >= words) return 0;
                        left = rd_i32(directory + 4 * word++);
                        if (field >= 0 && left <= 2047) return 0;
                    }
                    if (left < 1 || left > records - j) return 0;
                }
                const uint8_t *p = positions + 3 * k;
                int64_t position = 1 + p[0] + 256 * p[1] + 65536 * p[2];
                if (position > n || position < previous || !isfinite(rd_f64(values + 8 * k))) return 0;
                if (group <= rd_i64(dictionary + 8) && is_diagonal_position(ends, b->local_columns, base + position))
                    return 0;
                printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",
                       number, group, base + position, rd_i64(values + 8 * k));
                previous = position;
                --left;
            }
        }
        if (word != words || left || seen != local || ((field < 0) != (discovered > 2097151 && local))) return 0;
        total += records;
    }
    return !region.remaining && total == b->contribution_count && discovered == groups && column == b->local_columns + 1;
}

static int parse_block(FILE *file, const header_t *header, int64_t number, const block_t *block) {
    int64_t size = block->block_end - block->sparse_offset;
    if ((uint64_t)size > SIZE_MAX) return fail("block too large");
    uint8_t *data = malloc((size_t)size);
    int32_t *ends = calloc((size_t)block->local_columns + 1, sizeof(*ends));
    int32_t *indices = calloc((size_t)block->group_count + 1, sizeof(*indices));
    int ok = data && ends && indices && read_at(file, block->sparse_offset, data, (size_t)size)
             && decode_windows(header, block, number, data, ends, indices);
    free(indices);
    free(ends);
    free(data);
    return ok || fail("invalid window block");
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s FILE\n", argv[0]);
        return 2;
    }
    FILE *file = fopen(argv[1], "rb");
    if (!file) {
        fail("cannot open input file");
        return 1;
    }
    if (fseeko(file, 0, SEEK_END) != 0) {
        fclose(file);
        fail("seek failed");
        return 1;
    }
    off_t size = ftello(file);
    if (size < HEADER_BYTES) {
        fclose(file);
        fail("file too small");
        return 1;
    }
    int64_t file_size = (int64_t)size;

    uint8_t header_bytes[HEADER_BYTES];
    if (!read_at(file, 0, header_bytes, HEADER_BYTES)) {
        fclose(file);
        fail("cannot read header");
        return 1;
    }
    header_t header;
    decode_header(header_bytes, &header);
    if (!validate_header(&header, header_bytes)) { fclose(file); return 1; }

    if (file_size < HEADER_BYTES + FOOTER_BYTES) {
        fclose(file);
        fail("file too small");
        return 1;
    }
    int64_t expected_footer_start = file_size - FOOTER_BYTES;
    if (header.footer_start != expected_footer_start) {
        fclose(file);
        fail("footer offset does not match file size");
        return 1;
    }
    int64_t table_length;
    if (!checked_mul(header.block_count, BLOCK_ENTRY_BYTES, &table_length) ||
        table_length > file_size - HEADER_BYTES - FOOTER_BYTES) {
        fclose(file);
        fail("block table exceeds file bounds");
        return 1;
    }
    uint8_t *table = malloc((size_t)table_length);
    uint8_t footer_bytes[FOOTER_BYTES];
    if (!table || !read_at(file, HEADER_BYTES, table, (size_t)table_length) ||
        !read_at(file, header.footer_start, footer_bytes, FOOTER_BYTES)) {
        free(table);
        fclose(file);
        fail("cannot read table or footer");
        return 1;
    }
    if (memcmp(footer_bytes + 16, expected_footer, 8) != 0) {
        free(table);
        fclose(file);
        fail("invalid footer magic");
        return 1;
    }
    if (rd_i64(footer_bytes) != file_size || rd_i64(footer_bytes + 8) != header.generation) {
        free(table);
        fclose(file);
        fail("footer length or generation mismatch");
        return 1;
    }
    block_t *blocks = calloc((size_t)header.block_count, sizeof(*blocks));
    if (!blocks) {
        free(table);
        fclose(file);
        fail("allocation failed");
        return 1;
    }
    int64_t expected_offset = HEADER_BYTES + table_length;
    int64_t csf_sum = 0;
    int ok = 1;
    for (int64_t index = 0; index < header.block_count && ok; ++index) {
        const uint8_t *entry = table + index * BLOCK_ENTRY_BYTES;
        block_t *block = &blocks[index];
        int64_t sparse_len, directory_len;
        block->two_j = rd_i32(entry);
        block->parity = rd_i32(entry + 4);
        block->csf_count = rd_i64(entry + 8);
        block->cutoff = rd_i64(entry + 16);
        block->local_columns = rd_i64(entry + 24);
        block->sparse_positions = rd_i64(entry + 32);
        block->group_count = rd_i64(entry + 40);
        block->contribution_count = rd_i64(entry + 48);
        block->sparse_offset = rd_i64(entry + 56);
        block->data_offset = rd_i64(entry + 64);
        block->directory_offset = rd_i64(entry + 72);
        block->block_end = rd_i64(entry + 80);
        if (!validate_block_metadata(&header, block) || block->group_count > INT32_MAX - 1 ||
            !align8(4 * (block->local_columns + 1), &sparse_len)) {
            ok = 0;
            break;
        }
        directory_len = 8 * (block->group_count + header.max_multipole_rank + 3);
        int64_t expected_data, expected_end;
        if (block->sparse_offset != expected_offset ||
            !checked_add(block->sparse_offset, sparse_len, &expected_data) ||
            block->data_offset != expected_data || block->directory_offset < expected_data ||
            !checked_add(block->directory_offset, directory_len, &expected_end) ||
            block->block_end != expected_end || block->block_end > header.footer_start ||
            !checked_add(csf_sum, block->csf_count, &csf_sum)) {
            ok = fail("block offsets or CSF sum invalid");
            break;
        }
        expected_offset = block->block_end;
    }
    if (ok && (expected_offset != header.footer_start || csf_sum != header.csf_count))
        ok = fail("block end or CSF total differs from header");
    if (ok) {
        for (int64_t index = 0; index < header.block_count && ok; ++index)
            ok = parse_block(file, &header, index + 1, &blocks[index]);
    }
    free(blocks);
    free(table);
    fclose(file);
    return ok ? 0 : 1;
}
