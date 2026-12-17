/* Independent C reader for the version 1 CSF--ANG storage layout. */
#define _POSIX_C_SOURCE 200809L
#define _FILE_OFFSET_BITS 64

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

#define HEADER_BYTES 160
#define BLOCK_ENTRY_BYTES 88
#define FOOTER_BYTES 24
#define MAX_SEGMENT_CAPACITY 65536
#define MAX_LOCAL_POSITION 2147483646LL

static const char expected_magic[8] = {'C', 'S', 'F', '-', '-', 'A', 'N', 'G'};
static const char expected_footer[8] = {'A', 'N', 'G', '-', 'D', 'O', 'N', 'E'};

typedef struct {
    int32_t version, endian_marker, header_size, block_entry_size;
    int32_t segment_capacity, order_kind, rank, rank_count;
    int32_t orbital_radix, max_multipole_rank;
    int64_t generation, block_count, csf_count, orbital_count;
    int64_t electron_count, core_subshell_count;
    uint8_t basis_sha256[32];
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

static int segment_length(int64_t count, int64_t *length) {
    int64_t position_bytes, aligned, coefficient_bytes, total;
    if (count < 0) return 0;
    if (!checked_mul(count, 4, &position_bytes)) return 0;
    if (!align8(position_bytes, &aligned)) return 0;
    if (!checked_mul(count, 8, &coefficient_bytes)) return 0;
    if (!checked_add(aligned, coefficient_bytes, &total)) return 0;
    *length = total;
    return 1;
}

static int sparse_length(const block_t *block, int64_t *length) {
    int64_t entries;
    if (!checked_add(block->local_columns, 1, &entries)) return 0;
    if (!checked_add(entries, block->sparse_positions, &entries)) return 0;
    if (!checked_mul(entries, 4, &entries)) return 0;
    return align8(entries, length);
}

static int directory_length(const header_t *header, const block_t *block, int64_t *length) {
    int64_t channels, terms = 0, group_terms, label_terms, total;
    if (header->max_multipole_rank < 0 || block->group_count < 0) return 0;
    if (!checked_add((int64_t)header->max_multipole_rank, 2, &channels)) return 0;
    if (!checked_add(channels, 1, &terms)) return 0;
    if (!checked_mul(terms, 8, &terms)) return 0;
    if (!checked_add(block->group_count, 1, &group_terms)) return 0;
    if (!checked_mul(group_terms, 8, &group_terms)) return 0;
    if (!checked_mul(block->group_count, 4, &label_terms)) return 0;
    if (!checked_add(terms, group_terms, &total)) return 0;
    if (!checked_add(total, label_terms, &total)) return 0;
    return align8(total, length);
}

static int data_length(const header_t *header, const block_t *block, int64_t *length) {
    int64_t capacity = header->segment_capacity;
    int64_t full, remainder, full_length, remainder_length, total;
    if (block->contribution_count < 0) return 0;
    if (capacity < 1 || capacity > MAX_SEGMENT_CAPACITY) return 0;
    if (block->contribution_count == 0) {
        *length = 0;
        return 1;
    }
    full = block->contribution_count / capacity;
    remainder = block->contribution_count % capacity;
    if (!segment_length(capacity, &full_length)) return 0;
    if (!checked_mul(full, full_length, &total)) return 0;
    if (remainder > 0) {
        if (!segment_length(remainder, &remainder_length)) return 0;
        if (!checked_add(total, remainder_length, &total)) return 0;
    }
    *length = total;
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
    memcpy(header->basis_sha256, bytes + 96, 32);
    header->version = rd_i32(bytes + 8);
    header->endian_marker = rd_i32(bytes + 12);
    header->header_size = rd_i32(bytes + 16);
    header->block_entry_size = rd_i32(bytes + 20);
    header->segment_capacity = rd_i32(bytes + 24);
    header->order_kind = rd_i32(bytes + 28);
    header->rank = rd_i32(bytes + 32);
    header->rank_count = rd_i32(bytes + 36);
    header->orbital_radix = rd_i32(bytes + 40);
    header->max_multipole_rank = rd_i32(bytes + 44);
    header->generation = rd_i64(bytes + 48);
    header->block_count = rd_i64(bytes + 56);
    header->csf_count = rd_i64(bytes + 64);
    header->orbital_count = rd_i64(bytes + 72);
    header->electron_count = rd_i64(bytes + 80);
    header->core_subshell_count = rd_i64(bytes + 88);
    header->block_table_start = rd_i64(bytes + 128);
    header->footer_start = rd_i64(bytes + 136);
    header->cutoff = rd_f64(bytes + 144);
    header->interaction_flags = rd_i32(bytes + 152);
    header->angular_convention = rd_i32(bytes + 156);
    return 1;
}

static int validate_header(const header_t *header, const uint8_t *bytes) {
    if (memcmp(bytes, expected_magic, 8) != 0) return fail("invalid magic");
    if (header->version != 1) return fail("unsupported version");
    if (header->endian_marker != 0x01020304) return fail("invalid endian marker");
    if (header->header_size != HEADER_BYTES || header->block_entry_size != BLOCK_ENTRY_BYTES)
        return fail("invalid header or entry size");
    if (header->block_table_start != HEADER_BYTES) return fail("invalid block table start");
    if (header->segment_capacity < 1 || header->segment_capacity > MAX_SEGMENT_CAPACITY)
        return fail("invalid segment capacity");
    if (header->order_kind != 0 && header->order_kind != 1) return fail("invalid order kind");
    if (header->rank_count < 1 || header->rank < 0 || header->rank >= header->rank_count)
        return fail("invalid rank metadata");
    if (header->orbital_radix < 2 || header->orbital_count < 1 ||
        header->orbital_count >= header->orbital_radix)
        return fail("invalid orbital metadata");
    if (header->max_multipole_rank < 0) return fail("invalid multipole rank");
    if (header->max_multipole_rank != 0 && (header->max_multipole_rank % 2) == 0)
        return fail("multipole rank must be odd");
    if (header->generation < 0 || header->block_count < 1 || header->csf_count < 1 ||
        header->electron_count < 0 || header->core_subshell_count < 0)
        return fail("invalid header counts");
    if (header->core_subshell_count > header->electron_count / 2)
        return fail("core electrons exceed electron count");
    if (header->interaction_flags < 0 || header->interaction_flags > 2)
        return fail("invalid interaction flags");
    if (header->angular_convention != 1) return fail("invalid angular convention");
    if (!isfinite(header->cutoff) || header->cutoff < 0.0) return fail("invalid cutoff");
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

static uint64_t fnv_update(uint64_t hash, const uint8_t *data, size_t length) {
    for (size_t index = 0; index < length; ++index) {
        hash ^= data[index];
        hash *= UINT64_C(1099511628211);
    }
    return hash;
}

static void print_i32_array(const char *name, int64_t block_index, const int32_t *values, int64_t count) {
    printf("%s %" PRId64 " %" PRId64, name, block_index, count);
    for (int64_t index = 0; index < count; ++index)
        printf(" %" PRId32, values[index]);
    printf("\n");
}

static void print_i64_array(const char *name, int64_t block_index, const int64_t *values, int64_t count) {
    printf("%s %" PRId64 " %" PRId64, name, block_index, count);
    for (int64_t index = 0; index < count; ++index)
        printf(" %" PRId64, values[index]);
    printf("\n");
}

static void print_coefficients(const double *values, int64_t count, int64_t block_index) {
    printf("COEFFICIENTS %" PRId64 " %" PRId64, block_index, count);
    for (int64_t index = 0; index < count; ++index) {
        uint64_t bits;
        memcpy(&bits, &values[index], sizeof(bits));
        printf(" %016" PRIx64, bits);
    }
    printf("\n");
}

static int parse_block(FILE *file, const header_t *header, int64_t block_index,
                       const block_t *block, int brief) {
    const char *layout_only = (header->max_multipole_rank == 0) ? "yes" : "no";
    int64_t channels = (int64_t)header->max_multipole_rank + 2;
    int64_t sparse_region_length, directory_region_length;
    int64_t logical_sparse, logical_directory;
    uint8_t *buffer = NULL;
    int32_t *column_ends = NULL, *row_indices = NULL, *labels = NULL, *positions = NULL;
    int64_t *channel_offsets = NULL, *group_offsets = NULL;
    double *coefficients = NULL;
    uint64_t position_hash = UINT64_C(14695981039346656037);
    uint64_t coefficient_hash = UINT64_C(14695981039346656037);
    int result = 0;

    if (!sparse_length(block, &sparse_region_length)) return fail("sparse length overflow");
    if (!directory_length(header, block, &directory_region_length))
        return fail("directory length overflow");

    printf("BLOCK %" PRId64 " %" PRId32 " %" PRId32 " %" PRId64 " %" PRId64
           " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64
           " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",
           block_index, block->two_j, block->parity, block->csf_count, block->cutoff,
           block->local_columns, block->sparse_positions, block->group_count,
           block->contribution_count, block->sparse_offset, block->directory_offset,
           block->data_offset, block->block_end);

    if (!checked_add(block->local_columns, 1, &logical_sparse)) goto done;
    if (!checked_add(logical_sparse, block->sparse_positions, &logical_sparse)) goto done;
    if (!checked_mul(logical_sparse, 4, &logical_sparse)) goto done;
    buffer = malloc((size_t)sparse_region_length);
    if (!buffer) return fail("allocation failed");
    if (!read_at(file, block->sparse_offset, buffer, (size_t)sparse_region_length))
        return fail("sparse region short read");
    for (int64_t index = logical_sparse; index < sparse_region_length; ++index)
        if (buffer[index] != 0) return fail("nonzero sparse padding");
    if (block->local_columns > INT32_MAX - 1 || block->sparse_positions > INT32_MAX)
        return fail("sparse array index exceeds C probe capacity");
    column_ends = malloc((size_t)(block->local_columns + 1) * sizeof(*column_ends));
    row_indices = malloc((block->sparse_positions > 0 ? (size_t)block->sparse_positions : 1) *
                         sizeof(*row_indices));
    if (!column_ends || !row_indices) return fail("allocation failed");
    for (int64_t index = 0; index <= block->local_columns; ++index)
        column_ends[index] = rd_i32(buffer + 4 * index);
    for (int64_t index = 0; index < block->sparse_positions; ++index)
        row_indices[index] = rd_i32(buffer + 4 * (block->local_columns + 1 + index));
    free(buffer);
    buffer = NULL;
    if (column_ends[0] != 0) return fail("column_ends must begin with zero");
    if ((int64_t)column_ends[block->local_columns] != block->sparse_positions)
        return fail("column_ends must end at sparse_positions");
    int64_t previous_end = 0;
    for (int64_t column_index = 1; column_index <= block->local_columns; ++column_index) {
        int64_t end = column_ends[column_index];
        int64_t global_column = (int64_t)header->rank + 1 +
            (column_index - 1) * (int64_t)header->rank_count;
        if (end <= previous_end || end > block->sparse_positions)
            return fail("column_ends not strictly increasing");
        int64_t previous_row = 0;
        for (int64_t position = previous_end + 1; position <= end; ++position) {
            int64_t row = row_indices[position - 1];
            if (position > previous_end + 1 && row <= previous_row)
                return fail("row indices not strictly increasing");
            if (row < 1 || row > global_column) return fail("row index outside column");
            previous_row = row;
        }
        if (previous_row != global_column) return fail("column does not end with diagonal row");
        previous_end = end;
    }

    if (!checked_add(channels, 1, &logical_directory)) goto done;
    if (!checked_mul(logical_directory, 8, &logical_directory)) goto done;
    {
        int64_t group_terms, label_terms, total;
        if (!checked_add(block->group_count, 1, &group_terms)) goto done;
        if (!checked_mul(group_terms, 8, &group_terms)) goto done;
        if (!checked_mul(block->group_count, 4, &label_terms)) goto done;
        if (!checked_add(logical_directory, group_terms, &total)) goto done;
        if (!checked_add(total, label_terms, &logical_directory)) goto done;
    }
    if (block->group_count > INT64_MAX / 8 ||
        block->contribution_count > INT64_MAX / 8)
        return fail("directory index capacity exceeded");
    buffer = malloc((size_t)directory_region_length);
    if (!buffer) return fail("allocation failed");
    if (!read_at(file, block->directory_offset, buffer, (size_t)directory_region_length))
        return fail("directory region short read");
    for (int64_t index = logical_directory; index < directory_region_length; ++index)
        if (buffer[index] != 0) return fail("nonzero directory padding");
    if (channels > INT32_MAX - 1 || block->group_count > INT32_MAX - 1)
        return fail("directory index exceeds C probe capacity");
    channel_offsets = malloc((size_t)(channels + 1) * sizeof(*channel_offsets));
    group_offsets = malloc((size_t)(block->group_count + 1) * sizeof(*group_offsets));
    labels = malloc((block->group_count > 0 ? (size_t)block->group_count : 1) * sizeof(*labels));
    if (!channel_offsets || !group_offsets || !labels) return fail("allocation failed");
    for (int64_t index = 0; index <= channels; ++index)
        channel_offsets[index] = rd_i64(buffer + 8 * index);
    for (int64_t index = 0; index <= block->group_count; ++index)
        group_offsets[index] = rd_i64(buffer + 8 * (channels + 1 + index));
    for (int64_t index = 0; index < block->group_count; ++index)
        labels[index] = rd_i32(buffer + 8 * (channels + block->group_count + 2) + 4 * index);
    free(buffer);
    buffer = NULL;
    if (channel_offsets[0] != 0) return fail("channel_offsets must begin with zero");
    if (channel_offsets[channels] != block->group_count)
        return fail("channel_offsets must end at group_count");
    for (int64_t channel = 0; channel < channels; ++channel)
        if (channel_offsets[channel + 1] < channel_offsets[channel])
            return fail("channel_offsets must be nondecreasing");
    if (group_offsets[0] != 0) return fail("group_offsets must begin with zero");
    if (group_offsets[block->group_count] != block->contribution_count)
        return fail("group_offsets must end at contribution_count");
    for (int64_t group = 0; group < block->group_count; ++group) {
        if (group_offsets[group + 1] <= group_offsets[group])
            return fail("every group must be nonempty");
        if (labels[group] <= 0) return fail("integral label must be positive");
    }
    for (int64_t channel = 0; channel < channels; ++channel) {
        for (int64_t group = channel_offsets[channel]; group < channel_offsets[channel + 1]; ++group) {
            if (group > channel_offsets[channel] && labels[group] <= labels[group - 1])
                return fail("labels not strictly ascending within channel");
            if (strcmp(layout_only, "no") == 0) {
                if (channel == 0) {
                    if (!validate_t_label(header, labels[group])) return 0;
                } else {
                    if (!validate_v_label(header, channel - 1, labels[group])) return 0;
                }
            }
        }
    }

    if (block->contribution_count > INT32_MAX)
        return fail("contribution count exceeds C probe capacity");
    positions = malloc((block->contribution_count > 0 ? (size_t)block->contribution_count : 1) *
                       sizeof(*positions));
    coefficients = malloc((block->contribution_count > 0 ? (size_t)block->contribution_count : 1) *
                          sizeof(*coefficients));
    if (!positions || !coefficients) return fail("allocation failed");
    if (block->contribution_count > 0) {
        int64_t capacity = header->segment_capacity;
        int64_t segment_count = block->contribution_count / capacity +
            ((block->contribution_count % capacity) != 0 ? 1 : 0);
        int64_t full_length, segment_start;
        if (!segment_length(capacity, &full_length)) return fail("segment length overflow");
        for (int64_t segment = 0; segment < segment_count; ++segment) {
            int64_t first_zero_based = segment * capacity;
            int64_t count = block->contribution_count - first_zero_based;
            int64_t payload_length;
            if (count > capacity) count = capacity;
            if (!segment_length(count, &payload_length)) return fail("segment length overflow");
            if (!checked_mul(segment, full_length, &segment_start)) return fail("segment offset overflow");
            if (!checked_add(block->data_offset, segment_start, &segment_start))
                return fail("segment offset overflow");
            uint8_t *payload = malloc((size_t)payload_length);
            if (!payload) return fail("allocation failed");
            if (!read_at(file, segment_start, payload, (size_t)payload_length)) {
                free(payload);
                return fail("segment short read");
            }
            int64_t position_bytes = 4 * count;
            int64_t aligned;
            if (!align8(position_bytes, &aligned)) { free(payload); return fail("align overflow"); }
            for (int64_t index = position_bytes; index < aligned; ++index)
                if (payload[index] != 0) { free(payload); return fail("nonzero segment padding"); }
            for (int64_t index = 0; index < count; ++index) {
                int64_t destination = first_zero_based + index;
                positions[destination] = rd_i32(payload + 4 * index);
                coefficients[destination] = rd_f64(payload + aligned + 8 * index);
                if (positions[destination] < 1 ||
                    (int64_t)positions[destination] > block->sparse_positions) {
                    free(payload);
                    return fail("position outside sparse structure");
                }
                if (!isfinite(coefficients[destination])) {
                    free(payload);
                    return fail("nonfinite coefficient");
                }
                uint8_t position_bytes_le[4];
                uint32_t position_value = (uint32_t)positions[destination];
                position_bytes_le[0] = (uint8_t)(position_value & 0xFF);
                position_bytes_le[1] = (uint8_t)((position_value >> 8) & 0xFF);
                position_bytes_le[2] = (uint8_t)((position_value >> 16) & 0xFF);
                position_bytes_le[3] = (uint8_t)((position_value >> 24) & 0xFF);
                position_hash = fnv_update(position_hash, position_bytes_le, 4);
                coefficient_hash = fnv_update(coefficient_hash,
                    payload + aligned + 8 * index, 8);
            }
            free(payload);
        }
    }
    if (header->order_kind == 1) {
        for (int64_t group = 0; group < block->group_count; ++group) {
            for (int64_t offset = group_offsets[group] + 1;
                 offset < group_offsets[group + 1]; ++offset) {
                if (positions[offset] < positions[offset - 1])
                    return fail("canonical order decreases within a group");
            }
        }
    }
    if (strcmp(layout_only, "no") == 0) {
        for (int64_t group = channel_offsets[0]; group < channel_offsets[1]; ++group) {
            for (int64_t offset = group_offsets[group];
                 offset < group_offsets[group + 1]; ++offset) {
                if (is_diagonal_position(column_ends, block->local_columns, positions[offset]))
                    return fail("T contribution on diagonal position");
            }
        }
    }

    if (brief) {
        printf("SUMMARY %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64
               " %016" PRIx64 " %016" PRIx64 "\n",
               block_index, block->local_columns, block->sparse_positions,
               block->group_count, block->contribution_count,
               position_hash, coefficient_hash);
    } else {
        print_i32_array("ENDS", block_index, column_ends, block->local_columns + 1);
        print_i32_array("ROWS", block_index, row_indices, block->sparse_positions);
        print_i64_array("CHANNELS", block_index, channel_offsets, channels + 1);
        print_i64_array("GROUPS", block_index, group_offsets, block->group_count + 1);
        print_i32_array("LABELS", block_index, labels, block->group_count);
        print_i32_array("POSITIONS", block_index, positions, block->contribution_count);
        print_coefficients(coefficients, block->contribution_count, block_index);
    }
    result = 1;

done:
    free(buffer);
    free(column_ends);
    free(row_indices);
    free(channel_offsets);
    free(group_offsets);
    free(labels);
    free(positions);
    free(coefficients);
    return result;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s FILE [--brief]\n", argv[0]);
        return 2;
    }
    int brief = (argc > 2 && strcmp(argv[2], "--brief") == 0);
    FILE *file = fopen(argv[1], "rb");
    if (!file) return fail("cannot open input file") ? 1 : 1;
    if (fseeko(file, 0, SEEK_END) != 0) { fclose(file); return fail("seek failed") ? 1 : 1; }
    off_t size = ftello(file);
    if (size < HEADER_BYTES) { fclose(file); return fail("file too small") ? 1 : 1; }
    int64_t file_size = (int64_t)size;

    uint8_t header_bytes[HEADER_BYTES];
    if (!read_at(file, 0, header_bytes, HEADER_BYTES)) {
        fclose(file);
        return fail("cannot read header") ? 1 : 1;
    }
    header_t header;
    decode_header(header_bytes, &header);
    if (!validate_header(&header, header_bytes)) { fclose(file); return 1; }

    if (file_size < HEADER_BYTES + FOOTER_BYTES) {
        fclose(file);
        return fail("file too small") ? 1 : 1;
    }
    int64_t expected_footer_start = file_size - FOOTER_BYTES;
    if (header.footer_start != expected_footer_start) {
        fclose(file);
        return fail("footer offset does not match file size") ? 1 : 1;
    }
    int64_t table_length;
    if (!checked_mul(header.block_count, BLOCK_ENTRY_BYTES, &table_length) ||
        table_length > file_size - HEADER_BYTES - FOOTER_BYTES) {
        fclose(file);
        return fail("block table exceeds file bounds") ? 1 : 1;
    }
    uint8_t *table = malloc((size_t)table_length);
    uint8_t footer_bytes[FOOTER_BYTES];
    if (!table || !read_at(file, HEADER_BYTES, table, (size_t)table_length) ||
        !read_at(file, header.footer_start, footer_bytes, FOOTER_BYTES)) {
        free(table);
        fclose(file);
        return fail("cannot read table or footer") ? 1 : 1;
    }
    if (memcmp(footer_bytes + 16, expected_footer, 8) != 0) {
        free(table);
        fclose(file);
        return fail("invalid footer magic") ? 1 : 1;
    }
    if (rd_i64(footer_bytes) != file_size || rd_i64(footer_bytes + 8) != header.generation) {
        free(table);
        fclose(file);
        return fail("footer length or generation mismatch") ? 1 : 1;
    }
    block_t *blocks = calloc((size_t)header.block_count, sizeof(*blocks));
    if (!blocks) {
        free(table);
        fclose(file);
        return fail("allocation failed") ? 1 : 1;
    }
    int64_t expected_offset = HEADER_BYTES + table_length;
    int64_t csf_sum = 0;
    int ok = 1;
    for (int64_t index = 0; index < header.block_count && ok; ++index) {
        const uint8_t *entry = table + index * BLOCK_ENTRY_BYTES;
        block_t *block = &blocks[index];
        int64_t sparse_len, directory_len, data_len;
        block->two_j = rd_i32(entry);
        block->parity = rd_i32(entry + 4);
        block->csf_count = rd_i64(entry + 8);
        block->cutoff = rd_i64(entry + 16);
        block->local_columns = rd_i64(entry + 24);
        block->sparse_positions = rd_i64(entry + 32);
        block->group_count = rd_i64(entry + 40);
        block->contribution_count = rd_i64(entry + 48);
        block->sparse_offset = rd_i64(entry + 56);
        block->directory_offset = rd_i64(entry + 64);
        block->data_offset = rd_i64(entry + 72);
        block->block_end = rd_i64(entry + 80);
        if (!validate_block_metadata(&header, block) ||
            !sparse_length(block, &sparse_len) ||
            !directory_length(&header, block, &directory_len) ||
            !data_length(&header, block, &data_len)) {
            ok = 0;
            break;
        }
        int64_t expected_directory, expected_data, expected_end;
        if (block->sparse_offset != expected_offset ||
            !checked_add(block->sparse_offset, sparse_len, &expected_directory) ||
            block->directory_offset != expected_directory ||
            !checked_add(block->directory_offset, directory_len, &expected_data) ||
            block->data_offset != expected_data ||
            !checked_add(block->data_offset, data_len, &expected_end) ||
            block->block_end != expected_end || block->block_end > header.footer_start ||
            !checked_add(csf_sum, block->csf_count, &csf_sum)) {
            ok = fail("block offsets or CSF sum invalid") ? 0 : 0;
            break;
        }
        expected_offset = block->block_end;
    }
    if (ok && (expected_offset != header.footer_start || csf_sum != header.csf_count))
        ok = fail("block end or CSF total differs from header") ? 0 : 0;
    if (ok) {
        printf("HEADER %" PRId32 " %" PRId32 " %" PRId32 " %" PRId32 " %" PRId32 " %" PRId32
               " %" PRId32 " %" PRId32 " %" PRId32 " %" PRId32 " %" PRId64 " %" PRId64
               " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %02x",
               header.version, header.endian_marker, header.header_size, header.block_entry_size,
               header.segment_capacity, header.order_kind, header.rank, header.rank_count,
               header.orbital_radix, header.max_multipole_rank, header.generation,
               header.block_count, header.csf_count, header.orbital_count, header.electron_count,
               header.core_subshell_count, header.basis_sha256[0]);
        for (int index = 1; index < 32; ++index) printf("%02x", header.basis_sha256[index]);
        uint64_t cutoff_bits;
        memcpy(&cutoff_bits, &header.cutoff, sizeof(cutoff_bits));
        printf(" %" PRId64 " %" PRId64 " %016" PRIx64 " %" PRId32 " %" PRId32 "\n",
               header.block_table_start, header.footer_start, cutoff_bits,
               header.interaction_flags, header.angular_convention);
        for (int64_t index = 0; index < header.block_count && ok; ++index)
            ok = parse_block(file, &header, index + 1, &blocks[index], brief);
    }
    free(blocks);
    free(table);
    fclose(file);
    return ok ? 0 : 1;
}
