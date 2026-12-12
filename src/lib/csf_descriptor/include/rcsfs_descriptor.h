#ifndef RCSFS_DESCRIPTOR_H
#define RCSFS_DESCRIPTOR_H
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Status calls return 0 on success and 1 on error, including a caught Rust unwind.
 * Pass NULL or zero capacity to omit the diagnostic. Otherwise error_buffer has
 * error_buffer_capacity writable bytes and receives a NUL-terminated UTF-8 message
 * on failure or an empty string on success. Truncation keeps whole UTF-8 characters.
 *
 * Caller buffers remain caller-owned and are borrowed only for the call. Supply
 * valid, aligned storage for each stated size, and keep input and output regions
 * disjoint. Only use data outputs after success. Paths are NUL-terminated UTF-8.
 * Serialize calls that use the same live handle. Separate handles are independent. */
/* ABI revision and accepted on-disk format version, respectively. Both return 3. */
int32_t rcsfs_descriptor_abi_version(void);
int32_t rcsfs_descriptor_format_version(void);
/* Verify adjacent LBL layers. The input ID is 64 bytes. Select a block before
 * further reads. Both output maps use 1-based indices, with zero for new blocks. */
int32_t rcsfs_descriptor_lbl_reuse(void *handle, const char *source_id,
    const int64_t *source_sizes, size_t source_block_count, int32_t *blocks, size_t block_count,
    int32_t *orbitals, size_t orbital_count, char *error_buffer, size_t error_buffer_capacity);
/* Read orbital metadata from TOML alone. orbital_pairs has two int32_t entries
 * (n, kappa) per orbital in core-then-peel order. orbital_capacity counts pairs.
 * radial_header_info has three int32_t entries: orbitals, core orbitals, electrons. */
int32_t rcsfs_descriptor_read_radial_header(
    const char *header_path,
    int32_t *orbital_pairs,
    size_t orbital_capacity,
    int32_t *radial_header_info,
    char *error_buffer,
    size_t error_buffer_capacity);
/* Initialize *output_handle to NULL. Success stores a Rust-owned handle that
 * must be returned to close. Failure leaves the slot unchanged, including when
 * it contains a live handle. Close the existing handle before reopening. */
int32_t rcsfs_descriptor_open(
    const char *descriptor_path,
    const char *header_path,
    void **output_handle,
    char *error_buffer,
    size_t error_buffer_capacity);
/* Check high-j occupations before starting a whole-basis spin-angular calculation. */
int32_t rcsfs_descriptor_check_spin_angular(void *handle, char *error_buffer, size_t error_buffer_capacity);
/* descriptor_info has five int64_t entries: core orbitals, peel orbitals,
 * blocks, rows, and electrons including the closed core. */
int32_t rcsfs_descriptor_info(
    void *handle,
    int64_t *descriptor_info,
    char *error_buffer,
    size_t error_buffer_capacity);
/* Orbital records are int32_t (n, kappa) pairs in core-then-peel order.
 * Each indexed block has one int64_t length and an int32_t (2J, parity) pair.
 * orbital_capacity and block_capacity count records in their respective arrays. */
int32_t rcsfs_descriptor_tables(
    void *handle,
    int32_t *orbital_pairs,
    size_t orbital_capacity,
    int64_t *block_lengths,
    int32_t *block_symmetry_pairs,
    size_t block_capacity,
    char *error_buffer,
    size_t error_buffer_capacity);
/* One int64_t leading zero-order row count per block, in indexed order.
 * Returns an error if the TOML header has no zero-order partition. */
int32_t rcsfs_descriptor_zero_order_counts(
    void *handle,
    int64_t *zero_order_counts,
    size_t block_capacity,
    char *error_buffer,
    size_t error_buffer_capacity);
/* Seek to a zero-based block and limit subsequent reads to it. On success,
 * selection discards buffered rows. A block may be selected again. */
int32_t rcsfs_descriptor_select_block(void *handle, size_t block, char *error_buffer, size_t error_buffer_capacity);
/* Read exactly row_count rows. output_capacity counts bytes. With zero-based
 * indices, a value is stored at channel + row * (4 * peel_orbitals + 2).
 * A fresh handle reads sequentially from row zero. A read past the selected
 * block or file end returns an error. A failed read can advance the cursor and
 * partially fill descriptor_rows. Discard the output on error. */
int32_t rcsfs_descriptor_read(
    void *handle,
    int8_t *descriptor_rows,
    size_t output_capacity,
    size_t row_count,
    char *error_buffer,
    size_t error_buffer_capacity);
/* Release a live handle by passing its slot address. Sets the slot to NULL.
 * Passing NULL or the address of a NULL slot is harmless. Discard all aliases. */
void rcsfs_descriptor_close(void **handle);
#ifdef __cplusplus
}
#endif
#endif
