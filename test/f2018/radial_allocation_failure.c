/* Only the test executable wraps malloc. Fail one exact payload, never MPI's shared libraries. */
#include <stddef.h>

static size_t fail_size;
void *__real_malloc(size_t bytes);

void fail_radial_allocation(size_t bytes) {
    fail_size = bytes;
}

void *__wrap_malloc(size_t bytes) {
    if (fail_size && bytes == fail_size) {
        fail_size = 0;
        return NULL;
    }
    return __real_malloc(bytes);
}
