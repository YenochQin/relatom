/* Interpose only in the GNU/Linux probe. Fail one allocation of the requested size. */
#include <stddef.h>

static size_t first, pending;
void fail_allocation(size_t initial, size_t bytes) { first = initial; pending = bytes; }
void *__real_malloc(size_t);
void *__wrap_malloc(size_t bytes) {
    if (first && bytes == first) {
        first = 0;
    } else if (!first && pending && bytes == pending) {
        pending = 0;
        return NULL;
    }
    return __real_malloc(bytes);
}
