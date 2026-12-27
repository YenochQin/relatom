/* Fail one allocation in the probe executable only. */
#include <stddef.h>
#ifdef __APPLE__
#include <malloc/malloc.h>
#endif

static size_t first, pending;
void fail_allocation(size_t initial, size_t bytes) { first = initial; pending = bytes; }
#ifdef __APPLE__
/* ld64 has no --wrap. Forward all other requests to the default zone. */
void *malloc(size_t bytes) {
#else
void *__real_malloc(size_t);
void *__wrap_malloc(size_t bytes) {
#endif
    if (first && bytes == first) {
        first = 0;
    } else if (!first && pending && bytes == pending) {
        pending = 0;
        return NULL;
    }
#ifdef __APPLE__
    return malloc_zone_malloc(malloc_default_zone(), bytes);
#else
    return __real_malloc(bytes);
#endif
}
