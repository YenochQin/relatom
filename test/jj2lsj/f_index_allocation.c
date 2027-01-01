/* Armed only across preparation of one real f-shell directory. */
#include <stddef.h>

static size_t target;
static int attempts;

void arm_index_failure(size_t bytes) { target = bytes; }

void *__real_malloc(size_t);
void *__wrap_malloc(size_t bytes) {
    if (target && bytes == target && ++attempts == 1)
        return NULL;
    return __real_malloc(bytes);
}

int disarm_index_failure(void) {
    target = 0;
    return attempts;
}
