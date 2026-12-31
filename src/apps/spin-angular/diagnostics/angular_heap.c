#include <stdint.h>
#ifdef __linux__
#include <stdio.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#endif

/* Observations only. Allocator counters are not RSS and are never credited
   to a grant. In particular, do not force reclamation at a block boundary. */
void angular_heap_observation(int64_t *vmas, int64_t *used, int64_t *idle, int64_t *mapped)
{
    *vmas = *used = *idle = *mapped = -1;
#ifdef __linux__
#ifdef __GLIBC__
#if __GLIBC_PREREQ(2, 33)
    struct mallinfo2 info = mallinfo2();
    if (info.uordblks <= INT64_MAX) *used = (int64_t)info.uordblks;
    if (info.fordblks <= INT64_MAX) *idle = (int64_t)info.fordblks;
    if (info.hblkhd <= INT64_MAX) *mapped = (int64_t)info.hblkhd;
#endif
#endif
    FILE *maps = fopen("/proc/self/maps", "r");
    if (!maps) return;
    char buf[8192];
    size_t n;
    int64_t count = 0;
    while ((n = fread(buf, 1, sizeof(buf), maps)) > 0) {
        for (size_t i = 0; i < n; ++i)
            if (buf[i] == '\n') ++count;
    }
    if (!ferror(maps)) *vmas = count;
    fclose(maps);
#endif
}
