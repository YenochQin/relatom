#include <stdint.h>
#ifndef _WIN32
#include <sys/statvfs.h>
#endif

/* Existing output or containing directory, never a shell command. Negative
   observations mean unavailable. A later open/write can still fail. */
void angular_storage_available(const char *path, int64_t *bytes)
{
    *bytes = -1;
#ifndef _WIN32
    struct statvfs fs;
    if (statvfs(path, &fs) == 0 && fs.f_frsize > 0 && fs.f_bavail != (fsblkcnt_t)-1) {
        *bytes = fs.f_bavail > INT64_MAX / fs.f_frsize
                     ? INT64_MAX : (int64_t)fs.f_bavail * (int64_t)fs.f_frsize;
    }
#else
    (void)path;
#endif
}
