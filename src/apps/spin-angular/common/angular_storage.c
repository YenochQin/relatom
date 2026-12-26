#include <stdint.h>
#ifndef _WIN32
#include <dirent.h>
#include <errno.h>
#include <sys/resource.h>
#include <sys/statvfs.h>
#endif

/* Existing output or containing directory, never a shell command. Negative
   observations mean unavailable. A later open/write can still fail. */
void angular_storage_available(const char *path, int64_t *bytes, int64_t *descriptors)
{
    *bytes = *descriptors = -1;
#ifndef _WIN32
    struct statvfs fs;
    if (statvfs(path, &fs) == 0 && fs.f_frsize > 0 && fs.f_bavail != (fsblkcnt_t)-1) {
        *bytes = fs.f_bavail > INT64_MAX / fs.f_frsize
                     ? INT64_MAX : (int64_t)fs.f_bavail * (int64_t)fs.f_frsize;
    }
#ifdef __linux__
    struct rlimit limit;
    if (getrlimit(RLIMIT_NOFILE, &limit) || limit.rlim_cur == RLIM_INFINITY ||
        limit.rlim_cur > INT64_MAX)
        return;
    DIR *entries = opendir("/proc/self/fd");
    if (!entries) {
        if (errno == EMFILE || errno == ENFILE) *descriptors = 0;
        return;
    }
    int64_t count = 0;
    struct dirent *entry;
    errno = 0;
    while ((entry = readdir(entries)))
        if (entry->d_name[0] != '.') ++count;
    if (errno == 0) {
        /* Exclude the descriptor used by opendir itself. */
        int64_t left = (int64_t)limit.rlim_cur - (count - 1);
        *descriptors = left > 0 ? left : 0;
    }
    closedir(entries);
#endif
#else
    (void)path;
#endif
}
