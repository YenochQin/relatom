/* POSIX operations whose failure mode (notably EEXIST) must reach the caller. */
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <stdint.h>
#include <sys/stat.h>
#include <unistd.h>

/* Some runtimes install a fatal SIGXFSZ handler. Reject the write before
   crossing the process limit, without changing process-wide signal policy. */
int64_t stream_size_limit(void)
{
    struct rlimit limit;
    if (getrlimit(RLIMIT_FSIZE, &limit) || limit.rlim_cur == RLIM_INFINITY ||
        limit.rlim_cur > INT64_MAX) return INT64_MAX;
    return (int64_t)limit.rlim_cur;
}

int stream_lock(const char *path)
{
    int fd = open(path, O_RDWR | O_CREAT | O_NOFOLLOW | O_CLOEXEC, 0666);
    if (fd < 0) return -errno;
    /* Same advisory lock as state_file_services. Never block a rank waiting
       for a peer that may already be in a collective. */
    if (flock(fd, LOCK_EX | LOCK_NB) != 0) {
        int error = errno;
        close(fd);
        return -error;
    }
    return fd;
}

int stream_unlink(const char *path)
{
    return unlink(path) == 0 || errno == ENOENT ? 0 : errno;
}

int stream_publish_exclusive(const char *source, const char *target)
{
    /* The caller always unlinks its own name, including after EEXIST. */
    return link(source, target) == 0 ? 0 : errno;
}

int stream_sync(const char *path)
{
    int fd = open(path, O_RDONLY | O_CLOEXEC | O_NOFOLLOW);
    if (fd < 0) return errno;
    int error = fsync(fd) == 0 ? 0 : errno;
    if (close(fd) && !error) error = errno;
    return error;
}

/* A connected Fortran unit can still report its logical size after a
   short write. Stat the underlying path independently after FLUSH. */
int stream_stored_size(const char *path, int64_t *size)
{
    struct stat st;
    if (stat(path, &st) != 0) return errno;
    if (!S_ISREG(st.st_mode)) return EINVAL;
    *size = st.st_size;
    return 0;
}

int stream_check_target(const char *path)
{
    struct stat st;
    if (lstat(path, &st) < 0) return errno == ENOENT ? 0 : errno;
    return S_ISREG(st.st_mode) ? 0 : EINVAL;
}

/* Claim a fresh private report directory, including against concurrent creators. */
int stream_create_directory(const char *path)
{
    return mkdir(path, 0700) == 0 ? 0 : errno;
}

/* Follow input aliases so repeated columns are keyed by the underlying file. */
int stream_file_identity(const char *path, int64_t identity[2])
{
    struct stat st;
    if (stat(path, &st) != 0) return errno;
    if (!S_ISREG(st.st_mode)) return EINVAL;
    identity[0] = (int64_t)st.st_dev;
    identity[1] = (int64_t)st.st_ino;
    return 0;
}
