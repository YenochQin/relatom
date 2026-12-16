#include <signal.h>
#include <sys/resource.h>

/* Limit only the writer, after MPI startup. The last 16 bytes cannot fit. */
int limit_mixing_file_size(void)
{
    struct rlimit limit;
    if (signal(SIGXFSZ, SIG_IGN) == SIG_ERR || getrlimit(RLIMIT_FSIZE, &limit) != 0)
        return -1;
    limit.rlim_cur = 256;
    return setrlimit(RLIMIT_FSIZE, &limit);
}
