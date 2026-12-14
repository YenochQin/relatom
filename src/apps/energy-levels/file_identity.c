#include <errno.h>
#include <sys/stat.h>

/* Some Fortran runtimes match connected filenames without resolving hard links. */
int energy_levels_same_file(const char *input, const char *output)
{
    struct stat source, destination;
    if (stat(output, &destination) != 0)
        return -1;
    if (stat(input, &source) != 0)
        return errno == ENOENT ? 0 : -1;  /* The input reader diagnoses missing files. */
    return source.st_dev == destination.st_dev && source.st_ino == destination.st_ino;
}
