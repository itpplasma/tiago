#include <sys/stat.h>

/* 1 when both paths name the same file (also through links), 0 when they
   differ or `other` does not exist, -1 when `path` cannot be inspected. */
int tiago_same_file(const char *path, const char *other)
{
    struct stat a, b;

    if (stat(path, &a) != 0)
        return -1;
    if (stat(other, &b) != 0)
        return 0;
    return a.st_dev == b.st_dev && a.st_ino == b.st_ino;
}
