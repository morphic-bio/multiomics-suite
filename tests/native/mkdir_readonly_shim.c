// Model Linux/Lustre's observed EROFS precedence for an existing ancestor.
// This library is used by one regression test, never by the composed program.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

int mkdir(const char *path, mode_t mode) {
  const char *ancestor = getenv("MULTIOMICS_TEST_READONLY_ANCESTOR");
  size_t length = strlen(path);
  while (length > 1 && path[length - 1] == '/') --length;
  if (ancestor && strlen(ancestor) == length &&
      memcmp(path, ancestor, length) == 0) {
    errno = EROFS;
    return -1;
  }
  typedef int (*mkdir_function)(const char *, mode_t);
  mkdir_function original = (mkdir_function)dlsym(RTLD_NEXT, "mkdir");
  if (!original) {
    errno = ENOSYS;
    return -1;
  }
  return original(path, mode);
}
