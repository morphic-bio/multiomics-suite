// Stands in for libquadmath in the composed build.
//
// The static Fortran runtime (libgfortran) names one function of libquadmath,
// quadmath_snprintf, which it calls only to print 128-bit reals. The Fortran
// code linked here is the LAPACK part of OpenBLAS, which has no such reals.
// The builder therefore links this function instead of libquadmath, and it
// stops the program if it is ever reached.
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

int quadmath_snprintf(char *text, size_t size, const char *format, ...);

int quadmath_snprintf(char *text, size_t size, const char *format, ...) {
    (void)text;
    (void)size;
    (void)format;
    fputs("multiomics: the Fortran runtime tried to print a 128-bit real, "
          "which this program does not support\n", stderr);
    abort();
}
