/*
 * Neumaier (improved Kahan) compensated summation in double precision.
 * The error does not grow with the number of terms, which makes it at
 * least as accurate as summing in an 80-bit long double, and it stays
 * fast where long double is a 128-bit software type (Linux on ARM64).
 */
#ifndef BLOCKQR_KSUM_H
#define BLOCKQR_KSUM_H
#include <math.h>

typedef struct { double s, c; } ksum;

static inline void ksum_add(ksum *a, double x)
{
    double t = a->s + x;
    if (fabs(a->s) >= fabs(x)) a->c += (a->s - t) + x;
    else a->c += (x - t) + a->s;
    a->s = t;
}

static inline double ksum_get(const ksum *a) { return a->s + a->c; }

#endif
