/* Number of threads the BLAS that R is using will run with.
 *
 * Looked up at run time with dlsym() in the global symbol scope, so it works
 * with whichever BLAS R was linked to or switched to (Debian/Ubuntu
 * alternatives, FlexiBLAS) and needs no link flags. Not cached: users can
 * change the count at run time (e.g. RhpcBLASctl::blas_set_num_threads()).
 * Returns -1 when the BLAS offers no query (reference BLAS, Accelerate,
 * Windows builds).
 */
#ifndef _WIN32
# ifndef _GNU_SOURCE
#  define _GNU_SOURCE 1   /* RTLD_DEFAULT on glibc */
# endif
# include <dlfcn.h>
#endif
#include <stdint.h>
#include <R.h>
#include <Rinternals.h>

#if !defined(_WIN32) && defined(RTLD_DEFAULT)
typedef int (*int_fn)(void);
typedef int64_t (*i64_fn)(void);

/* dlsym() returns an object pointer; going through a union avoids the
   ISO C warning about converting it to a function pointer */
static void *lookup(const char *name)
{
    return dlsym(RTLD_DEFAULT, name);
}

static int call_int(const char *name)
{
    union { void *p; int_fn f; } u;
    u.p = lookup(name);
    return u.p ? u.f() : -1;
}

static int call_i64(const char *name)
{
    union { void *p; i64_fn f; } u;
    u.p = lookup(name);
    if (!u.p) return -1;
    int64_t v = u.f();
    return (v > 0 && v < 1000000) ? (int) v : -1;
}
#endif

SEXP C_blas_threads(void)
{
    int n = -1;
#if !defined(_WIN32) && defined(RTLD_DEFAULT)
    n = call_int("openblas_get_num_threads");
    if (n < 1) n = call_int("flexiblas_get_num_threads");
    if (n < 1) n = call_int("MKL_Get_Max_Threads");
    if (n < 1) n = call_i64("bli_thread_get_num_threads");
    if (n < 1) n = -1;
#endif
    return ScalarInteger(n);
}
