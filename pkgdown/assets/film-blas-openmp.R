# Check your R installation. Your answers may differ from the video.
library(blockqr)

# The name contains openblas on this Mac. BLAS handles matrix arithmetic.
basename(sessionInfo()$BLAS)
#> [1] "libopenblasp-r0.3.31.dylib"

# TRUE means a fit with 100,000 rows and 500 columns uses blocked QR here.
bqr_use_blocked(100000, 500)
#> [1] TRUE

# The narrower fit goes to base R even though OpenBLAS is available.
bqr_use_blocked(100000, 10)
#> [1] FALSE

# This build lacks OpenMP. The package’s own loops use one thread.
.Call(blockqr:::C_has_openmp)
#> [1] FALSE

# An optimized BLAS can speed up the fit without OpenMP in blockqr.
bqr_use_blocked(100000, 500)
#> [1] TRUE
