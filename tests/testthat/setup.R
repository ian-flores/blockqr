# The comparison tests exercise the blocked algorithm on small matrices,
# so force it unless a test chooses a path explicitly.
options(blockqr.path = "blocked")
# The automatic rule also depends on the BLAS (blockqr.fast_blas); pin it
# so the rule's tests give the same answers with every BLAS.
options(blockqr.fast_blas = TRUE)
