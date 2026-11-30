# The comparison tests exercise the blocked algorithm on small matrices,
# so force it unless a test chooses a path explicitly.
options(blockqr.path = "blocked")
