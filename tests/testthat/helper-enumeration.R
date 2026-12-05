# ==============================================================================
# File: helper-enumeration.R
# Purpose: Independent references for the tests: complete enumeration of small
#   tables of counts, coefficients computed from their definitions in whole
#   numbers, and the vertices of small polytopes of distributions found by
#   solving linear systems. Nothing here calls the package or a solver.

# All ways to split s subjects over k categories, one per row of the result.
enum_compositions <- function(s, k) {
  if (k == 1L) return(matrix(s, 1L, 1L))
  do.call(rbind, lapply(0:s, function(a) cbind(a, enum_compositions(s - a, k - 1L))))
}

# Every k by k table of counts with the row counts r, as the rows of a matrix
# (cells in column-major order): each row of the table is a composition of its
# count.
enum_tables_rows <- function(r, k = length(r)) {
  parts <- lapply(r, enum_compositions, k = k)
  grid <- as.matrix(expand.grid(lapply(parts, function(p) seq_len(nrow(p)))))
  Tm <- matrix(0, nrow(grid), length(r) * k)
  for (i in seq_along(r)) for (j in seq_len(k)) Tm[, i + (j - 1L) * length(r)] <- parts[[i]][grid[, i], j]
  Tm
}

# Every table with the row counts r and the column counts cc.
enum_tables_margins <- function(r, cc) {
  Tm <- enum_tables_rows(r, length(cc))
  cs <- sapply(seq_along(cc), function(j) rowSums(Tm[, (j - 1L) * length(r) + seq_along(r), drop = FALSE]))
  cs <- matrix(cs, ncol = length(cc))
  Tm[apply(cs, 1L, function(v) all(v == cc)), , drop = FALSE]
}

# Row and column sums of the tables in Tm (k by k).
enum_rowsums <- function(Tm, k) sapply(seq_len(k), function(i) rowSums(Tm[, i + (seq_len(k) - 1L) * k, drop = FALSE]))
enum_colsums <- function(Tm, k) sapply(seq_len(k), function(j) rowSums(Tm[, (j - 1L) * k + seq_len(k), drop = FALSE]))

# Kappa of each table in Tm from its own margins, in whole numbers, for
# whole-number disagreement weights Dn (k by k): kappa = (E - n S) / E with
# S = sum Dn_ij N_ij and E = sum Dn_ij r_i c_j. Returns the numerator h and
# the denominator g, both whole numbers.
enum_kappa_parts <- function(Tm, Dn) {
  k <- nrow(Dn)
  rs <- matrix(enum_rowsums(Tm, k), ncol = k); cs <- matrix(enum_colsums(Tm, k), ncol = k)
  n <- rowSums(rs)
  S <- drop(Tm %*% as.vector(Dn))
  E <- rowSums((rs %*% Dn) * cs)
  list(h = E - n * S, g = E)
}

# Is kappa = h / g in the printed interval [L / D, U / D]? Decided in whole numbers.
enum_in_printed <- function(kp, L, U, D) {
  pos <- kp$g > 0
  lo_ok <- ifelse(pos, D * kp$h >= L * kp$g, D * kp$h <= L * kp$g)
  hi_ok <- ifelse(pos, D * kp$h <= U * kp$g, D * kp$h >= U * kp$g)
  lo_ok & hi_ok
}

# Kappa of each table (in double precision) for real agreement weights W.
enum_kappa <- function(Tm, W) {
  k <- nrow(W)
  rs <- matrix(enum_rowsums(Tm, k), ncol = k); cs <- matrix(enum_colsums(Tm, k), ncol = k)
  n <- rowSums(rs)
  po <- drop(Tm %*% as.vector(W)) / n
  pe <- rowSums((rs %*% W) * cs) / n^2
  (po - pe) / (1 - pe)
}

# Number of agreeing subjects (the diagonal) of each table.
enum_agree <- function(Tm, k) drop(Tm[, (seq_len(k) - 1L) * k + seq_len(k), drop = FALSE] %*% rep(1, k))

# Spearman's correlation of each table, from the ranks of the subjects with
# ties (stats::cor on the expanded pairs, by rank).
enum_spearman <- function(Tm, k) {
  apply(Tm, 1L, function(v) {
    N <- matrix(v, k, k)
    x <- rep(row(N), N); y <- rep(col(N), N)
    if (length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
    stats::cor(rank(x), rank(y))
  })
}

# The vertices of the polytope of distributions {P >= 0, rowSums(P) = p,
# A P >= b} (P a k by k table, cells column-major), found by solving every
# square system of the k row equalities and k^2 - k active inequalities. The
# rows of the result are the vertices.
enum_vertices <- function(p, A = NULL, b = NULL) {
  k <- length(p); nc <- k * k
  Eq <- t(sapply(seq_len(k), function(i) as.numeric(rep(seq_len(k), times = k) == i)))
  Ineq <- rbind(diag(nc), A); rhs <- c(rep(0, nc), b)
  sets <- utils::combn(nrow(Ineq), nc - k)
  out <- list()
  for (s in seq_len(ncol(sets))) {
    M <- rbind(Eq, Ineq[sets[, s], , drop = FALSE])
    if (abs(det(M)) < 1e-12) next
    z <- solve(M, c(p, rhs[sets[, s]]))
    if (all(Ineq %*% z >= rhs - 1e-10)) out[[length(out) + 1L]] <- z
  }
  if (!length(out)) return(matrix(numeric(0), 0L, nc))
  V <- do.call(rbind, out)
  V[!duplicated(round(V, 10)), , drop = FALSE]
}

# Kappa of a distribution given as a vector of cells (k by k), for weights W.
dist_kappa <- function(z, W) {
  P <- matrix(z, nrow(W)); e <- sum(W * outer(rowSums(P), colSums(P)))
  (sum(W * P) - e) / (1 - e)
}

# The rows A z >= b of a kappa held in [l, u] with weights W at the known row
# margin p: with D = 1 - W and c_j = sum_i p_i D_ij,
#   kappa >= l  <=>  (1 - l) c_j - D_ij . P >= 0,
#   kappa <= u  <=>  D_ij - (1 - u) c_j . P >= 0.
kappa_ineq <- function(W, p, l, u) {
  D <- 1 - W; k <- nrow(W); cj <- rep(colSums(p * D), each = k)
  A <- NULL; b <- NULL
  if (is.finite(l)) { A <- rbind(A, (1 - l) * cj - as.vector(D)); b <- c(b, 0) }
  if (is.finite(u)) { A <- rbind(A, as.vector(D) - (1 - u) * cj); b <- c(b, 0) }
  list(A = A, b = b)
}
