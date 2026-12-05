# ==============================================================================
# File: bvd_free.R
# Purpose: The programs with one margin free. Only one margin is known; the
#   other is whatever the table gives. bvd_bounds() and bvd_attainable() call
#   these functions for margins made by bvd_margins(free = "column" or "row").
#
#   The programs work in one orientation: the known margin is the row margin p
#   (counts r for count tables), and the column margin q(P) is free. A margin
#   known on the columns is solved on the transposed table, with every kernel
#   and weight matrix transposed, and the tables are transposed back.
#
#   The mathematics. With D = 1 - W the disagreement weights of a kappa, the
#   observed and the chance disagreement
#       Do(P) = sum_ij D_ij P_ij,   De(P) = sum_ij D_ij p_i q_j(P) = sum_ij c_j P_ij,
#   with c_j = sum_i p_i D_ij, are both linear in P, and kappa = 1 - Do / De.
#   The programs need De(P) > 0 on every table, which holds exactly when every
#   c_j > 0; .free_bind() checks it. Then
#   (1) a held kappa in [l, u] is two linear conditions,
#         Do - (1 - l) De <= 0  and  Do - (1 - u) De >= 0;
#   (2) the range of a linear coefficient sum_ij G_ij P_ij is a linear program
#       for distributions and an integer program for tables of counts;
#   (3) the range of a kappa is a ratio of two linear functions. For
#       distributions, the change of variables y = s P, s = 1 / De(P) (Charnes
#       and Cooper) makes it the linear program: minimize or maximize Do(y)
#       over y >= 0, s >= 0 with sum_j y_ij = p_i s, De(y) = 1, the held kappas
#       as in (1) on y (they are homogeneous), and a held linear limit
#       g'P >= v as g'y - v s >= 0. The normalization forces s > 0, and the
#       table P = y / s is checked in the original coordinates.
#       For tables of counts, with whole-number weights Dn = den * D, the row
#       counts r and n subjects, E(N) = sum_ij (sum_a r_a Dn_aj) N_ij and
#       S(N) = sum_ij Dn_ij N_ij are linear, and kappa = (E - n S) / E. The
#       iteration of Dinkelbach starts from the kappa h / g of one feasible
#       table, found and checked first. For the maximum it maximizes the
#       whole-number objective F(N) = g (E - n S) - h E, which is positive
#       exactly at the tables with kappa above h / g (E > 0), moves h / g to the
#       kappa of the maximizer, and stops when the maximum of F is zero, which
#       proves that no table has a larger kappa. The kappas rise strictly and a
#       table of n subjects has finitely many, so the iteration ends. The
#       minimum is the same with the smallest F. One time budget covers all
#       the programs of one end.
#   References: Charnes and Cooper (1962, Naval Research Logistics Quarterly
#   9, 181-186) for the change of variables of a linear fractional program;
#   Dinkelbach (1967, Management Science 13, 492-498) for the iteration.
#
#   The model with a free margin has its own builder (.free_model()): one
#   equality per row of the known margin, no column equalities, the cells of
#   rows with a zero total dropped, and only row effects removed as constants
#   (a column effect changes with the table when the columns are free).
#
# INTERNAL FUNCTIONS (nothing here is exported):
#   - .free_bounds()         bvd_bounds() with one margin free
#   - .free_attainable()     bvd_attainable() with one margin free
#   - .free_setup()          The known margin in the orientation of the programs
#   - .free_bind()           Bind a measure: a linear coefficient or a kappa
#   - .free_value()          A coefficient at a table, from the table's own margins
#   - .free_rows()           Rows of the held conditions
#   - .free_linear_ends()    The range of a linear coefficient
#   - .free_ratio_ends()     The range of a kappa for distributions
#   - .free_iterate_ends()   The range of a kappa for tables of counts
#   - .free_solve()          Build, solve and check one program
#   - .free_model()          The program in the solver's units (with
#                            .zero_faces() of bvd_solver.R)
#   - .free_run()            One program with its retries, within a deadline
#   - .free_check()          Check a returned table in the original units
#   - .free_held_ok(), .free_held_values()  The held coefficients at a table
#   - .free_all_exact()      Were all the conditions imposed in whole numbers?
#   - .free_user_table()     A table in the user's orientation
#   - .free_end(), .free_part()  Assemble the ends and one part of the result
#   - .free_stack()          Stack sets of rows

#################### INTERNAL FUNCTIONS ####################

# bvd_bounds() for margins with one margin free. Returns a bvd_bounds object
# with the fields of fixed margins; `frechet` and `observed` are NULL, and each
# part adds the free totals of its two tables, `free_lower` and `free_upper`.
.free_bounds <- function(m, measure, given, at, tables, tol, timeout) {
  fs <- .free_setup(m)
  b <- .free_bind(measure, fs)
  conds <- .conditions(m, given, at, bind = function(ms, mm) .free_bind(ms, fs))
  notes <- character(0)
  # ---- probability distributions -------------------------------------------
  prob <- NULL
  if (tables != "count") {
    prob <- if (b$kind == "linear") {
      rp <- .free_rows(conds, fs, integer = FALSE, tol = tol)
      .free_linear_ends(b, fs, rp$rows, conds, integer = FALSE, timeout = Inf, tol = tol, exact = FALSE)
    } else {
      .free_ratio_ends(b, fs, conds, tol = tol)
    }
  }
  # ---- tables of counts ------------------------------------------------------
  cnt <- NULL; imposed <- NULL
  if (fs$type == "count" && tables != "probability") {
    rc <- .free_rows(conds, fs, integer = TRUE, tol = tol)
    notes <- c(notes, rc$notes)
    imposed <- rc$imposed
    exact <- .free_all_exact(rc$imposed)
    cnt <- if (rc$infeasible) {
      .free_part(.free_end("infeasible"), .free_end("infeasible"), fs, integer = TRUE)
    } else if (b$kind == "linear") {
      .free_linear_ends(b, fs, rc$rows, conds, integer = TRUE, timeout = timeout, tol = tol, exact = exact)
    } else {
      .free_iterate_ends(b, fs, rc$rows, conds, timeout = timeout, tol = tol, exact = exact)
    }
  }
  for (part in list(prob, cnt)) notes <- c(notes, part$message)
  out <- list(label = b$label, stat_label = b$stat_label,
              has_stat = b$kind == "linear" && isTRUE(b$whole),
              probability = prob, count = cnt, observed = NULL, observed_stat = NULL,
              frechet = NULL,
              conditions = .held_at_count(.describe_conditions(conds, m, imposed), cnt),
              notes = unique(notes), margins = m)
  class(out) <- "bvd_bounds"
  out
}

# bvd_attainable() for margins with one margin free: a linear coefficient with
# a whole-number kernel, whose statistic sum(G * N) does not depend on the
# free margin.
.free_attainable <- function(m, measure, given, at, tol, timeout) {
  fs <- .free_setup(m)
  b <- .free_bind(measure, fs)
  if (b$kind == "kappa") {
    stop(sprintf(paste0("With a free margin, \"%s\" has no single whole-number statistic: its chance term ",
                        "changes with the table, so two tables with the same number of agreements can have ",
                        "different kappas. Its candidate values cannot be listed; bvd_bounds() gives its range."),
                 b$label))
  }
  if (!isTRUE(b$whole)) {
    stop(sprintf(paste0("\"%s\" has no whole-number statistic on these categories (g must take whole-number ",
                        "values), so its candidate values cannot be listed."), b$label))
  }
  conds <- .conditions(m, given, at, bind = function(ms, mm) .free_bind(ms, fs))
  rc <- .free_rows(conds, fs, integer = TRUE, tol = tol)
  out <- list(label = b$label, stat_label = b$stat_label, notes = rc$notes,
              conditions = .describe_conditions(conds, m, rc$imposed), margins = m)
  class(out) <- "bvd_attainable"
  empty <- data.frame(stat = numeric(0), value = numeric(0), status = character(0),
                      on_lattice = logical(0), stringsAsFactors = FALSE)
  if (rc$infeasible) {
    out$status <- c(lower = "infeasible", upper = "infeasible")
    out$values <- empty; out$tables <- list()
    return(out)
  }
  exact <- .free_all_exact(rc$imposed)
  ends <- .free_linear_ends(b, fs, rc$rows, conds, integer = TRUE, timeout = timeout, tol = tol, exact = exact)
  out$status <- ends$status
  out$notes <- unique(c(out$notes, ends$message))
  if (!all(ends$status == "optimal")) {
    out$values <- empty; out$tables <- list()
    return(out)
  }
  # every whole number of the statistic between its two ends; the lattice of
  # moves within a row (only the rows are fixed), through the attained lower end
  cand <- as.numeric(seq(min(ends$t_lower, ends$t_upper), max(ends$t_lower, ends$t_upper)))
  step <- .lattice_step(b$G, fs$occ, NULL, "rows")
  on <- if (step == 0) cand == ends$t_lower else (cand - ends$t_lower) %% step == 0
  g_row <- matrix(as.vector(b$G), 1L)
  status <- character(length(cand)); tabs <- vector("list", length(cand))
  for (j in seq_along(cand)) {
    if (!on[j]) {                                   # excluded by the known margin alone
      status[j] <- "not attained"
      next
    }
    rows <- .free_stack(rc$rows, list(mat = g_row, dir = "=", rhs = cand[j], whole = TRUE))
    s <- .free_solve("min", rep(0, fs$k^2), fs, rows, integer = TRUE, timeout = timeout, tol = tol)
    if (!is.null(s$table) && .free_held_ok(conds, s$table / fs$n, if (exact) 1e-9 else 4 * tol)) {
      status[j] <- "attained"
      tabs[[j]] <- .free_user_table(s$table, fs)
    } else if (s$status == "infeasible") {
      status[j] <- "not attained"
    } else {
      status[j] <- "unresolved"
    }
  }
  val <- b$A + b$B * cand / fs$n
  ord <- order(val)
  out$values <- data.frame(stat = cand[ord], value = val[ord], status = status[ord], on_lattice = on[ord],
                           stringsAsFactors = FALSE)
  out$tables <- tabs[ord]
  out$lattice_step <- step
  out
}

# The known margin in the orientation of the programs: the known margin is the
# row margin. `p` holds its probabilities, `r` its counts (count margins only),
# `occ` its occupied categories, and `transpose` says whether the user's table
# is the transpose of the table of the programs.
.free_setup <- function(m) {
  tr <- m$free == "row"
  p <- if (tr) m$py else m$px
  list(k = length(p), p = p, r = if (tr) m$count_y else m$count_x, type = m$type, n = m$n,
       transpose = tr, occ = which(p > 0), m = m)
}

# Bind a measure with one margin free, in the orientation of the programs.
#   kind "linear": the coefficient is A + B * sum(G * P), with A and B fixed
#     numbers. `whole` says whether G takes whole-number values on the
#     occupied rows (then sum(G * N) is the whole-number statistic), and
#     `plain` whether A = 0 and B = 1.
#   kind "kappa": the disagreement weights D (and the whole numbers Dn = D / u
#     when D is exactly u times whole numbers, .kappa_weights()), and the
#     chance coefficients c_j = sum_i p_i D_ij (and cn_j = sum_i r_i Dn_ij for
#     count margins). `no_whole` says why Dn is missing: "scale" (no exact
#     common unit) or "size" (the counts make the numbers too large).
.free_bind <- function(measure, fs) {
  ms <- .as_measure(measure)
  k <- fs$k
  orient <- function(M) if (fs$transpose) t(M) else M
  if (ms$kind %in% c("rho", "spearman")) {
    stop(sprintf(paste0("\"%s\" is not offered with a free margin: the variance of the free margin%s ",
                        "changes with the table, so the coefficient is not a linear function of the table. ",
                        "Give both margins."),
                 ms$label, if (ms$kind == "spearman") ", and its midranks," else ""))
  }
  if (ms$kind == "agreement") {
    return(list(kind = "linear", label = ms$label, short = ms$short, G = diag(k), A = 0, B = 1,
                whole = TRUE, plain = TRUE, stat_label = "number of agreeing subjects"))
  }
  if (ms$kind == "custom") {
    if (is.function(ms$affine)) {
      stop(sprintf(paste0("\"%s\" is not offered with a free margin: its constants `affine` are a function ",
                          "of the margins, and one margin is not known. Give fixed constants c(alpha, beta)."),
                   ms$label))
    }
    G0 <- if (is.function(ms$g)) outer(fs$m$scores_x, fs$m$scores_y, ms$g) else ms$g
    if (!is.matrix(G0) || nrow(G0) != k || ncol(G0) != k) {
      stop(sprintf("The kernel of \"%s\" must give a %d by %d matrix on these categories.", ms$label, k, k))
    }
    storage.mode(G0) <- "double"; dimnames(G0) <- NULL
    if (any(!is.finite(G0))) stop(sprintf("The kernel of \"%s\" has missing or infinite values.", ms$label))
    ab <- if (is.null(ms$affine)) c(0, 1) else ms$affine
    G <- orient(G0)
    live <- G[fs$occ, , drop = FALSE]
    # the products of the kernel and its slope with the probabilities must stay
    # in the normal range of double precision, as with both margins fixed
    # (.check_kernel_range() of bvd_measures.R; the known margin stands for both)
    .check_kernel_range(abs(live), ab[1L], ab[2L], list(px = fs$p, py = fs$p), ms$label)
    n <- if (fs$type == "count") fs$n else 1
    whole <- all(.is_whole(live)) && max(abs(live)) * n < 2^52
    lab <- if (whole && all(live %in% c(0, 1))) "number of subjects counted by g" else
      if (whole) "sum of g over the subjects" else NULL
    return(list(kind = "linear", label = ms$label, short = ms$short, G = G, A = ab[1L], B = ab[2L],
                whole = whole, plain = is.null(ms$affine), stat_label = lab, custom = TRUE))
  }
  # ---- kappa -------------------------------------------------------------------
  w <- .kappa_weights(ms$weights, k, ms$denominator)
  D <- orient(w$D)
  cc <- colSums(fs$p * D)                       # c_j = sum_i p_i D_ij
  Dn <- if (!is.null(w$Dn)) orient(w$Dn) else NULL
  cn <- NULL
  # why there are no whole-number weights, for the message of the count ends
  no_whole <- if (is.null(Dn)) "scale" else NULL
  if (!is.null(Dn) && fs$type == "count") {
    if (sum(abs(Dn) * fs$r) * fs$n < 2^52) {
      cn <- colSums(fs$r * Dn)                  # whole numbers: cn_j = sum_i r_i Dn_ij
    } else if (!is.null(ms$denominator)) {
      # weights stated as fractions ask for exactness: no silent fallback
      .fraction_too_large(max(abs(Dn)), fs$n, "2^52")
    } else {
      Dn <- NULL; no_whole <- "size"
    }
  }
  if (if (!is.null(cn)) any(cn <= 0) else any(cc <= 0)) {
    stop(sprintf(paste0("\"%s\" is not defined on every table with this margin: with one margin free, kappa ",
                        "needs sum_i p_i (1 - w_ij) > 0 for every column j, where p is the known margin, so ",
                        "that its chance term is positive. This fails for column %s. It holds for weights with ",
                        "w_ii = 1 and 0 <= w_ij < 1 off the diagonal when the known margin has at least two ",
                        "categories with subjects."),
                 ms$label, paste(which(if (!is.null(cn)) cn <= 0 else cc <= 0), collapse = ", ")))
  }
  list(kind = "kappa", label = ms$label, short = ms$short, D = D, Dn = Dn, den = w$den,
       cc = cc, cn = cn, no_whole = no_whole, stat_label = NULL)
}

# The coefficient at a table P of proportions (orientation of the programs),
# computed from the table's own margins.
.free_value <- function(b, P) {
  if (b$kind == "linear") {
    # a user-defined measure with the rounding errors carried along
    # (.dot_affine() of bvd_measures.R), as with both margins fixed
    if (isTRUE(b$custom)) {
      v <- .dot_affine(b$A, b$B, b$G, P)
      if (is.finite(v)) return(v)
    }
    return(b$A + b$B * sum(b$G * P))
  }
  1 - sum(b$D * P) / sum(b$D * outer(rowSums(P), colSums(P)))
}

# Rows of the held conditions, on the cells of the table (orientation of the
# programs, column-major) and, with `cc`, on the variable s of the change of
# variables (the rows are then in y = s P). For distributions the rows are in
# proportions; for counts in counts. Returns list(rows, infeasible, notes,
# imposed), as .rows_count() does. A row list holds mat, dir, rhs and `whole`
# (a row of whole numbers that is checked exactly).
#   Distributions: a linear coefficient in [l, u] is held on its kernel at
#     (l - A) / B and (u - A) / B; a kappa by the two rows of the header. The
#     returned table is checked against the limits within `tol`.
#   Counts, exact (a printed value, and a kappa with whole-number weights or a
#     plain linear coefficient with a whole-number kernel): for a printed limit
#     L / D, a linear coefficient T / n with T = sum(G * N) gives
#     T >= ceiling(L n / D) and T <= floor(U n / D); a kappa gives
#       D (E - n S) >= L E  <=>  sum_ij [D n Dn_ij - (D - L) cn_j] N_ij <= 0,
#     and the same with U and >=, since E > 0 on every table.
#   Counts, otherwise: the limits are widened by `tol` (the band) and the rows
#     are real-valued.
.free_rows <- function(conds, fs, integer, tol, cc = FALSE) {
  if (!length(conds)) {
    return(list(rows = NULL, infeasible = FALSE, notes = character(0), imposed = list()))
  }
  k <- fs$k; ci <- rep(seq_len(k), each = k)       # column index of each cell
  aux <- if (cc) 1L else 0L
  n <- if (integer) fs$n else 1
  notes <- character(0); infeasible <- FALSE
  imposed <- vector("list", length(conds))
  # `cap`: the tolerance of the condition in the units of the row (Inf when the
  # row has none of its own), to which .free_model() prepares the row
  row1 <- function(coef, dir, rhs, whole, s_coef = 0, err = 0, zero = TRUE, rhs_err = 0, cap = Inf) {
    list(mat = matrix(c(coef, if (cc) s_coef else NULL), 1L), dir = dir, rhs = rhs, whole = whole,
         err = matrix(c(rep_len(err, length(coef)), if (cc) 0 else NULL), 1L), zero = zero,
         rhs_err = rhs_err, cap = cap)
  }
  sets <- lapply(seq_along(conds), function(j) {
    cd <- conds[[j]]; b <- cd$b
    lo <- cd$lower; hi <- cd$upper
    pr <- cd$printed
    if (b$kind == "linear") {
      g <- as.vector(b$G)
      if (integer && !is.null(pr) && isTRUE(b$whole) && isTRUE(b$plain) &&
          max(abs(c(pr$num_lower, pr$num_upper))) * n < 2^52) {
        # exact: T = sum(G * N) and the coefficient T / n against L / D and U / D
        tl <- .ceil_div(pr$num_lower * n, pr$den); th <- .floor_div(pr$num_upper * n, pr$den)
        imposed[[j]] <<- list(stat = c(tl, th), exact = TRUE)
        if (tl > th) {
          notes <<- c(notes, sprintf(
            "No table of counts of %s subjects has %s in the interval of the printed value \"%s\".",
            format(n), b$label, pr$text))
          infeasible <<- TRUE
          return(NULL)
        }
        return(.free_stack(row1(g, ">=", tl, TRUE), row1(g, "<=", th, TRUE)))
      }
      if (integer) {
        lo <- lo - tol; hi <- hi + tol
        imposed[[j]] <<- list(band = c(lo, hi), exact = FALSE)
      }
      # kernel-sum limits; B < 0 exchanges them. .convert_limit() (bvd_solver.R)
      # stops when a limit leaves the normal range, so a zero limit is the
      # exact zero v == A, except for the limits of a band (`zero` FALSE).
      lim <- sort(.convert_limit(c(lo, hi), b$A, b$B, b$label)) * n
      ez <- !integer
      # the error of each converted limit (.limit_error() of bvd_solver.R; the
      # kernel and the constants are used as given, so they add none). It is
      # kept for the bands of count tables and with `cc`, where the limit
      # becomes the coefficient of s after its shift (.free_model()).
      re <- .limit_error(c(lo, hi), b$A, b$B, 0, 0, n); if (b$B < 0) re <- rev(re)
      kcap <- n * tol / abs(b$B)                   # `tol` of the coefficient, in kernel-sum units
      out <- list()
      if (cd$kind == "value" && !integer) {
        return(row1(g, "=", if (cc) 0 else lim[1L], FALSE, -lim[1L], zero = ez, rhs_err = re[1L], cap = kcap))
      }
      if (is.finite(lim[1L])) out <- c(out, list(row1(g, ">=", if (cc) 0 else lim[1L], FALSE, -lim[1L], zero = ez,
                                                      rhs_err = re[1L], cap = kcap)))
      if (is.finite(lim[2L])) out <- c(out, list(row1(g, "<=", if (cc) 0 else lim[2L], FALSE, -lim[2L], zero = ez,
                                                      rhs_err = re[2L], cap = kcap)))
      return(do.call(.free_stack, out))
    }
    # ---- a held kappa ------------------------------------------------------------
    D <- as.vector(b$D)
    if (integer && !is.null(pr) && !is.null(b$Dn) && !is.null(b$cn)) {
      Dd <- pr$den; L <- pr$num_lower; U <- pr$num_upper
      Dn <- as.vector(b$Dn); cnj <- b$cn[ci]
      a_lo <- Dd * n * Dn - (Dd - L) * cnj           # kappa >= L / Dd  <=>  a_lo . N <= 0
      a_hi <- Dd * n * Dn - (Dd - U) * cnj           # kappa <= U / Dd  <=>  a_hi . N >= 0
      big <- (Dd * n * max(abs(Dn)) + (Dd + max(abs(c(L, U)))) * max(abs(b$cn))) * n
      if (big < 2^52) {
        imposed[[j]] <<- list(exact = TRUE)
        return(.free_stack(row1(a_lo, "<=", 0, TRUE), row1(a_hi, ">=", 0, TRUE)))
      }
    }
    if (integer) {
      lo <- lo - tol; hi <- hi + tol
      imposed[[j]] <<- list(band = c(lo, hi), exact = FALSE)
    }
    cvec <- b$cc[ci]
    # Each coefficient D_ij - (1 - l) c_j is formed with rounding: c_j is a sum
    # of k products, and 1 - l, the product and the difference round once
    # each, so its error is at most (k + 4) u (|D_ij| + |1 - l| sum_i p_i |D_ij|)
    # with u = eps / 2. The zero right-hand side is exact by construction, and
    # the one-sign rule of .zero_faces() is used only when every coefficient
    # is either computed without error or larger than its bound, so that its
    # sign is established.
    cabs <- colSums(fs$p * abs(b$D))[ci]
    krow <- function(l, dir) {
      coef <- D - (1 - l) * cvec
      bnd <- (k + 4) * (.Machine$double.eps / 2) * (abs(D) + abs(1 - l) * cabs)
      bnd[D == 0 & (1 - l) * cvec == 0] <- 0                  # 0 - 0: exact
      row1(coef, dir, 0, FALSE, err = bnd, zero = all(abs(coef) > bnd | bnd == 0))
    }
    if (cd$kind == "value" && !integer) return(krow(lo, "="))
    out <- list()
    if (is.finite(lo)) out <- c(out, list(krow(lo, "<=")))
    if (is.finite(hi)) out <- c(out, list(krow(hi, ">=")))
    do.call(.free_stack, out)
  })
  list(rows = do.call(.free_stack, sets), infeasible = infeasible, notes = notes, imposed = imposed)
}

# The range of a linear coefficient: two linear programs (distributions) or
# two integer programs (counts) on its kernel. The ends are ordered by the
# coefficient (a negative slope B exchanges them). `exact`: every condition
# was imposed in whole numbers, so the final check allows roundoff only.
.free_linear_ends <- function(b, fs, rows, conds, integer, timeout, tol, exact) {
  slack <- if (exact) 1e-9 else 4 * tol
  obj <- as.vector(b$G)
  ends <- lapply(c("min", "max"), function(dirn) {
    s <- .free_solve(dirn, obj, fs, rows, integer = integer, timeout = timeout, tol = tol)
    if (s$status != "optimal") return(.free_end(s$status, message = s$message))
    P <- s$table / (if (integer) fs$n else 1)
    if (!.free_held_ok(conds, P, slack)) {
      return(.free_end("unresolved", message = "the table found does not have the value requested for a held coefficient"))
    }
    .free_end("optimal", value = .free_value(b, P), table = s$table,
              t = if (integer && isTRUE(b$whole)) sum(b$G * s$table) else NULL,
              held = .free_held_values(conds, P), residual = s$residual)
  })
  if (b$B < 0) ends <- rev(ends)
  .free_part(ends[[1L]], ends[[2L]], fs, integer)
}

# The range of a kappa for distributions, by the change of variables y = s P,
# s = 1 / De(P): minimize (for the upper end) or maximize (for the lower end)
# Do(y) subject to sum_j y_ij - p_i s = 0, De(y) = 1 and the held rows in y and
# s. The table P = y / s is checked in the original coordinates.
.free_ratio_ends <- function(b, fs, conds, tol) {
  k <- fs$k; nc <- k * k; ci <- rep(seq_len(k), each = k)
  rp <- .free_rows(conds, fs, integer = FALSE, tol = tol, cc = TRUE)
  # De(y) = 1; each c_j is a sum of k rounded products (error bound (k + 1) u sum_i p_i |D_ij|)
  norm <- list(mat = matrix(c(b$cc[ci], 0), 1L), dir = "=", rhs = 1, whole = FALSE,
               err = matrix(c((k + 1) * (.Machine$double.eps / 2) * colSums(fs$p * abs(b$D))[ci], 0), 1L),
               zero = TRUE)
  rows <- .free_stack(rp$rows, norm)
  obj <- c(as.vector(b$D), 0)
  ends <- lapply(c("max", "min"), function(dirn) {        # max Do(y) is the lower end of kappa
    mod <- .free_model(dirn, obj, fs, rows, integer = FALSE, cc = TRUE)
    if (!is.null(mod$status)) return(.free_end(mod$status, message = mod$message))
    sol <- .free_run(mod, Inf)
    code <- if (is.null(sol$status)) NA_integer_ else as.integer(sol$status)
    if (identical(code, 8L)) return(.free_end("infeasible"))
    x <- sol$primal_solution
    if (is.null(x) || length(x) != mod$nv + 1L || !identical(sol$info$primal_solution_status, "Feasible")) {
      return(.free_end("unresolved", message = "the solver stopped without a table"))
    }
    s <- x[mod$nv + 1L]
    if (!is.finite(s) || s <= 0) return(.free_end("unresolved", message = "the change of variables gave no table"))
    P <- matrix(0, k, k); P[mod$idx] <- x[seq_len(mod$nv)] / s
    chk <- .free_check(P, fs, NULL, integer = FALSE, tol = tol)
    if (!chk$ok) return(.free_end("unresolved", message = chk$message))
    P <- chk$table
    if (!identical(code, 7L)) {
      return(.free_end("unresolved", message = sprintf("the solver stopped before proving the optimum (%s)",
                                                       sol$status_message)))
    }
    if (!.free_held_ok(conds, P, 4 * tol)) {
      return(.free_end("unresolved", message = "the table found does not have the value requested for a held coefficient"))
    }
    .free_end("optimal", value = .free_value(b, P), table = P, held = .free_held_values(conds, P),
              residual = chk$residual)
  })
  .free_part(ends[[1L]], ends[[2L]], fs, integer = FALSE)
}

# The range of a kappa for tables of counts, by the iteration of Dinkelbach on
# whole numbers (header, item 3). Needs whole-number disagreement weights.
.free_iterate_ends <- function(b, fs, rows, conds, timeout, tol, exact) {
  if (is.null(b$Dn) || is.null(b$cn)) {
    msg <- if (identical(b$no_whole, "size")) {
      paste0("the whole-number disagreement weights of the kappa, times the counts, are too large for exact ",
             "arithmetic in double precision, so its range on tables of counts cannot be settled in whole numbers")
    } else {
      paste0("the disagreement weights 1 - w of the kappa, as stored, are not whole multiples (of at most 2^20) ",
             "of one common unit, so its range on tables of counts cannot be settled in whole numbers")
    }
    return(.free_part(.free_end("unresolved", message = msg), .free_end("unresolved", message = msg),
                      fs, integer = TRUE))
  }
  k <- fs$k; n <- fs$n; ci <- rep(seq_len(k), each = k)
  Dn <- as.vector(b$Dn); cnj <- b$cn[ci]
  slack <- if (exact) 1e-9 else 4 * tol
  # kappa = h / g of a table N: g = E(N) > 0 and h = E(N) - n S(N), reduced
  ratio <- function(N) {
    E <- sum(cnj * N); h <- E - n * sum(Dn * N)
    d <- .gcd(abs(c(h, E)))
    c(h = h / d, g = E / d)
  }
  # ---- a feasible table to start from, checked --------------------------------
  s0 <- .free_solve("min", rep(0, k * k), fs, rows, integer = TRUE, timeout = timeout, tol = tol)
  if (s0$status == "infeasible") {
    return(.free_part(.free_end("infeasible"), .free_end("infeasible"), fs, integer = TRUE))
  }
  if (is.null(s0$table) || !.free_held_ok(conds, s0$table / n, slack)) {
    msg <- if (is.null(s0$message)) "no table that meets the conditions was found to start from" else s0$message
    return(.free_part(.free_end("unresolved", message = msg), .free_end("unresolved", message = msg),
                      fs, integer = TRUE))
  }
  ends <- lapply(c("min", "max"), function(dirn) {
    deadline <- if (is.finite(timeout) && timeout > 0) proc.time()[["elapsed"]] + timeout else Inf
    N <- s0$table; hg <- ratio(N)
    for (iter in seq_len(10000L)) {
      # F(N) = g (E - n S) - h E = sum_ij [(g - h) cn_j - g n Dn_ij] N_ij, a
      # whole-number objective, divided by the gcd of its coefficients. Every
      # product, each coefficient and F itself are bounded before any is
      # formed: |coef_ij| <= (|g| + |h|) max|cn| + |g| n max|Dn| and
      # |F| <= n max|coef|, which must stay below 2^52 (exact in double
      # precision, with a factor of two to spare for the roundoff of the bound).
      g <- hg[["g"]]; h <- hg[["h"]]
      bound <- (abs(g) + abs(h)) * max(abs(cnj)) + abs(g) * n * max(abs(Dn))
      if (bound * n >= 2^52) {
        return(.free_end("unresolved", message = "the numbers of the iteration are too large for exact arithmetic"))
      }
      coef <- (g - h) * cnj - g * n * Dn
      d <- .gcd(abs(coef)); if (d > 0) coef <- coef / d
      left <- if (is.finite(deadline)) deadline - proc.time()[["elapsed"]] else Inf
      if (left <= 0) return(.free_end("unresolved", message = "the time limit ended the iteration"))
      s <- .free_solve(dirn, coef, fs, rows, integer = TRUE, timeout = left, tol = tol, certify = TRUE)
      if (s$status != "optimal") {
        return(.free_end(if (s$status == "infeasible") "unresolved" else s$status,
                         message = if (is.null(s$message)) "a program of the iteration was not solved" else s$message))
      }
      Fv <- sum(coef * s$table)                     # exact: whole numbers below 2^52
      if (Fv == 0) break                            # no table beats h / g: it is the end
      if ((dirn == "max" && Fv < 0) || (dirn == "min" && Fv > 0) ||
          !.free_held_ok(conds, s$table / n, slack)) {
        return(.free_end("unresolved", message = "a program of the iteration returned an inconsistent table"))
      }
      N <- s$table; hg <- ratio(N)
      if (iter == 10000L) return(.free_end("unresolved", message = "the iteration did not end"))
    }
    P <- N / n
    .free_end("optimal", value = hg[["h"]] / hg[["g"]], table = N, held = .free_held_values(conds, P),
              residual = 0)
  })
  .free_part(ends[[1L]], ends[[2L]], fs, integer = TRUE)
}

# Build, solve and check one program over the tables with the known margin.
# Returns list(status, table, residual, message), with `table` in mass units
# (counts, or proportions) and NULL unless it passed the checks. With
# `certify`, an optimal whole-number objective also needs the solver's bound
# within one half of the value of the returned table, which proves the optimum
# in whole numbers.
.free_solve <- function(direction, objective, fs, rows, integer, timeout, tol, certify = FALSE) {
  out <- list(status = "unresolved", table = NULL, residual = NA_real_, message = NULL)
  mod <- .free_model(direction, objective, fs, rows, integer)
  if (!is.null(mod$status)) {
    out$status <- mod$status; out$message <- mod$message
    return(out)
  }
  deadline <- if (is.finite(timeout) && timeout > 0) proc.time()[["elapsed"]] + timeout else Inf
  sol <- .free_run(mod, deadline)
  code <- if (is.null(sol$status)) NA_integer_ else as.integer(sol$status)
  if (identical(code, 8L)) {
    out$status <- "infeasible"
    return(out)
  }
  x <- sol$primal_solution
  if (is.null(x) || length(x) != mod$nv || !identical(sol$info$primal_solution_status, "Feasible")) {
    out$message <- sprintf("the solver stopped without a table (%s)",
                           if (is.null(sol$status_message)) "no status" else sol$status_message)
    return(out)
  }
  X <- matrix(0, fs$k, fs$k); X[mod$idx] <- x
  chk <- .free_check(X, fs, rows, integer, tol)
  out$residual <- chk$residual
  if (!chk$ok) {
    out$message <- chk$message
    return(out)
  }
  out$table <- chk$table
  if (!identical(code, 7L)) {
    out$message <- sprintf("the solver stopped before proving the optimum (%s)", sol$status_message)
    return(out)
  }
  if (integer && mod$has_objective) {
    val <- sum(mod$objective * chk$table[mod$idx])
    bound <- sol$info$mip_dual_bound
    ok <- !is.null(bound) && is.finite(bound)
    if (ok && certify) {
      ok <- if (direction == "max") bound <= val + 0.5 else bound >= val - 0.5
    } else if (ok) {
      ok <- abs(val - bound) <= 1e-6 * max(1, abs(bound))
    }
    if (!ok) {
      out$message <- "the value of the table found differs from the bound the solver proved"
      return(out)
    }
  }
  out$status <- "optimal"
  out
}

# The program in the solver's units, with one margin free. Variables: the
# cells of the occupied rows (column-major), then s when `cc`. Rows: one
# equality per occupied row (sum_j x_ij = r_i, or sum_j y_ij - p_i s = 0 with
# `cc`), then the added rows. Without `cc`, each added row and the objective
# lose their row effects, which add a constant because the row totals are
# fixed; a row of whole numbers stays whole, and any other row is divided by
# its largest coefficient. With `cc` the rows are homogeneous in (y, s) and are
# only scaled. Returns the model, or list(status, message) when the answer is
# settled, or cannot be represented, before the solver is called.
.free_model <- function(direction, objective, fs, rows, integer, cc = FALSE) {
  k <- fs$k; nc <- k * k; aux <- if (cc) 1L else 0L
  mass <- if (integer) fs$r else fs$p
  ri <- rep(seq_len(k), times = k)                  # row index of each cell
  idx <- which(ri %in% fs$occ)                      # cells that can be positive
  # a combination of one sign held at zero fixes its cells at zero, however
  # small their coefficients (.zero_faces() of bvd_solver.R)
  face <- .zero_faces(rows, idx, nc, aux)
  if (length(face$cells)) {
    idx <- setdiff(idx, face$cells)
    # an occupied row of the known margin with no cell left: no table
    if (!all(fs$occ %in% ri[idx])) return(list(status = "infeasible", message = NULL))
  }
  nv <- length(idx)
  span_message <- paste0("the coefficients of a side condition span more orders of magnitude ",
                         "than the solver can represent")
  effect_message <- paste0("the kernel of a held coefficient has a row effect too large for its remaining ",
                           "variation: the reduction that removes the effect cannot hold the condition to ",
                           "the accuracy of 1e-9 that the solver needs; rescale or recenter the kernel")
  acc <- 1e-9          # the accuracy to which a held row is prepared, per unit of mass
  # remove the row effects of a coefficient vector on the cells idx: the
  # smallest coefficient of each occupied row, times the row total, is a
  # constant. The subtraction is computed with its rounding error (.two_sum(),
  # bvd_frechet.R), as in .build_model() of bvd_solver.R.
  reduce <- function(v) {
    rid <- ri[idx]
    a <- vapply(fs$occ, function(i) min(v[rid == i]), numeric(1))
    d <- .two_sum(v, -a[match(rid, fs$occ)])
    list(v = d$sum, err = d$err, a = a, const = sum(a * mass[fs$occ]))
  }
  mat <- t(vapply(fs$occ, function(i) as.numeric(ri[idx] == i), numeric(nv)))
  if (cc) {
    mat <- cbind(mat, -mass[fs$occ]); lhs <- rhs <- rep(0, length(fs$occ))
  } else {
    lhs <- rhs <- mass[fs$occ]
  }
  if (!is.null(rows) && length(rows$rhs)) {
    for (h in seq_along(rows$rhs)) {
      if (h %in% face$rows) next                    # held exactly by the fixed cells
      kc <- rows$mat[h, idx]
      bound <- if (is.null(rows$err)) 0 else rows$err[h, idx]   # the error of forming the row
      if (cc && rows$rhs[h] != 0) {
        # The normalization of the change of variables, a row with a
        # right-hand side that is not zero: it is not a condition on the
        # table, and it is only scaled by its largest coefficient.
        ka <- rows$mat[h, nc + 1L]; sc <- max(abs(c(kc, ka)))
        kc <- .prepare_row(kc, rep(0, length(kc)), bound, rows$mat[h, c(idx, nc + 1L)], sc, acc)
        if (is.null(kc)) return(list(status = "unresolved", message = effect_message))
        kc <- as.vector(kc) / sc; ka <- ka / sc
        nz <- abs(c(kc, ka)); nz <- nz[nz > 0]
        if (min(nz) <= 1e-9) return(list(status = "unresolved", message = span_message))
        mat <- rbind(mat, c(kc, ka))
        lhs <- c(lhs, if (rows$dir[h] == "<=") -Inf else rows$rhs[h] / sc)
        rhs <- c(rhs, if (rows$dir[h] == ">=") Inf else rows$rhs[h] / sc)
        next
      }
      # With `cc` a held row is sum(kc * y) + ka * s {dir} 0 in y = s P, with
      # s > 0: the condition sum(kc * P) {dir} -ka on the table P. It is
      # prepared in the units of P as the other rows are, with -ka as its
      # limit, and written back in (y, s) at the end.
      lim <- if (cc) -rows$mat[h, nc + 1L] else rows$rhs[h]
      lo <- if (rows$dir[h] == "<=") -Inf else lim
      hi <- if (rows$dir[h] == ">=") Inf else lim
      lo0 <- lo; hi0 <- hi                         # the limits before the shift
      # the row effects leave the row; err is the exact rounding error of the reduction
      red <- reduce(kc); kc <- red$v; err <- red$err; lo <- lo - red$const; hi <- hi - red$const
      if (isTRUE(rows$whole[h])) {
        if (max(abs(kc)) > 1e15) return(list(status = "unresolved", message = span_message))
      } else {
        sc <- max(abs(kc))
        tot <- sum(mass[fs$occ])
        re <- if (is.null(rows$rhs_err)) 0 else rows$rhs_err[h]   # the error of the limit as written
        cap <- if (is.null(rows$cap)) Inf else rows$cap[h]        # the tolerance of the condition
        if (sc == 0) {
          # A row that is constant on every table: it holds or it does not. The
          # decision allows for the error of the shifted limits and of the
          # entries that reduced to zero (.build_model() of bvd_solver.R).
          ez <- vapply(1:2, function(j) {
            if (!is.finite(c(lo, hi)[j])) return(0)
            .shift_error(c(lo0, hi0)[j], c(lo, hi)[j], red$a, mass[fs$occ], numeric(0), numeric(0)) + re
          }, numeric(1)) + max(abs(err) + bound) * tot
          ct <- if (is.finite(cap)) cap else 1e-12   # the tolerance of the condition
          if (lo - ez[1L] > ct || hi + ez[2L] < -ct) return(list(status = "infeasible", message = NULL))
          if (lo + ez[1L] <= ct && hi - ez[2L] >= -ct) next
          return(list(status = "unresolved", message = effect_message))
        }
        # exact entries kept, noise zeroed only where it cannot matter, and the
        # shifted limits accurate to `acc` and to the tolerance of the
        # condition (.prepare_row() and .shift_ok() of bvd_solver.R, the rule
        # of .build_model()).
        kc <- .prepare_row(kc, err, bound, rows$mat[h, c(idx, if (cc) nc + 1L else NULL)], sc, acc,
                           cap = cap / tot)
        if (is.null(kc)) return(list(status = "unresolved", message = effect_message))
        ok <- .shift_ok(c(lo0, hi0), c(lo, hi), red$a, mass[fs$occ], numeric(0), numeric(0),
                        TRUE, tot, sc, acc, rhs_err = re, cap = cap)
        if (!ok) return(list(status = "unresolved", message = effect_message))
        # the limits move outward by the known error of the prepared row, so
        # that no table of the exact program is lost; an error below the
        # feasibility tolerance of the solver leaves them as they are
        # (.build_model() of bvd_solver.R)
        wd <- attr(ok, "widen") + attr(kc, "dev") * tot
        wd[wd <= 1e-11 * sc] <- 0
        # with `cc` the limit becomes the coefficient of s, which cannot move
        # outward: such a row is not solved
        if (cc && any(wd > 0)) return(list(status = "unresolved", message = effect_message))
        kc <- as.vector(kc)
        lo <- lo - wd[1L]; hi <- hi + wd[2L]
        kc <- kc / sc; lo <- lo / sc; hi <- hi / sc
        # the solver ignores entries of 1e-9 or less, so a row with a kept
        # entry that small is not solved
        nz <- abs(kc); nz <- nz[nz > 0]
        if (min(nz) <= 1e-9) return(list(status = "unresolved", message = span_message))
      }
      ka <- numeric(0)
      if (cc) {
        # back to (y, s): sum(kc * y) - limit * s {dir} 0. A coefficient of s
        # of 1e-9 or less, which the solver would ignore, is set to zero when
        # that changes the condition by less than its tolerance.
        ka <- -(if (rows$dir[h] == "<=") hi else lo)
        if (ka != 0 && abs(ka) <= 1e-9) {
          if (abs(ka) * sc > cap) return(list(status = "unresolved", message = span_message))
          ka <- 0
        }
        lo <- if (rows$dir[h] == "<=") -Inf else 0
        hi <- if (rows$dir[h] == ">=") Inf else 0
      }
      mat <- rbind(mat, c(kc, ka)); lhs <- c(lhs, lo); rhs <- c(rhs, hi)
    }
  }
  oc <- objective[idx]; oa <- if (cc) objective[nc + 1L] else numeric(0)
  whole_objective <- integer && all(oc == round(oc))
  if (!cc) {
    # the reduced entries, corrected by the exact rounding error of the
    # reduction when it is not negligible (.build_model() of bvd_solver.R)
    ro <- reduce(oc); oc <- ro$v
    if (max(abs(ro$err)) > 1e-9 * max(abs(oc))) oc <- oc + ro$err
  }
  if (!whole_objective) {
    sc <- max(abs(c(oc, oa)))
    if (sc > 0) { oc <- oc / sc; oa <- oa / sc }
  }
  list(objective = c(oc, oa), mat = mat, lhs = lhs, rhs = rhs,
       lower = rep(0, nv + aux),
       upper = c(rep(if (cc) Inf else if (integer) fs$n else 1, nv), rep(Inf, aux)),
       types = c(rep(if (integer) "I" else "C", nv), rep("C", aux)),
       maximum = (direction == "max"), idx = idx, nv = nv,
       has_objective = any(c(oc, oa) != 0))
}

# One program with up to two retries, all within the deadline (an absolute
# time of proc.time(), or Inf), as in .bvd_solve(). The time left is computed
# once before each call and passed as it is, and a call is made only while it
# is positive, so the solver never gets a time limit of zero or less.
.free_run <- function(mod, deadline) {
  left <- function() if (is.finite(deadline)) deadline - proc.time()[["elapsed"]] else Inf
  tl <- left()
  if (tl <= 0) return(list(status = NA_integer_, status_message = "the time limit was reached"))
  definite <- function(z) isTRUE(z$status %in% c(7L, 8L, 13L))
  tight <- list(mip_rel_gap = 0, mip_abs_gap = 0, primal_feasibility_tolerance = 1e-9,
                dual_feasibility_tolerance = 1e-9, mip_feasibility_tolerance = 1e-9)
  sol <- .highs_run(mod, c(tight, list(time_limit = tl)))
  if (!definite(sol) && (tl <- left()) > 0) {
    sol <- .highs_run(mod, c(tight, list(time_limit = tl, presolve = "off")))
    if (!definite(sol) && (tl <- left()) > 0) {
      sol <- .highs_run(mod, list(mip_rel_gap = 0, mip_abs_gap = 0, time_limit = tl, presolve = "off"))
    }
  }
  sol
}

# Check a returned table X (orientation of the programs, mass units) in the
# original units: cells, the known margin (exactly for counts, relative to
# each total for distributions) and the rows of whole numbers, exactly. Other
# rows are checked afterwards in the units of the coefficients
# (.free_held_ok()).
.free_check <- function(X, fs, rows, integer, tol) {
  fail <- function(msg, res) list(ok = FALSE, message = msg, residual = res, table = NULL)
  if (any(!is.finite(X))) return(fail("the solver returned a table with missing entries", NA_real_))
  if (integer) {
    off <- max(abs(X - round(X)))
    if (off > 1e-6) return(fail("the solver returned cells that are not whole numbers", off))
    X <- round(X)
    if (any(X < 0)) return(fail("the solver returned a negative cell", abs(min(X))))
    res <- max(abs(rowSums(X) - fs$r))
    if (res != 0) return(fail("the returned count table does not have the known margin", res))
    if (!is.null(rows) && length(rows$rhs)) {
      w <- which(rows$whole)
      if (length(w)) {
        lhs <- as.vector(rows$mat[w, seq_len(fs$k^2), drop = FALSE] %*% as.vector(X))
        bad <- ifelse(rows$dir[w] == "=", lhs != rows$rhs[w],
                      ifelse(rows$dir[w] == "<=", lhs > rows$rhs[w], lhs < rows$rhs[w]))
        if (any(bad)) return(fail("the returned table does not satisfy a side condition", NA_real_))
      }
    }
    return(list(ok = TRUE, message = NULL, residual = 0, table = X))
  }
  if (min(X) < -tol) return(fail("the solver returned a negative cell", abs(min(X))))
  X[X < 0] <- 0
  dev <- abs(rowSums(X) - fs$p)
  rel <- ifelse(fs$p > 0, dev / fs$p, dev)
  res <- max(rel)
  if (res > tol) {
    return(fail(paste0("the solver could not resolve the known margin to the required accuracy; ",
                       "a category may be too rare for the solver"), res))
  }
  list(ok = TRUE, message = NULL, residual = res, table = X)
}

# Does a table of proportions P (orientation of the programs) have the held
# coefficients in their limits, within `slack` (relative to the size of each
# limit)? The coefficients are computed from the table itself.
.free_held_ok <- function(conds, P, slack) {
  all(vapply(conds, function(cd) {
    v <- .free_value(cd$b, P)
    v >= cd$lower - slack * max(1, abs(cd$lower)) && v <= cd$upper + slack * max(1, abs(cd$upper))
  }, logical(1)))
}

# The values of the held coefficients at a table of proportions P.
.free_held_values <- function(conds, P) {
  v <- vapply(conds, function(cd) .free_value(cd$b, P), numeric(1))
  names(v) <- vapply(conds, function(cd) cd$b$short, character(1))
  v
}

# Were all the conditions imposed on counts in whole numbers, as recorded by
# .free_rows()? (TRUE when there is no condition.)
.free_all_exact <- function(imposed) all(vapply(imposed, function(im) isTRUE(im$exact), logical(1)))

# One end of a range.
.free_end <- function(status, value = NA_real_, table = NULL, t = NULL, held = NULL,
                      residual = NA_real_, message = NULL) {
  list(status = status, value = value, table = table, t = t, held = held, residual = residual,
       message = message)
}

# A table of the programs in the user's orientation, with the category names.
.free_user_table <- function(X, fs) .with_names(if (fs$transpose) t(X) else X, fs$m)

# One part of a bvd_bounds result from its two ends, with the fields of fixed
# margins, the tables in the user's orientation, and the free totals of each
# table (`free_lower`, `free_upper`; the column sums of the table of the
# programs).
.free_part <- function(lo, hi, fs, integer) {
  tab <- function(e) if (is.null(e$table)) NULL else .free_user_table(e$table, fs)
  free_tot <- function(e) if (is.null(e$table)) NULL else unname(colSums(e$table))
  st <- c(lo$t, hi$t)
  res <- c(lo$residual, hi$residual); res <- res[!is.na(res)]
  list(status = c(lower = lo$status, upper = hi$status),
       lower = lo$value, upper = hi$value,
       table_lower = tab(lo), table_upper = tab(hi),
       stat_lower = if (integer && length(st) == 2L) min(st) else NULL,
       stat_upper = if (integer && length(st) == 2L) max(st) else NULL,
       t_lower = lo$t, t_upper = hi$t,
       held_lower = lo$held, held_upper = hi$held,
       residual = if (length(res)) max(res) else NA_real_,
       message = unique(c(lo$message, hi$message)),
       free_lower = free_tot(lo), free_upper = free_tot(hi))
}

# Stack sets of rows (list(mat, dir, rhs, whole)); NULL entries are skipped.
.free_stack <- function(...) {
  sets <- Filter(Negate(is.null), list(...))
  if (!length(sets)) return(NULL)
  list(mat = do.call(rbind, lapply(sets, `[[`, "mat")),
       dir = unlist(lapply(sets, `[[`, "dir")),
       rhs = unlist(lapply(sets, `[[`, "rhs")),
       whole = unlist(lapply(sets, `[[`, "whole")),
       # a bound on the rounding error of forming each entry (0: the row as
       # written is exact) and whether a zero right-hand side is exact
       err = do.call(rbind, lapply(sets, function(z) if (is.null(z$err)) 0 * z$mat else z$err)),
       zero = unlist(lapply(sets, function(z) if (is.null(z$zero)) rep(TRUE, length(z$rhs)) else z$zero)),
       rhs_err = unlist(lapply(sets, function(z) if (is.null(z$rhs_err)) rep(0, length(z$rhs)) else z$rhs_err)),
       # the tolerance of each row's condition, in the units of the row
       cap = unlist(lapply(sets, function(z) if (is.null(z$cap)) rep(Inf, length(z$rhs)) else rep_len(z$cap, length(z$rhs)))))
}
