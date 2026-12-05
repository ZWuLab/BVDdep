# ==============================================================================
# File: bvd_solver.R
# Purpose: The solver layer. One function builds and solves every linear and
#   integer program of the package, and every table it returns has been
#   checked: nonnegative cells, the margins, and each added row. This file
#   also turns side conditions (a second coefficient held at a value or in an
#   interval) into rows of the program.
#
# INTERNAL FUNCTIONS (nothing here is exported):
#   - .bvd_solve()        Solve one program over tables with the given margins
#   - .build_model()      The program in the solver's units (see below)
#   - .highs_run()        One call of the solver, errors caught
#   - .check_solution()   Check a returned table in the original units
#   - .mass(), .mass_margins()  The working units of a program
#   - .conditions()       Parse `given` and `at` into condition objects
#   - .rows_probability() Rows of the conditions for probability distributions
#   - .rows_count()       Rows of the conditions for count tables
#   - .printed_stat_limits() A printed value compared in whole numbers
#   - .floor_div(), .ceil_div()  Exact division of whole numbers below 2^53
#   - .held_values(), .held_ok()  The held coefficients at a returned table
#   - .held_value()       One held coefficient, from the counts when given
#   - .bind_rows()        Stack sets of rows
#   - .zero_faces()       Conditions that fix cells at zero
#   - .two_prod()         Error-free product of two doubles (Dekker)
#   - .prepare_row()      Exact entries kept, noise zeroed only where it cannot matter
#   - .shift_ok()         Are the shifted limits of a held row accurate?
#   - .shift_error()      The rounding error of a limit shifted by row and column effects
#   - .limit_error()      A bound on the error of a held limit converted to the kernel sum
#   - .convert_limit()    A held limit in kernel units, refused when it leaves the normal range
#
# Conventions:
#   - The cells of a table are the variables, in R's column-major order, so
#     that as.vector(M) and matrix(v, r) convert between the two forms.
#   - Every program is written in "mass units": the cells sum to n when the
#     margins are counts and to 1 otherwise. A probability distribution for
#     count margins is therefore solved as a table of expected counts.
#   - The solver never sees the program as the caller wrote it. .build_model()
#     (1) drops the cells of categories with a zero total, which must be zero;
#     (2) takes out of every row and of the objective its row and column
#     effects, which change it only by a known constant because the margins
#     are fixed; and (3) divides a real-valued row or objective by its largest
#     coefficient. So the answer does not depend on the origin or the unit of
#     a kernel or of the scores. Rows of whole numbers are reduced but not
#     divided, and stay exact. Before this, a condition that holds a
#     combination of one sign at zero fixes its cells at zero (.zero_faces()).
#     The subtractions of (2) are computed with their rounding errors: an
#     entry that is known exactly (a kernel that is exact as stated, reduced
#     without rounding) is kept whatever its size, any other entry is set to
#     zero only within the roundoff of its row, and a row that the reduction
#     cannot prepare to 1e-9 leaves the program unresolved.
#   - Statuses: "optimal" (the solver proved the optimum and the table passes
#     the checks), "infeasible" (the solver proved that no table exists),
#     "unresolved" (anything else: a time limit, an indefinite solver status,
#     a table that fails a check, or a program the solver cannot represent).
#   - The solver is HiGHS, through the package highs. For whole-number
#     programs the optimality gaps are set to zero, and the value of the
#     rounded table is compared with the solver's bound.

#################### INTERNAL FUNCTIONS ####################

# Solve one program.
#   direction  "min" or "max"
#   objective  coefficients of the cells (column-major), then of any auxiliary
#              variables
#   m          margins object
#   rows       NULL or list(mat, dir, rhs, tol, raw): added rows in mass units.
#              `tol` is the allowed residual of each row in the check (0 = an
#              exact row of whole numbers). `raw` (optional, logical) marks
#              rows that are passed to the solver as written.
#   integer    TRUE for whole-number cells (count tables)
#   aux        number of auxiliary variables after the cells
#   aux_upper  upper bounds of the auxiliary variables (their lower bound is 0)
#   timeout    seconds allowed for the program, retries included; Inf or 0
#              means no limit
# Returns list(status, code, objval, table, aux, residual, message). `table` is
# in mass units and is NULL unless it passed the checks. `objval` is the
# objective as the caller wrote it, computed from the checked table.
.bvd_solve <- function(direction, objective, m, rows = NULL, integer = FALSE,
                       aux = 0L, aux_upper = rep(Inf, aux), timeout = Inf, tol = 1e-8) {
  r <- length(m$px); k <- length(m$py); nc <- r * k
  if (integer && m$type != "count") stop("Internal error: whole-number cells need count margins.")
  if (length(objective) != nc + aux) stop("Internal error: objective of the wrong length.")
  if (!is.null(rows) && is.null(rows$raw)) rows$raw <- rep(FALSE, length(rows$rhs))
  if (any(!is.finite(objective)) ||
      (!is.null(rows) && (any(!is.finite(rows$mat)) || any(is.nan(rows$rhs))))) {
    stop("The program has missing or infinite coefficients. Check the scores and the coefficient's kernel.")
  }
  if (is.null(timeout) || !is.finite(timeout) || timeout <= 0) timeout <- Inf
  out <- list(status = "unresolved", code = NA_integer_, objval = NA_real_, table = NULL,
              aux = NULL, residual = NA_real_, message = NULL)
  mod <- .build_model(direction, objective, m, rows, integer, aux, aux_upper)
  if (!is.null(mod$status)) {                 # settled, or not representable, before the solver
    out$status <- mod$status; out$message <- mod$message
    return(out)
  }
  # ---- the solver, with up to two retries that share the time budget ---------
  # The time left is computed once before each call and passed as it is; a
  # call is made only while it is positive, so the solver never gets a time
  # limit of zero or less.
  started <- proc.time()[["elapsed"]]
  left <- function() if (is.finite(timeout)) timeout - (proc.time()[["elapsed"]] - started) else Inf
  definite <- function(z) isTRUE(z$status %in% c(7L, 8L, 13L))   # optimal, infeasible, time limit
  tight <- list(mip_rel_gap = 0, mip_abs_gap = 0, primal_feasibility_tolerance = 1e-9,
                dual_feasibility_tolerance = 1e-9, mip_feasibility_tolerance = 1e-9)
  tl <- left()
  if (tl <= 0) {
    out$message <- "the time limit was reached before the solver was called"
    return(out)
  }
  sol <- .highs_run(mod, c(tight, list(time_limit = tl)))
  if (!definite(sol) && (tl <- left()) > 0) {
    # An indefinite status, such as "unbounded or infeasible" from the presolve
    # (every program here is bounded) or "unknown": run again without the
    # presolve, then with the solver's default tolerances.
    sol <- .highs_run(mod, c(tight, list(time_limit = tl, presolve = "off")))
    if (!definite(sol) && (tl <- left()) > 0) {
      sol <- .highs_run(mod, list(mip_rel_gap = 0, mip_abs_gap = 0, time_limit = tl,
                                  presolve = "off"))
    }
  }
  out$code <- if (is.null(sol$status)) NA_integer_ else as.integer(sol$status)
  if (identical(out$code, 8L)) {
    out$status <- "infeasible"
    return(out)
  }
  has_point <- !is.null(sol$primal_solution) && length(sol$primal_solution) == mod$nv + aux &&
    identical(sol$info$primal_solution_status, "Feasible")
  if (!has_point) {
    out$message <- sprintf("the solver stopped without a table (%s)",
                           if (is.null(sol$status_message)) "no status" else sol$status_message)
    return(out)
  }
  X <- matrix(0, r, k)
  X[mod$idx] <- sol$primal_solution[seq_len(mod$nv)]     # the dropped cells stay zero
  a <- if (aux > 0L) sol$primal_solution[mod$nv + seq_len(aux)] else numeric(0)
  chk <- .check_solution(X, a, m, rows, integer, tol)
  out$residual <- chk$residual
  if (!chk$ok) {
    out$message <- chk$message
    return(out)
  }
  out$table <- chk$table
  out$aux <- a
  out$objval <- sum(objective * c(as.vector(chk$table), a))
  if (!identical(out$code, 7L)) {
    out$message <- sprintf("the solver stopped before proving the optimum (%s)", sol$status_message)
    return(out)
  }
  if (integer && mod$has_objective) {
    # The table was rounded to whole numbers. Its value, in the solver's units,
    # must still equal the bound the solver proved.
    val <- sum(mod$objective[seq_len(mod$nv)] * chk$table[mod$idx]) +
      sum(mod$objective[mod$nv + seq_len(aux)] * a)
    bound <- sol$info$mip_dual_bound
    if (is.null(bound) || !is.finite(bound) || abs(val - bound) > 1e-6 * max(1, abs(bound))) {
      out$message <- "the value of the rounded table differs from the bound the solver proved"
      return(out)
    }
  }
  out$status <- "optimal"
  out
}

# The program in the solver's units. Returns list(objective, mat, lhs, rhs,
# lower, upper, types, maximum, idx, nv, has_objective), or list(status,
# message) when the answer is settled, or the program cannot be represented,
# before the solver is called.
.build_model <- function(direction, objective, m, rows, integer, aux, aux_upper) {
  r <- length(m$px); k <- length(m$py); nc <- r * k
  mm <- .mass_margins(m); tot <- .mass(m)
  occ_r <- which(mm$x > 0); occ_c <- which(mm$y > 0)
  ri <- as.vector(row(matrix(0, r, k))); ci <- as.vector(col(matrix(0, r, k)))
  idx <- which(ri %in% occ_r & ci %in% occ_c)      # cells that can be positive
  # A side condition that holds a combination with coefficients of one sign
  # at zero forces every cell with a nonzero coefficient to be zero, however
  # small that coefficient is. Those cells are fixed at zero and the row,
  # which then holds exactly on every table, is not passed to the solver.
  face <- .zero_faces(rows, idx, nc, aux)
  grid <- idx                                      # all the cells of occupied rows and columns
  if (length(face$cells)) {
    idx <- setdiff(idx, face$cells)
    # an occupied row or column with no cell left: no table has these margins
    if (!all(occ_r %in% ri[idx]) || !all(occ_c %in% ci[idx])) {
      return(list(status = "infeasible", message = NULL))
    }
  }
  nv <- length(idx)
  span_message <- paste0("the coefficients of a side condition span more orders of magnitude ",
                         "than the solver can represent; rescale the scores or the kernel")
  effect_message <- paste0("the kernel of a held coefficient has a row or column effect too large for ",
                           "its remaining variation: the reduction that removes the effect cannot hold ",
                           "the condition to the accuracy of 1e-9 that the solver needs, or to the ",
                           "tolerance of the condition; rescale or recenter the kernel")
  acc <- 1e-9          # the accuracy to which a held row is prepared, per unit of mass
  # Coefficients of the cells without their row and column effects. A term
  # a_i + b_j of a coefficient contributes sum(a * row totals) + sum(b * column
  # totals) to every table with these margins, so it is taken out and
  # returned as the constant `const`. What is left is nonnegative. Whole
  # numbers stay whole.
  # Cells fixed at zero (above) take no part: their coefficients are set aside
  # as NA, and every occupied row and column keeps at least one cell.
  # The two subtractions are computed with .two_sum(), which gives the
  # rounding error of each: the exact reduced entry is v + err, and an entry
  # with err == 0 was computed without rounding. The row and column effects
  # a and b are returned too, for the error of the shifted limits.
  reduce <- function(v) {
    M <- matrix(v[grid], length(occ_r), length(occ_c))
    M[!(grid %in% idx)] <- NA
    a <- apply(M, 1L, min, na.rm = TRUE)
    s1 <- .two_sum(M, -a)                             # M - a, row by row
    b <- apply(s1$sum, 2L, min, na.rm = TRUE)
    s2 <- .two_sum(s1$sum, -rep(b, each = nrow(M)))   # then minus b, column by column
    keep <- grid %in% idx
    list(v = as.vector(s2$sum)[keep], err = as.vector(s1$err + s2$err)[keep], a = a, b = b,
         const = sum(a * mm$x[occ_r]) + sum(b * mm$y[occ_c]))
  }
  # ---- margins: every occupied row, every occupied column but the last --------
  mrow <- lapply(occ_r, function(i) as.numeric(ri[idx] == i))
  mcol <- lapply(occ_c[-length(occ_c)], function(j) as.numeric(ci[idx] == j))
  mat <- do.call(rbind, c(mrow, mcol))
  if (is.null(mat)) mat <- matrix(0, 0L, nv)
  lhs <- rhs <- c(mm$x[occ_r], mm$y[occ_c[-length(occ_c)]])
  if (aux > 0L) mat <- cbind(mat, matrix(0, nrow(mat), aux))
  # ---- the added rows ------------------------------------------------------------
  if (!is.null(rows) && length(rows$rhs)) {
    for (h in seq_along(rows$rhs)) {
      if (h %in% face$rows) next                    # held exactly by the fixed cells
      kc <- rows$mat[h, idx]; ka <- if (aux > 0L) rows$mat[h, nc + seq_len(aux)] else numeric(0)
      lo <- if (rows$dir[h] == "<=") -Inf else rows$rhs[h]
      hi <- if (rows$dir[h] == ">=") Inf else rows$rhs[h]
      if (!rows$raw[h]) {
        whole <- rows$tol[h] == 0 && all(kc == round(kc)) && all(ka == 0)
        red <- reduce(rows$mat[h, seq_len(nc)])
        lo0 <- lo; hi0 <- hi                       # the limits before the shift
        kc <- red$v; lo <- lo - red$const; hi <- hi - red$const
        if (whole) {
          if (max(kc) > 1e15) return(list(status = "unresolved", message = span_message))
        } else {
          sc <- max(abs(kc), abs(ka))
          bound <- if (is.null(rows$err)) 0 else rows$err[h, idx]   # the error of the kernel
          re <- if (is.null(rows$rhs_err)) 0 else rows$rhs_err[h]   # the error of the limit as written
          # the tolerance of the condition, in the units of the row: a row with
          # no tolerance of its own is prepared to the solver's accuracy only
          cap <- if (!is.null(rows$cap)) rows$cap[h] else if (rows$tol[h] > 0) rows$tol[h] else Inf
          if (sc == 0) {
            # A row that is constant on every table: it holds or it does not.
            # The decision allows for the error of the shifted limits and of
            # the entries that reduced to zero; a limit that this error does
            # not decide leaves the program unresolved.
            ez <- vapply(1:2, function(j) {
              if (!is.finite(c(lo, hi)[j])) return(0)
              .shift_error(c(lo0, hi0)[j], c(lo, hi)[j], red$a, mm$x[occ_r], red$b, mm$y[occ_c]) + re
            }, numeric(1)) + max(abs(red$err) + bound) * tot
            if (lo - ez[1L] > rows$tol[h] || hi + ez[2L] < -rows$tol[h]) {
              return(list(status = "infeasible", message = NULL))
            }
            if (lo + ez[1L] <= rows$tol[h] && hi - ez[2L] >= -rows$tol[h]) next
            return(list(status = "unresolved", message = effect_message))
          }
          # (a) exact entries kept, (b) noise zeroed only where it cannot
          # matter, and the shifted limits accurate to `acc` and to the
          # tolerance of the condition (.prepare_row() and .shift_ok(), shared
          # with .free_model() of bvd_free.R)
          kc <- .prepare_row(kc, red$err, bound, rows$mat[h, c(idx, nc + seq_len(aux))], sc, acc,
                             cap = cap / tot)
          if (is.null(kc)) return(list(status = "unresolved", message = effect_message))
          ok <- .shift_ok(c(lo0, hi0), c(lo, hi), red$a, mm$x[occ_r], red$b, mm$y[occ_c],
                          all(ka == 0), tot, sc, acc, rhs_err = re, cap = cap)
          if (!ok) return(list(status = "unresolved", message = effect_message))
          # The prepared row differs from the exact one by at most dev * tot on
          # any table, and each shifted limit by at most its error. The limits
          # move outward by these, so that the prepared program admits every
          # table of the exact one; the table returned is then checked against
          # the row as written (.check_solution()). An error of at most 1e-11
          # of the largest coefficient is a hundredth of the feasibility
          # tolerance of the solver (1e-9), which admits such a table already:
          # the limits then stay as they are, and the program of an ordinary
          # input, whose errors are near 1e-16, is unchanged.
          wd <- attr(ok, "widen") + attr(kc, "dev") * tot
          wd[wd <= 1e-11 * sc] <- 0
          kc <- as.vector(kc)
          lo <- lo - wd[1L]; hi <- hi + wd[2L]
          kc <- kc / sc; ka <- ka / sc; lo <- lo / sc; hi <- hi / sc
          # The solver ignores entries of 1e-9 or less, so a row with a kept
          # entry that small is not solved.
          nz <- abs(c(kc, ka)); nz <- nz[nz > 0]
          if (min(nz) <= 1e-9) return(list(status = "unresolved", message = span_message))
        }
      }
      mat <- rbind(mat, c(kc, ka)); lhs <- c(lhs, lo); rhs <- c(rhs, hi)
    }
  }
  # ---- the objective ---------------------------------------------------------------
  oa <- if (aux > 0L) objective[nc + seq_len(aux)] else numeric(0)
  whole_objective <- integer && all(objective[idx] == round(objective[idx])) && all(oa == 0)
  ro <- reduce(objective[seq_len(nc)]); oc <- ro$v
  # The exact reduced entry is v + err (reduce()). Where the reduction
  # rounded by more than the accuracy of the solver, the entries are
  # corrected, so that a large row or column effect of the kernel does not
  # change the objective. Smaller errors leave the entries as they are.
  if (max(abs(ro$err)) > 1e-9 * max(abs(oc))) oc <- oc + ro$err
  if (!whole_objective) {
    sc <- max(abs(oc), abs(oa))
    if (sc > 0) { oc <- oc / sc; oa <- oa / sc }
  }
  list(objective = c(oc, oa), mat = mat, lhs = lhs, rhs = rhs,
       lower = rep(0, nv + aux), upper = c(rep(tot, nv), aux_upper),
       types = c(rep(if (integer) "I" else "C", nv), rep("C", aux)),
       maximum = (direction == "max"), idx = idx, nv = nv,
       has_objective = any(c(oc, oa) != 0))
}

# One call of the solver on a built model. An error of the solver (for
# example a coefficient it refuses) is returned as an indefinite status, so
# that the caller reports "unresolved" and keeps whatever else it computed.
.highs_run <- function(mod, options) {
  if (!is.finite(options$time_limit)) options$time_limit <- NULL
  ctrl <- do.call(highs::highs_control,
                  c(list(threads = 1L, log_to_console = FALSE, random_seed = 1L), options))
  tryCatch(
    suppressWarnings(highs::highs_solve(L = mod$objective, lower = mod$lower, upper = mod$upper,
                                        A = mod$mat, lhs = mod$lhs, rhs = mod$rhs,
                                        types = mod$types, maximum = mod$maximum,
                                        control = ctrl)),
    error = function(e) list(status = NA_integer_,
                             status_message = paste("solver error:", conditionMessage(e))))
}

# Total mass of the working units.
.mass <- function(m) if (m$type == "count") m$n else 1

# The two margins in mass units. For counts these are the whole-number counts
# as entered, never n times a proportion, which is not exactly whole.
.mass_margins <- function(m) {
  if (m$type == "count") list(x = m$count_x, y = m$count_y) else list(x = m$px, y = m$py)
}

# Check a returned table (mass units), against the rows as the caller wrote
# them. For whole-number cells the distance to the nearest whole number is
# tested before rounding, and the rounded table is then checked exactly. For
# a distribution each margin is checked relative to its own size, so that a
# rare category is not lost in an absolute tolerance.
.check_solution <- function(X, a, m, rows, integer, tol) {
  tot <- .mass(m)
  mm <- .mass_margins(m)
  ax <- mm$x; ay <- mm$y
  fail <- function(msg, res) list(ok = FALSE, message = msg, residual = res, table = NULL)
  if (any(!is.finite(X))) return(fail("the solver returned a table with missing entries", NA_real_))
  if (integer) {
    off <- max(abs(X - round(X)))
    if (off > 1e-6) return(fail("the solver returned cells that are not whole numbers", off))
    X <- round(X)
    if (any(X < 0)) return(fail("the solver returned a negative cell", abs(min(X))))
    res <- max(abs(rowSums(X) - ax), abs(colSums(X) - ay))
    if (res != 0) return(fail("the returned count table does not have the margins", res))
  } else {
    if (min(X) < -tol * tot) return(fail("the solver returned a negative cell", abs(min(X))))
    X[X < 0] <- 0
    dev <- c(abs(rowSums(X) - ax), abs(colSums(X) - ay))
    ref <- c(ax, ay)
    rel <- ifelse(ref > 0, dev / ref, dev / tot)
    res <- max(rel)
    if (res > tol) {
      return(fail(paste0("the solver could not resolve the margins to the required accuracy; ",
                         "a category may be too rare for the solver"), res))
    }
  }
  if (!is.null(rows) && length(rows$rhs)) {
    lhs <- as.vector(rows$mat %*% c(as.vector(X), a))
    gap <- ifelse(rows$dir == "=", abs(lhs - rows$rhs),
                  ifelse(rows$dir == "<=", pmax(lhs - rows$rhs, 0), pmax(rows$rhs - lhs, 0)))
    # a row of whole numbers is checked exactly; any other row within its own
    # tolerance, plus the roundoff of summing its terms
    allow <- rows$tol + ifelse(rows$tol > 0, 1e-12 * as.vector(abs(rows$mat) %*% c(as.vector(abs(X)), abs(a))), 0)
    if (any(gap > allow)) {
      return(fail("the returned table does not satisfy a side condition", max(gap)))
    }
    res <- max(res, max(gap / pmax(1, abs(rows$rhs))))
  }
  list(ok = TRUE, message = NULL, residual = res, table = X)
}

# Stack sets of rows; NULL entries are skipped.
.bind_rows <- function(...) {
  sets <- Filter(Negate(is.null), list(...))
  if (!length(sets)) return(NULL)
  for (j in seq_along(sets)) {
    if (is.null(sets[[j]]$raw)) sets[[j]]$raw <- rep(FALSE, length(sets[[j]]$rhs))
    if (is.null(sets[[j]]$zero)) sets[[j]]$zero <- rep(TRUE, length(sets[[j]]$rhs))
    if (is.null(sets[[j]]$err)) sets[[j]]$err <- 0 * sets[[j]]$mat           # an exact row
    if (is.null(sets[[j]]$rhs_err)) sets[[j]]$rhs_err <- rep(0, length(sets[[j]]$rhs))
    # the tolerance of the row's condition, to which the row is prepared: its
    # own `tol` unless the set states another (the half-width of a band)
    if (is.null(sets[[j]]$cap)) sets[[j]]$cap <- ifelse(sets[[j]]$tol > 0, sets[[j]]$tol, Inf)
  }
  list(mat = do.call(rbind, lapply(sets, `[[`, "mat")),
       dir = unlist(lapply(sets, `[[`, "dir")),
       rhs = unlist(lapply(sets, `[[`, "rhs")),
       tol = unlist(lapply(sets, `[[`, "tol")),
       raw = unlist(lapply(sets, `[[`, "raw")),
       zero = unlist(lapply(sets, `[[`, "zero")),
       err = do.call(rbind, lapply(sets, `[[`, "err")),
       rhs_err = unlist(lapply(sets, `[[`, "rhs_err")),
       cap = unlist(lapply(sets, `[[`, "cap")))
}

# The error-free product of two doubles (Dekker's algorithm, with Veltkamp's
# split into halves of 26 bits): prod + err equals a * b exactly, with prod
# the rounded product, provided nothing overflows or underflows. Elementwise.
# A non-finite `err` (a factor beyond about 2^996) means the error is unknown.
.two_prod <- function(a, b) {
  p <- a * b
  split <- function(x) {
    cc <- 134217729 * x                          # 2^27 + 1
    hi <- cc - (cc - x)
    list(hi = hi, lo = x - hi)
  }
  A <- split(a); B <- split(b)
  list(prod = p, err = ((A$hi * B$hi - p) + A$hi * B$lo + A$lo * B$hi) + A$lo * B$lo)
}

# The rule for a held row whose row (and column) effects were removed, shared
# by .build_model() and .free_model() of bvd_free.R. `kc` are the reduced
# coefficients before scaling, `err` the exact rounding error of each (the
# exact entry is kc + err) and `bound` a bound on any further error from the
# formation of the row (0 when the row as written is exact), `v` the
# coefficients of the row as written and `sc` the largest |reduced
# coefficient|. (a) An entry with err == 0 and bound == 0 is exactly the
# mathematical entry (the kernel as the user stated it, reduced without
# rounding) and is kept, however small: it can decide which tables meet the
# condition. A kernel that the package computes with rounding (the
# correlations, for example) has bound > 0 (`G_err` of .bind()), so a
# mathematically zero entry that comes out as a tiny number is noise. (b) An entry that may have rounded and is within 64 units of the
# last place of the largest coefficient as written is noise and is set to
# zero. The prepared row then differs from the exact one by at most `dev` per
# entry (the exact value of a zeroed entry, the error of a kept one), which
# moves the row, per unit of mass and in its scaled units, by at most
# max(dev) / sc; that must stay within `acc`, or the reduction lost the row's
# digits. It must also stay within `cap`, the tolerance of the condition per
# unit of mass in the units of the row as written: the solver's accuracy `acc`
# is relative to the largest coefficient, and a deviation that is small on that
# scale can still decide which tables have the condition when another condition
# fixes the large terms. Returns the prepared kc, with the attribute "dev" (the
# largest deviation per unit of mass, 0 when there is none), or NULL for a row
# that cannot be prepared.
.prepare_row <- function(kc, err, bound, v, sc, acc = 1e-9, cap = Inf) {
  bound <- rep_len(bound, length(kc))
  thr <- 64 * .Machine$double.eps * max(abs(v))
  noisy <- err != 0 | bound > 0
  zeroed <- noisy & abs(kc) <= thr
  dev <- c(abs(kc[zeroed] + err[zeroed]) + bound[zeroed], abs(err[noisy & !zeroed]) + bound[noisy & !zeroed])
  worst <- if (length(dev)) max(dev) else 0
  if (worst > acc * sc || worst > cap) return(NULL)
  kc[zeroed] <- 0
  attr(kc, "dev") <- worst
  kc
}

# Are the limits of a held row accurate after the shift by its row and column
# effects? `lim0` are the limits as written and `lim` the shifted ones as
# computed (lim0 - sum(a * x) - sum(b * y)). The error of each finite shifted
# limit (.shift_error()), plus `rhs_err`, a bound on the error of the limit as
# written against the condition as given (.limit_error()), must stay within
# acc * sc * tot, that is
# `acc` per unit of mass in the units of the reduced row, unless the limit is
# decided whatever the error: with no auxiliary coefficient (`plain`), the
# reduced row lies in [0, tot * sc], so a limit below 0 or above tot * sc by
# more than its error holds on every table or on none.
# The error must also stay within `cap`, the tolerance of the condition in the
# units of the row as written (see .prepare_row()). The value is TRUE or FALSE,
# and a TRUE carries the attribute "widen": for each limit, the error by which
# the caller moves it outward, so that no table of the exact program is lost
# (0 for an infinite limit and for a decided one).
.shift_ok <- function(lim0, lim, a, x, b, y, plain, tot, sc, acc = 1e-9, rhs_err = 0, cap = Inf) {
  widen <- numeric(length(lim))
  for (j in seq_along(lim)) {
    if (!is.finite(lim[j])) next
    e <- .shift_error(lim0[j], lim[j], a, x, b, y) + rhs_err   # with the error of the limit as written
    decided <- plain && (lim[j] + e < 0 || lim[j] - e > tot * sc)
    if (!decided && (e > acc * sc * tot || e > cap)) return(FALSE)
    if (!decided) widen[j] <- e
  }
  structure(TRUE, widen = widen)
}

# The rounding error of a shifted limit. `lim` is a limit as written, and
# `shifted` its value lim - sum(a * x) - sum(b * y) as computed in double
# precision, for the row effects a, the column effects b and the margins x
# and y. Each product enters as its two error-free parts (.two_prod()), so
# that the exact error is the exact sum S of the 2 (length(a) + length(b)) + 2
# terms. That sum is computed by compensated summation (the algorithm Sum2 of
# Ogita, Rump and Oishi, 2005, SIAM J. Sci. Comput. 26(6), 1955-1988). Each
# addition is made with its rounding error (.two_sum()), which leaves the
# exact sum unchanged, so the only rounding is in the plain summation of the
# m - 1 error terms, each at most u times a partial sum, and in the last
# addition. This gives |s - S| <= u |S| + gamma_m^2 sum |terms| with
# gamma_m = m u / (1 - m u), for m terms and u = eps / 2. (The bound is
# derived here from these two facts; its form in the cited paper was not
# checked against the paper's text.) Returned is |s| (1 + 2 u) + gamma_m^2 sum |terms|, an upper bound
# on |S| (to first order in u), in O(m) operations; Inf when a product or a
# sum overflows.
.shift_error <- function(lim, shifted, a, x, b, y) {
  pa <- .two_prod(a, x); pb <- .two_prod(b, y)
  terms <- c(lim, -shifted, -pa$prod, -pa$err, -pb$prod, -pb$err)
  terms <- terms[terms != 0]
  if (!length(terms)) return(0)
  if (any(!is.finite(terms))) return(Inf)
  sm <- 0; cp <- 0                               # the running sum and its compensation
  for (t in terms) {
    z <- sm + t; bb <- z - sm
    cp <- cp + ((sm - (z - bb)) + (t - bb))      # the exact error of z = sm + t (.two_sum())
    sm <- z
  }
  u <- .Machine$double.eps / 2; mm <- length(terms); g <- mm * u / (1 - mm * u)
  v <- abs(sm + cp) * (1 + 2 * u) + g^2 * sum(abs(terms))
  if (is.finite(v)) v else Inf
}

# A bound on the error of a held limit converted to the kernel sum,
# tot * ((v - A) / B), against the exact value tot * (v - A0) / B0 of the
# condition as given, where A carries at most `A_err` and B a relative error at
# most `B_rel` (both 0 when exact). Each step is checked for rounding: the
# difference v - A (.two_sum()), the quotient q (exact when q B equals v - A
# without rounding, .two_prod(); otherwise within u |q|) and the product with
# tot (.two_prod()). Zero for a limit that is converted exactly. With
# `scale_first` the bound is for the other order of the operations,
# (tot * (v - A)) / B, which .convert_limit() uses when it is given a scale.
.limit_error <- function(v, A, B, A_err = 0, B_rel = 0, tot = 1, scale_first = FALSE) {
  u <- .Machine$double.eps / 2
  out <- numeric(length(v))
  for (j in seq_along(v)) {
    if (!is.finite(v[j])) next
    d <- .two_sum(v[j], -A)
    if (scale_first) {
      # the order of .convert_limit() with a scale: (tot * (v - A)) / B
      tm <- .two_prod(tot, d$sum); q <- tm$prod / B
      tq <- .two_prod(q, B)
      eq <- if (isTRUE(tq$prod == tm$prod && tq$err == 0)) 0 else u * abs(q)
      out[j] <- (tot * (abs(d$err) + A_err) + abs(tm$err)) / abs(B) + eq + abs(q) * B_rel
      next
    }
    q <- d$sum / B
    tq <- .two_prod(q, B)
    eq <- if (isTRUE(tq$prod == d$sum && tq$err == 0)) 0 else u * abs(q)
    tr <- .two_prod(tot, q)
    out[j] <- tot * (abs(d$err) + A_err) / abs(B) + tot * eq + abs(tr$err) + tot * abs(q) * B_rel
  }
  out[!is.finite(out)] <- Inf
  out
}

# A held limit v of a coefficient A + B * (kernel sum) converted to the kernel
# sum, scale * (v - A) / B (scale = n for the statistic of a count table, 1
# otherwise), in the order of operations of the callers. An infinite v gives
# an infinite limit. For a finite v away from the intercept A, a result of
# zero, a subnormal result or an infinite one means that double precision
# cannot hold the converted limit (the kernel or the slope B is too small or
# too large), and the call stops rather than treat the limit as an exact zero
# or lose its digits.
.convert_limit <- function(v, A, B, label, scale = 1) {
  out <- scale * (v - A) / B
  bad <- is.finite(v) & v != A & (out == 0 | !is.finite(out) | abs(out) < .Machine$double.xmin)
  if (any(bad)) {
    stop(sprintf(paste0("The value %s held for \"%s\" cannot be converted to the units of its kernel in ",
                        "double precision: it becomes %s, because the kernel or its slope is too small or ",
                        "too large. Rescale the kernel and its affine constants together (for example, ",
                        "multiply g by a power of two and divide beta by the same power)."),
                 format(v[bad][1L], digits = 17), label, format(out[bad][1L], digits = 17)), call. = FALSE)
  }
  out
}

# Side conditions that hold a combination of one sign at zero. For each row
# as the caller wrote it (rows marked `raw` are left alone), with coefficients
# kc on the cells idx that can be positive and no auxiliary coefficient: if
# every kc >= 0 and the row requires sum(kc * x) <= 0 (an upper limit of
# exactly 0), each cell with kc > 0 is zero on every table that meets it; the
# same with the signs reversed for a lower limit of exactly 0. Returns
# list(cells, rows): the cells fixed at zero and the rows that they settle.
# The rule is applied only where the zero and the signs are established
# exactly: a row whose field `zero` is FALSE is left alone. .rows_probability()
# sets it FALSE when a zero limit is not the exact zero of the condition as
# given (an intercept A that rounded, or an observed sum that underflowed),
# and .rows_count() for the rows of a band. The signs are those of the
# kernels as bound (.bind()), whose entries carry the exact sign of the
# coefficient as given: G0 - c0 and 1 - w are differences, whose sign
# rounding never changes. The other rows (the whole-number rows of count
# tables, and the homogeneous rows of bvd_free.R, whose right-hand side is
# exactly 0 by construction) default to TRUE.
.zero_faces <- function(rows, idx, nc, aux) {
  out <- list(cells = integer(0), rows = integer(0))
  if (is.null(rows) || !length(rows$rhs)) return(out)
  raw <- if (is.null(rows$raw)) rep(FALSE, length(rows$rhs)) else rows$raw
  zero_ok <- if (is.null(rows$zero)) rep(TRUE, length(rows$rhs)) else rows$zero
  for (h in seq_along(rows$rhs)) {
    if (raw[h] || !isTRUE(zero_ok[h])) next
    kc <- rows$mat[h, idx]
    if (aux > 0L && any(rows$mat[h, nc + seq_len(aux)] != 0)) next
    if (!any(kc != 0)) next
    up0 <- rows$dir[h] %in% c("<=", "=") && rows$rhs[h] == 0     # upper limit 0
    lo0 <- rows$dir[h] %in% c(">=", "=") && rows$rhs[h] == 0     # lower limit 0
    if ((up0 && all(kc >= 0)) || (lo0 && all(kc <= 0))) {
      out$cells <- union(out$cells, idx[kc != 0]); out$rows <- c(out$rows, h)
    }
  }
  out
}

# ---- side conditions ---------------------------------------------------------

# Parse `given` and `at`. Each condition is a list with the bound measure `b`,
# its `kind` ("observed", "value" or "interval"), and its limits `lower` and
# `upper` in coefficient units. For "observed", `P` holds the observed
# proportions and `N` the observed counts when the table is a count table. A
# printed value (bvd_printed()) is an "interval" that also keeps the object as
# `printed`, for the comparison in whole numbers. `bind` binds a measure to the
# margins: .bind() for fixed margins, the binding of bvd_free.R otherwise.
.conditions <- function(m, given, at, bind = .bind) {
  if (is.null(given)) {
    if (!is.null(at)) stop("`at` was given without `given`.")
    return(list())
  }
  if (inherits(given, "bvd_measure")) {
    given <- list(given)                    # one measure object (itself a list)
  } else if (is.character(given)) {
    given <- as.list(given)                 # one or several short names
  }
  if (!is.list(given)) stop("`given` must be a coefficient or a list of coefficients.")
  # Kendall's tau is not linear in the table, so it cannot be held (bvd_tau.R)
  if (.any_tau(given)) .tau_refuse("given")
  K <- length(given)
  if (is.null(at)) {
    at <- vector("list", K)
  } else {
    # one printed value is itself a list: recognize it before the lists
    if (inherits(at, "bvd_printed")) at <- list(at)
    if (!is.list(at)) at <- if (K == 1L) list(at) else as.list(at)
    if (length(at) != K) {
      stop(sprintf("`given` names %d coefficient%s but `at` has %d entr%s.", K,
                   if (K == 1L) "" else "s", length(at), if (length(at) == 1L) "y" else "ies"))
    }
  }
  lapply(seq_len(K), function(j) {
    b <- bind(given[[j]], m)
    v <- at[[j]]
    if (is.null(v)) {
      # held at its value in the table: there must be a table
      if (is.null(m$observed)) {
        stop(sprintf(paste0("\"%s\" has no value in `at`, so it would be held at its value in the ",
                            "table, but `x` holds only margins. Give its value in `at`."), b$label))
      }
      P <- m$observed / sum(m$observed)
      # a kappa of a count table with whole-number weights: from the counts
      # (.value_count() of bvd_measures.R), as every later check computes it
      val <- if (m$type == "count" && !is.null(b$kappa_Dn)) {
        .value_count(b, m$observed, sum(m$observed))
      } else .value(b, P)
      return(list(b = b, kind = "observed", lower = val, upper = val, P = P,
                  N = if (m$type == "count") m$observed else NULL))
    }
    if (inherits(v, "bvd_printed")) {
      return(list(b = b, kind = "interval", lower = v$lower, upper = v$upper, printed = v))
    }
    if (!is.numeric(v) || !length(v) %in% c(1L, 2L) || any(is.na(v))) {
      stop(sprintf("The entry of `at` for \"%s\" must be one number, c(lower, upper) or bvd_printed().", b$label))
    }
    if (length(v) == 1L) {
      if (!is.finite(v)) stop(sprintf("The value of \"%s\" in `at` must be finite.", b$label))
      return(list(b = b, kind = "value", lower = v, upper = v))
    }
    if (v[1L] > v[2L]) stop(sprintf("The interval for \"%s\" has its lower limit above its upper limit.", b$label))
    if (!is.finite(v[1L]) && !is.finite(v[2L])) {
      stop(sprintf("The interval for \"%s\" has no finite limit.", b$label))
    }
    list(b = b, kind = "interval", lower = v[1L], upper = v[2L])
  })
}

# Rows of the conditions for probability distributions, in mass units, on the
# kernel G. A coefficient limit v becomes the kernel-sum limit (v - A) / B, and
# the two limits exchange when B < 0. `tol` is in coefficient units. The field
# `zero` of a row is FALSE when its right-hand side is zero but the condition
# as given is not established to be exactly zero there (.zero_faces()): for a
# stated limit, the intercept A must be exact (`A_exact` of the binding), and
# the conversion (.convert_limit()) gives zero only at v == A; for an observed
# value, every occupied cell of the table must have a zero kernel entry.
.rows_probability <- function(conds, m, aux = 0L, tol = 1e-8) {
  if (!length(conds)) return(NULL)
  tot <- .mass(m)
  sets <- lapply(conds, function(cd) {
    b <- cd$b
    g <- c(as.vector(b$G), rep(0, aux))
    ge <- c(if (is.null(b$G_err)) rep(0, length(b$G)) else as.vector(b$G_err), rep(0, aux))   # kernel error
    # the signs of the kernel are established where an entry is exact or
    # larger than its error bound, which the one-sign rule needs
    signs <- all(abs(b$G) > ge[seq_along(b$G)] | ge[seq_along(b$G)] == 0)
    slack <- tot * tol / abs(b$B)
    if (cd$kind == "observed") {
      rhs <- tot * sum(b$G * cd$P)
      re <- tot * ((length(b$G) + 1) * (.Machine$double.eps / 2) * sum(abs(b$G) * cd$P) +
                     sum(matrix(ge[seq_along(b$G)], nrow(b$G)) * cd$P))
      return(list(mat = matrix(g, 1L), dir = "=", rhs = rhs, tol = slack, err = matrix(ge, 1L), rhs_err = re,
                  zero = signs && (rhs != 0 || all(b$G[cd$P > 0] == 0))))
    }
    lim <- sort(.convert_limit(c(cd$lower, cd$upper), b$A, b$B, b$label))   # sorted: handles B < 0
    re <- .limit_error(c(cd$lower, cd$upper), b$A, b$B, if (is.null(b$A_err)) 0 else b$A_err,
                       if (is.null(b$B_rel)) 0 else b$B_rel, tot)
    if (b$B < 0) re <- rev(re)                                 # in the order of the sorted limits
    exact_zero <- signs & (lim != 0 | !isFALSE(b$A_exact))
    if (cd$kind == "value") {
      return(list(mat = matrix(g, 1L), dir = "=", rhs = tot * lim[1L], tol = slack, err = matrix(ge, 1L),
                  rhs_err = re[1L], zero = exact_zero[1L]))
    }
    keep <- is.finite(lim)
    list(mat = matrix(rep(g, sum(keep)), sum(keep), byrow = TRUE),
         dir = c(">=", "<=")[keep], rhs = tot * lim[keep], tol = rep(slack, sum(keep)),
         err = matrix(rep(ge, sum(keep)), sum(keep), byrow = TRUE), rhs_err = re[keep],
         zero = exact_zero[keep])
  })
  do.call(.bind_rows, sets)
}

# Rows of the conditions for count tables. Where the measure has a
# whole-number statistic S, the condition is imposed on T = sum(S * N)
# exactly. Returns list(rows, infeasible, notes, imposed). `infeasible` is TRUE
# when a stated value or an interval contains no value that the statistic can
# take. `imposed` records, per condition, what was imposed: the limits of the
# statistic in its displayed units, or the band of a real-valued kernel, and
# `exact`: TRUE when the tables admitted are decided in whole numbers with no
# allowance (an observed statistic, or a printed value compared in whole
# numbers), FALSE when a limit given as a number was converted in double
# precision with an allowance for roundoff, or a real-valued kernel was held
# within a band.
.rows_count <- function(conds, m, aux = 0L, tol = 1e-8) {
  if (!length(conds)) {
    return(list(rows = NULL, infeasible = FALSE, notes = character(0), imposed = list()))
  }
  n <- m$n
  notes <- character(0); infeasible <- FALSE
  imposed <- vector("list", length(conds))
  shown <- function(b, t) .stat_shown(b, m, t)            # the statistic as displayed
  sets <- lapply(seq_along(conds), function(j) {
    cd <- conds[[j]]; b <- cd$b
    if (!is.null(b$S)) {
      s <- c(as.vector(b$S), rep(0, aux))
      if (cd$kind == "observed") {
        t0 <- round(sum(b$S * cd$N))
        imposed[[j]] <<- list(stat = sort(shown(b, c(t0, t0))), exact = TRUE)
        return(list(mat = matrix(s, 1L), dir = "=", rhs = t0, tol = 0))
      }
      # A printed value, compared with the coefficient in whole numbers
      pl <- if (!is.null(cd$printed)) .printed_stat_limits(b, m, cd$printed) else NULL
      if (!is.null(pl)) {
        if (pl[1L] > pl[2L]) {
          notes <<- c(notes, sprintf(
            "No table of counts of %s subjects has %s in the interval of the printed value \"%s\".",
            format(n), b$label, cd$printed$text))
          infeasible <<- TRUE
          imposed[[j]] <<- list(exact = TRUE)
          return(NULL)
        }
        imposed[[j]] <<- list(stat = sort(shown(b, pl)), exact = TRUE)
        return(list(mat = matrix(rep(s, 2L), 2L, byrow = TRUE), dir = c(">=", "<="),
                    rhs = pl, tol = c(0, 0)))
      }
      # coefficient v  <->  statistic T(v) = n * (v - SA) / SB. The allowance
      # covers the roundoff of this conversion and nothing else.
      # For a kappa whose smallest disagreement weight alpha is not zero, SA =
      # A - B wa is far larger than the coefficient when the chance term is
      # small, and v - SA loses the digits of v. The conversion then goes
      # through the total sum(Dn * N) = n alpha + T, whose offset n alpha is a
      # whole number held exactly: T(v) = n (v - A) / SB - n alpha.
      wf <- b$whole_form
      shift <- if (!is.null(wf) && identical(wf$kind, "kappa") && wf$alpha != 0) n * wf$alpha else 0
      A0 <- if (shift != 0) b$A else b$SA
      conv <- function(v) .convert_limit(v, A0, b$SB, b$label, n) - shift
      slack <- function(v) 64 * .Machine$double.eps * (n * (abs(v) + abs(A0)) / abs(b$SB) + abs(shift))
      lim <- c(conv(cd$lower), conv(cd$upper)); eps <- c(slack(cd$lower), slack(cd$upper))
      if (lim[1L] > lim[2L]) { lim <- rev(lim); eps <- rev(eps) }
      if (cd$kind == "value") {
        tv <- lim[1L]
        if (abs(tv - round(tv)) > eps[1L]) {
          near <- c(floor(tv), ceiling(tv))
          notes <<- c(notes, sprintf(
            paste0("No table of counts of %s subjects has %s exactly equal to %s: that needs the %s ",
                   "to be %s, which is not a whole number. The nearest whole numbers, %s and %s, ",
                   "correspond to %s and %s (a table with either may or may not exist). For a ",
                   "rounded value, give an interval."),
            format(n), b$label, format(cd$lower, digits = 10), b$stat_label,
            format(shown(b, tv), digits = 10), format(min(shown(b, near))), format(max(shown(b, near))),
            format(min(.value_stat(b, near, n)), digits = 6),
            format(max(.value_stat(b, near, n)), digits = 6)))
          infeasible <<- TRUE
          imposed[[j]] <<- list(exact = FALSE)
          return(NULL)
        }
        imposed[[j]] <<- list(stat = rep(shown(b, round(tv)), 2L), exact = FALSE)
        return(list(mat = matrix(s, 1L), dir = "=", rhs = round(tv), tol = 0))
      }
      lo <- if (is.finite(lim[1L])) ceiling(lim[1L] - eps[1L]) else -Inf
      hi <- if (is.finite(lim[2L])) floor(lim[2L] + eps[2L]) else Inf
      if (lo > hi) {
        notes <<- c(notes, sprintf(
          "No table of counts of %s subjects has %s in the interval given: the %s would have to lie strictly between %s and %s.",
          format(n), b$label, b$stat_label, format(min(shown(b, c(lo, hi)))),
          format(max(shown(b, c(lo, hi))))))
        infeasible <<- TRUE
        imposed[[j]] <<- list(exact = FALSE)
        return(NULL)
      }
      imposed[[j]] <<- list(stat = sort(shown(b, c(lo, hi))), exact = FALSE)
      keep <- is.finite(c(lo, hi))
      return(list(mat = matrix(rep(s, sum(keep)), sum(keep), byrow = TRUE),
                  dir = c(">=", "<=")[keep], rhs = c(lo, hi)[keep], tol = rep(0, sum(keep))))
    }
    # No whole-number statistic: impose the kernel sum within tol in coefficient units.
    g <- c(as.vector(b$G), rep(0, aux))
    slack <- n * tol / abs(b$B)
    imposed[[j]] <<- list(band = c(cd$lower - tol, cd$upper + tol), exact = FALSE)
    # The limits of a band are computed with an allowance, so a limit that
    # comes out as zero is not an exact zero of the condition (`zero` FALSE).
    # The rows carry the error bound of the kernel (`err`) and of each band
    # limit (`rhs_err`): the rounding of the kernel sum or of the converted
    # limit, and of the addition of the half-width. It is far inside the band
    # for an ordinary kernel, and it exceeds the band (`cap`, the half-width)
    # when the kernel sum is so large that double precision cannot hold it to
    # `tol`; the program is then unresolved (.build_model()).
    ge <- c(if (is.null(b$G_err)) rep(0, length(b$G)) else as.vector(b$G_err), rep(0, aux))
    u <- .Machine$double.eps / 2
    if (cd$kind == "observed") {
      t0 <- sum(b$G * cd$N)
      re <- (length(b$G) + 1) * u * sum(abs(b$G) * cd$N) +
        sum(matrix(ge[seq_along(b$G)], nrow(b$G)) * cd$N) + u * (abs(t0) + slack)
      return(list(mat = matrix(rep(g, 2L), 2L, byrow = TRUE), dir = c(">=", "<="),
                  rhs = c(t0 - slack, t0 + slack), tol = rep(slack * 1e-3, 2L),
                  err = matrix(rep(ge, 2L), 2L, byrow = TRUE), zero = c(FALSE, FALSE),
                  rhs_err = rep(re, 2L), cap = rep(slack, 2L)))
    }
    lim <- .convert_limit(c(cd$lower, cd$upper), b$A, b$B, b$label, n)
    re <- .limit_error(c(cd$lower, cd$upper), b$A, b$B, if (is.null(b$A_err)) 0 else b$A_err,
                       if (is.null(b$B_rel)) 0 else b$B_rel, n, scale_first = TRUE)
    if (b$B < 0) re <- rev(re)                                 # in the order of the sorted limits
    lim <- sort(lim)
    re <- ifelse(is.finite(lim), re + u * (abs(lim) + slack), 0)   # an infinite limit has no error
    lim <- c(lim[1L] - slack, lim[2L] + slack)
    keep <- is.finite(lim)
    list(mat = matrix(rep(g, sum(keep)), sum(keep), byrow = TRUE),
         dir = c(">=", "<=")[keep], rhs = lim[keep], tol = rep(slack * 1e-3, sum(keep)),
         err = matrix(rep(ge, sum(keep)), sum(keep), byrow = TRUE), zero = rep(FALSE, sum(keep)),
         rhs_err = re[keep], cap = rep(slack, sum(keep)))
  })
  list(rows = do.call(.bind_rows, sets), infeasible = infeasible, notes = notes, imposed = imposed)
}

# A printed value held on count tables, compared with the coefficient in whole
# numbers. Returns the limits c(lo, hi) of the reduced statistic T = sum(S * N)
# that the printed interval [L / D, U / D] admits, or NULL when the measure has
# no such comparison or a term could reach 2^53 (the caller then uses the
# conversion in double precision).
#   Agreement ("share"): the coefficient is T / n, and T / n >= L / D <=>
#     T >= ceiling(L n / D); T / n <= U / D <=> T <= floor(U n / D).
#   Kappa: with whole-number disagreement weights Dn = den * D (D = 1 - w), the
#     row totals r and the column totals c, write Sd = sum(Dn * N) and
#     E = sum(Dn * outer(r, c)). Then kappa = (E - n Sd) / E, for any common
#     denominator den > 0. For a limit L / D with D > 0 and E > 0,
#       kappa >= L / D  <=>  D (E - n Sd) >= L E  <=>  Sd <= E (D - L) / (n D),
#       kappa <= U / D  <=>  Sd >= E (D - U) / (n D);
#     for E < 0 both inequalities reverse. Sd = n alpha + T converts to T.
.printed_stat_limits <- function(b, m, pr) {
  wf <- b$whole_form
  if (is.null(wf) || m$type != "count") return(NULL)
  n <- m$n; D <- pr$den; L <- pr$num_lower; U <- pr$num_upper
  lim <- 2^52
  if (wf$kind == "share") {
    if (max(abs(c(L, U))) * n >= lim) return(NULL)
    return(c(.ceil_div(L * n, D), .floor_div(U * n, D)))
  }
  Dn <- wf$Dn
  cx <- m$count_x; cy <- m$count_y
  # guards: |E|, |D - L| |E|, n D and n alpha stay below 2^52
  e_bound <- sum(abs(Dn) * outer(cx, cy))
  if (e_bound >= lim || e_bound * (D + max(abs(c(L, U)))) >= lim || n * D >= lim ||
      n * abs(wf$alpha) >= lim) {
    return(NULL)
  }
  E <- sum(Dn * outer(cx, cy))
  if (E == 0) return(NULL)
  a_lo <- E * (D - L); a_hi <- E * (D - U); den <- n * D
  sd <- if (E > 0) c(.ceil_div(a_hi, den), .floor_div(a_lo, den)) else c(.ceil_div(a_lo, den), .floor_div(a_hi, den))
  sd - n * wf$alpha
}

# floor(a / b) and ceiling(a / b) for whole numbers a and b > 0 below 2^52 in
# absolute value, exactly: the quotient in double precision is corrected by
# comparing products, which are exact at this size.
.floor_div <- function(a, b) {
  q <- floor(a / b)
  while (q * b > a) q <- q - 1
  while ((q + 1) * b <= a) q <- q + 1
  q
}
.ceil_div <- function(a, b) -.floor_div(-a, b)

# A held coefficient at a returned table: from the table of counts N when one
# is given (.value_count() of bvd_measures.R, in whole numbers for a kappa
# with whole-number weights), and from the proportions P otherwise.
.held_value <- function(b, P, N = NULL) {
  if (is.null(N)) .value(b, P) else .value_count(b, N, sum(N))
}

# The values of the held coefficients at a table of proportions P.
.held_values <- function(conds, P, N = NULL) {
  v <- vapply(conds, function(cd) .held_value(cd$b, P, N), numeric(1))
  names(v) <- vapply(conds, function(cd) cd$b$short, character(1))
  v
}

# Does a table have what was requested, in coefficient units? This check is
# independent of the rows of the program: it uses the coefficient itself.
# `slack` is the allowance: roundoff for an exact condition, `tol` for a
# real-valued kernel on a count table.
.held_ok <- function(conds, P, slack = 1e-9, N = NULL) {
  all(vapply(conds, function(cd) {
    v <- .held_value(cd$b, P, N)
    v >= cd$lower - slack * max(1, abs(cd$lower)) && v <= cd$upper + slack * max(1, abs(cd$upper))
  }, logical(1)))
}
