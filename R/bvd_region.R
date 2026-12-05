# ==============================================================================
# File: bvd_region.R
# Purpose: The region of two coefficients: every pair of values that the two
#   can take together over the probability distributions with given margins
#   (and optional side conditions). The region is a convex polygon, and the
#   function returns its vertices with a distribution at each.
#
# EXPORTED FUNCTIONS:
#   - bvd_region()         The polygon
#   - print.bvd_region()   Print the vertices
#   - plot.bvd_region()    Draw the polygon
#
# INTERNAL HELPERS:
#   - .region_add()        Add points that are not yet known
#   - .hull_ccw()          Counterclockwise convex hull of the known points
#
# Algorithm. A support query in a direction d
# maximizes d . (m1, m2) by one linear program and returns a boundary point of
# the polygon farthest in direction d. Starting from the four axis directions,
# the algorithm queries the outward normal of every chord between consecutive
# known points until no query reaches beyond its chord. If the known points
# lie on one line, both normals of that line are queried, so a region whose
# axis extremes coincide in two points (a triangle can do this) is not
# mistaken for a segment. A chord that is not part of an edge has a vertex
# strictly beyond it, so the loop ends only when every chord lies on an edge.
# A query can return a point in the interior of an edge; such points are
# dropped at the end, when points on a line through their two neighbors are
# removed. What remains are the vertices.

#################### EXPORTED MAIN FUNCTIONS ####################

#' The region of two dependence measures for given margins
#'
#' A range answers one question at a time, for example the range of
#' agreement at one value of the correlation. The region of two dependence
#' measures shows these ranges for all values of the first measure at once.
#' It is the set of all pairs of values that the two measures can take
#' together, over all joint probability distributions with the given
#' margins. These pairs fill a convex polygon, which can reduce to a segment
#' or to a single point (`shape`). The function returns its corners, each
#' with a distribution that attains it.
#'
#' @inheritParams bvd_bounds
#' @param x A two-way table (a numeric matrix or a `table`) or the result of
#'   [bvd_margins()]. When nothing is held fixed through `given`, the region
#'   depends on `x` only through its margins. A measure in `given` without a
#'   value in `at` is held at the value that it has in the table `x`. If `x`
#'   is a table, its pair of values is returned in `reference` and marked in
#'   the plot.
#' @param tol The numerical tolerance of the checks on every returned table.
#' @param measures Two measures, as a list or as a character vector of short
#'   names, for example `c("rho", "kappa")`. The first measure is on the
#'   horizontal axis.
#'
#' @return An object of class `bvd_region`, a list with
#'   * `status`: `"optimal"`, `"infeasible"` (no distribution meets the side
#'     conditions), or `"unresolved"`;
#'   * `shape`: `"polygon"`, `"segment"` (one measure determines the other),
#'     `"point"` (both measures are determined), `"empty"` (with the status
#'     `"infeasible"`), or `"unknown"` when the region could not be settled;
#'   * `vertices`: a data frame with the values of the two measures at each
#'     corner, in counterclockwise order;
#'   * `tables`: a list with a distribution for each corner;
#'   * `reference`: two points for orientation. They are the table `x`
#'     itself, when `x` is a table, and the independence table, in which every
#'     cell is the product of its row and column proportions. Each point has a
#'     flag that says whether it meets the side conditions;
#'   * `programs`: the number of linear programs solved;
#'   * `tolerance` and `scales`, which state the accuracy (see Details);
#'   * `labels`: the labels of the two measures;
#'   * `conditions` and `margins`.
#'
#' @details
#' The region is for probability distributions. The contingency tables with
#' the given margins, that is, the tables of counts of a given number of
#' subjects, are a finite set of points inside it. For contingency tables,
#' use [bvd_bounds()] with `given` to get the range of one measure at a value
#' of the other, and [bvd_attainable()] for the values in between.
#'
#' A vertical cut through the polygon at a value of the first measure gives
#' the range of the second measure that
#' `bvd_bounds(x, second, given = first, at = value)` reports for probability
#' distributions.
#'
#' Accuracy. `scales` holds the width of the region along each of the two
#' measures. The width of a measure that is constant over the tables, up to
#' roundoff, is reported as zero. The corners are found to within about
#' `tolerance` times these widths. That is, a corner that sticks out of the returned polygon by less
#' than that can be missed, and two corners closer together than that are
#' merged.
#'
#' Other measures can be held fixed through `given` and `at`, as in
#' [bvd_bounds()], including at a value as printed in a report
#' ([bvd_printed()]). Such a held measure is called a side condition. Both
#' margins must be known.
#'
#' @examples
#' tab <- ms_diagnosis$winnipeg
#' reg <- bvd_region(tab, c("rho", "agreement"))
#' reg
#' plot(reg)
#' @export
bvd_region <- function(x, measures, given = NULL, at = NULL, tol = 1e-8) {
  m <- .as_margins(x)
  .require_fixed(m, "bvd_region()")
  if (inherits(measures, "bvd_measure")) stop("`measures` must name two coefficients.")
  measures <- as.list(measures)
  if (length(measures) != 2L) stop("`measures` must name two coefficients.")
  if (.any_tau(measures)) .tau_refuse("region")       # not linear in the table (bvd_tau.R)
  b1 <- .bind(measures[[1L]], m); b2 <- .bind(measures[[2L]], m)
  # a user-defined kernel that lost digits when it was counted from its
  # smallest value cannot be an axis of the region: the call stops with the
  # message of .check_value() (bvd_measures.R), at the independence table
  ind <- outer(m$px, m$py)
  for (b in list(b1, b2)) .check_value(b, .value(b, ind), NULL)
  conds <- .conditions(m, given, at)
  rows <- .rows_probability(conds, m, tol = tol)
  tot <- .mass(m)
  eps <- 1e-7                                    # tolerance, in units of the two axis widths
  programs <- 0L
  out <- list(status = "optimal", shape = "unknown",
              vertices = stats::setNames(data.frame(numeric(0), numeric(0)), c(b1$short, b2$short)),
              tables = list(), reference = NULL, programs = 0L, tolerance = eps,
              scales = c(NA_real_, NA_real_),
              labels = c(b1$label, b2$label), conditions = .describe_conditions(conds, m),
              margins = m)
  if (b1$short == b2$short) names(out$vertices) <- paste0(names(out$vertices), c("_1", "_2"))
  class(out) <- "bvd_region"
  solve1 <- function(dirn, obj) {
    programs <<- programs + 1L
    .bvd_solve(dirn, obj, m, rows = rows, tol = tol)
  }
  # The geometry is done without the two intercepts: u_k = m_k - A_k = B_k * sum(G_k * P).
  # An intercept only translates the region, and adding it early would cost digits.
  g1 <- as.vector(b1$G) * (b1$B / tot); g2 <- as.vector(b2$G) * (b2$B / tot)
  coords <- function(X) c(sum(g1 * X), sum(g2 * X))
  finish <- function(o, pts = NULL, tabs = NULL) {
    o$programs <- programs
    if (!is.null(pts)) {
      for (j in seq_len(nrow(pts))) o$vertices[j, ] <- pts[j, ] + c(b1$A, b2$A)
      o$tables <- lapply(tabs, function(X) .with_names(X / tot, m))
      o$reference <- .region_reference(b1, b2, m, conds, tol)
    }
    o
  }
  # ---- the four axis programs: feasibility and the two widths ---------------
  ax <- list(solve1("min", g1), solve1("max", g1), solve1("min", g2), solve1("max", g2))
  st <- vapply(ax, `[[`, "", "status")
  if (any(st == "infeasible")) {
    out$status <- "infeasible"; out$shape <- "empty"
    return(finish(out))
  }
  if (any(st != "optimal")) {
    out$status <- "unresolved"
    return(finish(out))
  }
  pts <- t(vapply(ax, function(s) coords(s$table), numeric(2)))
  w <- c(pts[2L, 1L] - pts[1L, 1L], pts[4L, 2L] - pts[3L, 2L])       # the two axis widths
  # An axis is flat when its width is negligible next to the spread of its
  # own kernel over the cells, whatever the intercept and the units are.
  live <- as.vector(outer(m$px > 0, m$py > 0, "&"))
  spread <- c(diff(range(g1[live])), diff(range(g2[live]))) * tot
  flat <- w <= 1e-9 * spread | spread == 0
  scale <- ifelse(flat, ifelse(spread > 0, spread, 1), w)
  out$scales <- ifelse(flat, 0, w)
  store <- list(xy = matrix(numeric(0), 0L, 2L), tables = list())
  if (all(flat)) {
    out$shape <- "point"
    return(finish(out, pts[1L, , drop = FALSE], list(ax[[1L]]$table)))
  }
  s1 <- g1 / scale[1L]; s2 <- g2 / scale[2L]     # objectives of the two scaled coordinates
  add <- function(st, xy, tab) .region_add(st, list(xy = matrix(xy, 1L), tables = list(tab)), scale, eps)
  for (j in 1:4) store <- add(store, pts[j, ], ax[[j]]$table)        # the axis solutions are the first points
  support <- function(d) {
    obj <- d[1L] * s1 + d[2L] * s2
    s <- solve1("max", obj)
    if (s$status != "optimal") return(NULL)
    list(xy = coords(s$table), table = s$table)
  }
  # ---- refine: query the outward normal of every chord not yet certified -----
  certified <- character(0)                      # chords, by the indices of their ends and the side
  repeat {
    z <- sweep(store$xy, 2L, scale, "/")
    if (nrow(z) == 1L) break
    h <- .hull_ccw(z, eps)
    # a polygon has one outward side per chord; points on one line have two
    sides <- if (length(h) == 2L) c(1, -1) else 1
    chords <- if (length(h) == 2L) list(h) else lapply(seq_along(h), function(e) c(h[e], h[e %% length(h) + 1L]))
    grew <- FALSE
    for (ch in chords) {
      a <- z[ch[1L], ]; bb <- z[ch[2L], ]
      nrm <- c(bb[2L] - a[2L], -(bb[1L] - a[1L])); nrm <- nrm / sqrt(sum(nrm^2))   # outward for ccw
      for (sgn in sides) {
        id <- paste(ch[1L], ch[2L], sgn)
        if (id %in% certified) next
        q <- support(sgn * nrm)
        if (is.null(q)) { out$status <- "unresolved"; break }
        if (sum(sgn * nrm * (q$xy / scale - a)) > eps) {
          before <- nrow(store$xy)
          store <- add(store, q$xy, q$table)
          if (nrow(store$xy) == before) { out$status <- "unresolved"; break }
          grew <- TRUE
          break
        }
        certified <- c(certified, id)
      }
      if (grew || out$status != "optimal") break
    }
    if (out$status != "optimal" || !grew) break
  }
  z <- sweep(store$xy, 2L, scale, "/")
  h <- if (nrow(z) == 1L) 1L else .hull_ccw(z, eps)
  out$shape <- if (out$status != "optimal") "unknown" else if (length(h) == 1L) "point" else if (length(h) == 2L) "segment" else "polygon"
  finish(out, store$xy[h, , drop = FALSE], store$tables[h])
}

#' @rdname bvd_region
#' @param digits Number of significant digits to print.
#' @param ... For `plot()`, further arguments passed to [graphics::plot()].
#'   Not used by `print()`.
#' @export
print.bvd_region <- function(x, digits = 4, ...) {
  m <- x$margins
  cat("Region of (", x$labels[1L], ") and (", x$labels[2L], ")\n", sep = "")
  cat("over the probability distributions with the row and column totals of the table",
      if (m$type == "count") sprintf(" (%s subjects)", format(m$n)) else "", "\n", sep = "")
  for (cd in x$conditions) cat(strwrap(paste("and with", cd$text), indent = 2, exdent = 4), sep = "\n")
  if (x$status == "infeasible") {
    cat("Empty: no distribution has what is held fixed.\n")
    return(invisible(x))
  }
  if (x$status == "unresolved") {
    cat("The solver could not settle the region.")
    if (!nrow(x$vertices)) {
      cat(" No corner was found.\n")
      return(invisible(x))
    }
    cat(" The corners found so far:\n")
  }
  cat("Shape: ", x$shape, if (x$shape == "polygon") sprintf(" with %d corners", nrow(x$vertices)) else "",
      "\n", sep = "")
  print(signif(x$vertices, digits), row.names = FALSE)
  if (!is.null(x$reference)) {
    for (j in seq_len(nrow(x$reference))) {
      cat(x$reference$point[j], ": (", .fmt(x$reference[j, 2L], digits), ", ",
          .fmt(x$reference[j, 3L], digits), ")",
          if (!x$reference$satisfies_conditions[j]) " (does not have what is held fixed)" else "",
          "\n", sep = "")
    }
  }
  invisible(x)
}

#' @rdname bvd_region
#' @param xlab,ylab Axis labels. They default to the labels of the two
#'   measures.
#' @export
plot.bvd_region <- function(x, xlab = x$labels[1L], ylab = x$labels[2L], ...) {
  v <- x$vertices
  if (!nrow(v)) {
    stop(if (x$status == "infeasible") "The region is empty; there is nothing to draw." else
      "The region could not be computed, so there is nothing to draw.")
  }
  ref <- x$reference
  xs <- c(v[[1L]], ref[[2L]]); ys <- c(v[[2L]], ref[[3L]])
  graphics::plot(xs, ys, type = "n", xlab = xlab, ylab = ylab, ...)
  if (nrow(v) >= 3L) {
    graphics::polygon(v[[1L]], v[[2L]], col = "grey90", border = "grey30")
  } else {
    graphics::lines(v[[1L]], v[[2L]], col = "grey30", lwd = 2)
    graphics::points(v[[1L]], v[[2L]], pch = 16, col = "grey30", cex = 0.6)
  }
  if (!is.null(ref)) {
    obs <- ref$point == "observed"
    graphics::points(ref[[2L]][obs], ref[[3L]][obs], pch = 16)          # observed: filled
    graphics::points(ref[[2L]][!obs], ref[[3L]][!obs], pch = 1)         # independence: open
  }
  invisible(x)
}

#################### INTERNAL HELPER FUNCTIONS ####################

# Add the points of a query that are farther than eps (scaled) from every known point.
.region_add <- function(store, q, scale, eps) {
  for (j in seq_len(nrow(q$xy))) {
    p <- q$xy[j, ]
    if (nrow(store$xy)) {
      dz <- sweep(store$xy, 2L, p, "-")
      if (min(sqrt(rowSums(sweep(dz, 2L, scale, "/")^2))) <= eps) next
    }
    store$xy <- rbind(store$xy, p, deparse.level = 0)
    store$tables[[length(store$tables) + 1L]] <- q$tables[[j]]
  }
  store
}

# Indices of the counterclockwise convex hull of the rows of z. If the points
# lie on one line (within eps), returns the two farthest apart.
.hull_ccw <- function(z, eps) {
  n <- nrow(z)
  if (n <= 2L) return(seq_len(n))
  dd <- as.matrix(stats::dist(z))
  far <- arrayInd(which.max(dd), dim(dd))
  a <- z[far[1L], ]; b <- z[far[2L], ]
  u <- (b - a) / sqrt(sum((b - a)^2))
  off <- abs((z[, 1L] - a[1L]) * u[2L] - (z[, 2L] - a[2L]) * u[1L])     # distance from the line ab
  if (max(off) <= eps) return(as.integer(far))
  h <- rev(grDevices::chull(z))                                         # chull() is clockwise
  # drop hull points that lie within eps of the line through their neighbors
  keep <- vapply(seq_along(h), function(j) {
    p <- z[h[j], ]; a <- z[h[(j - 2L) %% length(h) + 1L], ]; b <- z[h[j %% length(h) + 1L], ]
    len <- sqrt(sum((b - a)^2))
    if (len == 0) return(TRUE)
    abs((p[1L] - a[1L]) * (b[2L] - a[2L]) - (p[2L] - a[2L]) * (b[1L] - a[1L])) / len > eps
  }, logical(1))
  h[keep]
}

# The observed table and independence as points of the plane, with a flag
# saying whether each meets the side conditions.
.region_reference <- function(b1, b2, m, conds, tol) {
  laws <- list(independence = outer(m$px, m$py))
  if (!is.null(m$observed)) laws <- c(list(observed = m$observed / sum(m$observed)), laws)
  ok <- vapply(laws, function(P) {
    all(vapply(conds, function(cd) {
      v <- .value(cd$b, P)
      v >= cd$lower - tol && v <= cd$upper + tol
    }, logical(1)))
  }, logical(1))
  ref <- data.frame(point = names(laws),
                    v1 = vapply(laws, function(P) .value(b1, P), numeric(1)),
                    v2 = vapply(laws, function(P) .value(b2, P), numeric(1)),
                    satisfies_conditions = unname(ok), stringsAsFactors = FALSE)
  names(ref)[2:3] <- c(b1$short, b2$short)
  if (b1$short == b2$short) names(ref)[2:3] <- paste0(names(ref)[2:3], c("_1", "_2"))
  rownames(ref) <- NULL
  ref
}
