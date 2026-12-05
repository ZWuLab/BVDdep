test_that("independent reference: attainable values equal the enumeration of all tables", {
  en <- fixture("02-count-table-enumeration.rds")$small
  for (cs in en[c("s3a", "s3b", "s4a", "s4b")]) {
    m <- bvd_margins(cs$a, cs$b)
    # without a side condition
    for (st in names(measure_of)) {
      at <- bvd_attainable(m, measure_of[[st]])
      got <- sort(at$values$stat[at$values$status == "attained"])
      expect_identical(got, as.numeric(sort(unique(cs$stats[, st]))))
      expect_false(any(at$values$status == "unresolved"))
    }
    # agreement with the cross-product held at each of its values
    for (h in unique(cs$stats[, "CP"])) {
      at <- bvd_attainable(m, "agreement", given = "rho", at = coef_from_stat("CP", h, cs$a, cs$b))
      got <- sort(at$values$stat[at$values$status == "attained"])
      expect_identical(got, as.numeric(sort(unique(cs$stats[cs$stats[, "CP"] == h, "A"]))))
    }
  }
})

test_that("independent reference: the gaps of the New Orleans table and none for Winnipeg", {
  lk <- fixture("02-count-table-enumeration.rds")$landis_koch
  for (nm in names(lk)) {
    at <- bvd_attainable(lk[[nm]]$table, "agreement", given = "rho")
    expect_identical(unname(at$status), c("optimal", "optimal"))
    expect_identical(sort(at$values$stat[at$values$status == "attained"]),
                     as.numeric(lk[[nm]]$attained))
  }
  at <- bvd_attainable(new_orleans, "agreement", given = "rho")
  expect_identical(at$values$stat[at$values$status == "not attained"], c(17, 18, 20, 23, 26))
  expect_output(print(at), "not attained: 17, 18, 20, 23, 26")
  at <- bvd_attainable(winnipeg, "agreement", given = "rho")
  expect_true(all(at$values$status == "attained"))
  expect_identical(nrow(at$values), 76L)
  expect_output(print(at), "every whole number in between is attained")
})

test_that("witness: each attained value comes with a table that has it", {
  at <- bvd_attainable(new_orleans, "agreement", given = "rho")
  m <- bvd_margins(new_orleans)
  for (j in which(at$values$status == "attained")) {
    N <- at$tables[[j]]
    expect_margins(N, m)
    expect_identical(sum(diag(N)), at$values$stat[j])
    expect_identical(sum(outer(1:4, 1:4) * N), sum(outer(1:4, 1:4) * new_orleans))
    expect_equal(bvd_value(N, "agreement"), at$values$value[j])
  }
  expect_true(all(vapply(at$tables[at$values$status != "attained"], is.null, logical(1))))
})

test_that("values are ordered by the coefficient, also for a negative relation", {
  # linear kappa decreases in its statistic, the total distance
  at <- bvd_attainable(bvd_margins(c(3, 4, 2), c(2, 3, 4)), "kappa_linear")
  expect_false(is.unsorted(at$values$value))
  expect_true(is.unsorted(at$values$stat))
})

test_that("cases that are not about count tables stop or report", {
  expect_error(bvd_attainable(winnipeg / 149, "agreement"), "must hold counts")
  m <- bvd_margins(winnipeg, scores_x = c(0, 1, 2.5, 4), scores_y = c(0, 1, 2.5, 4))
  expect_error(bvd_attainable(m, "rho"), "no whole-number statistic")
  at <- bvd_attainable(winnipeg, "agreement", given = "rho", at = 0.59)
  expect_identical(unname(at$status), c("infeasible", "infeasible"))
  expect_identical(nrow(at$values), 0L)
  expect_output(print(at), "No table of counts")
})

test_that("regression: the listing marks the values that the margins exclude", {
  en <- fixture("02-count-table-enumeration.rds")$small
  for (cs in en[c("s3a", "s3b", "s4a", "s4b")]) {
    m <- bvd_margins(cs$a, cs$b)
    for (st in c("L", "D")) {
      at <- bvd_attainable(m, measure_of[[st]])
      # every whole number of the range is still listed
      expect_identical(nrow(at$values), as.integer(diff(range(at$values$stat)) + 1))
      # the two weighted kappas move in steps of two
      expect_identical(at$lattice_step, 2)
      expect_true(any(!at$values$on_lattice))
      # a value off the lattice is never attained, and the attained ones are the enumeration's
      expect_false(any(at$values$status[!at$values$on_lattice] != "not attained"))
      expect_false(any(as.numeric(cs$stats[, st]) %in% at$values$stat[!at$values$on_lattice]))
      expect_identical(sort(at$values$stat[at$values$status == "attained"]), as.numeric(sort(unique(cs$stats[, st]))))
    }
  }
  at <- bvd_attainable(bvd_margins(c(3, 4, 2), c(2, 3, 4)), "kappa_quadratic")
  out <- paste(capture.output(print(at)), collapse = " ")
  expect_match(out, "excluded by the margins alone")
  # agreement on four categories: step one, every value on the lattice
  at <- bvd_attainable(new_orleans, "agreement", given = "rho")
  expect_true(all(at$values$on_lattice))
})

test_that("regression: the listed statistic of the correlation is a whole number", {
  m <- bvd_margins(c(4, 3, 3), c(5, 3, 2))
  at <- bvd_attainable(m, "rho")
  expect_true(all(at$values$stat == round(at$values$stat)))
  for (j in which(at$values$status == "attained")) {
    expect_identical(at$values$stat[j], sum(outer(1:3, 1:3) * at$tables[[j]]))
  }
})
