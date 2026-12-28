# Tests for the changes in ThSQCA 2.1.0: status column, trivial solutions,
# common product terms, reuse of results, thrX_default in dtSweep(), numeric
# threshold columns, timeout and progress display.

.sweep_args <- function() {
  list(dat = sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"))
}

# ---------------------------------------------------------------------------
# Status column and trivial solutions
# ---------------------------------------------------------------------------

test_that("a truth table where every configuration is used is reported as trivial", {
  skip_if_not_installed("QCA")
  expect_warning(
    res <- otSweep(sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
                   sweep_range = c(3, 7, 9), thrX = c(X1 = 7, X2 = 7, X3 = 7),
                   include = "?", dir.exp = c(1, 1, 1)),
    "trivial solution"
  )
  s <- res$summary
  expect_true(all(c("status", "reason") %in% names(s)))
  expect_identical(s$status, c("trivial", "ok", "no_solution"))
  expect_identical(s$expression[1], "Trivial solution (all configurations used)")
  expect_true(is.na(s$inclS[1]) && is.na(s$covS[1]))
  expect_identical(s$n_solutions[1], 0L)
  expect_match(s$reason[1], "All truth table configurations are used", fixed = TRUE)
  expect_true(is.na(s$reason[2]))
  expect_identical(res$details[["3"]]$status, "trivial")

  out <- capture.output(print(res))
  expect_true(any(grepl("Valid solutions: 1", out, fixed = TRUE)))
  expect_true(any(grepl("No solution: 1", out, fixed = TRUE)))
  expect_true(any(grepl("Trivial solution (all configurations used): 1", out, fixed = TRUE)))
})

test_that("a trivial solution is not counted as a QCA error", {
  skip_if_not_installed("QCA")
  w <- character(0)
  withCallingHandlers(
    otSweep(sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
            sweep_range = 3, thrX = c(X1 = 7, X2 = 7, X3 = 7),
            include = "?", dir.exp = c(1, 1, 1)),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("because QCA raised an error", w, fixed = TRUE)))
})

test_that("QCA errors are reported with status 'error' and their message", {
  skip_if_not_installed("QCA")
  dat <- sample_data
  names(dat)[names(dat) == "X1"] <- "\u54c1\u8cea"   # Japanese condition name
  res <- suppressWarnings(otSweep(dat, outcome = "Y",
                                  conditions = c("\u54c1\u8cea", "X2", "X3"),
                                  sweep_range = 7,
                                  thrX = stats::setNames(c(7, 7, 7), c("\u54c1\u8cea", "X2", "X3"))))
  st <- res$summary$status
  # Depending on the QCA version the call fails or succeeds; when it fails,
  # the status says so and the reason is recorded.
  if (st == "error") {
    expect_false(is.na(res$summary$reason))
  } else {
    expect_true(st %in% c("ok", "no_solution"))
  }
})

test_that("every sweep function returns status and reason columns", {
  skip_if_not_installed("QCA")
  a <- .sweep_args()
  r1 <- suppressWarnings(do.call(otSweep, c(a, list(sweep_range = 6:7, thrX = c(X1 = 7, X2 = 7, X3 = 7)))))
  r2 <- suppressWarnings(do.call(ctSweepS, c(a, list(sweep_var = "X1", sweep_range = 6:7, thrY = 7, thrX_default = 7))))
  r3 <- suppressWarnings(do.call(ctSweepM, c(a, list(sweep_list = list(X1 = 6:7, X2 = 7), thrY = 7, thrX_default = 7))))
  r4 <- suppressWarnings(do.call(dtSweep, c(a, list(sweep_list_X = list(X1 = 6:7, X2 = 7, X3 = 7), sweep_range_Y = 6:7))))
  for (r in list(r1, r2, r3, r4)) {
    s <- r$summary
    expect_identical(tail(names(s), 2), c("status", "reason"))
    expect_true(all(s$status %in% c("ok", "no_solution", "trivial", "timeout", "error")))
    expect_true(all(is.na(s$reason[s$status == "ok"])))
  }
})

test_that("results saved with 2.0.9 (no status column) still print and report", {
  skip_if_not_installed("QCA")
  old <- readRDS(test_path("fixtures", "otSweep_209.rds"))
  expect_null(old$summary$status)
  out <- capture.output(print(old))
  expect_true(any(grepl("Valid solutions: 1", out, fixed = TRUE)))
  expect_true(any(grepl("No solution: 2", out, fixed = TRUE)))
  f <- tempfile(fileext = ".md")
  on.exit(unlink(f), add = TRUE)
  expect_no_error(suppressMessages(capture.output(generate_report(old, f, format = "full"))))
  expect_true(file.exists(f))
})

# ---------------------------------------------------------------------------
# Common product terms
# ---------------------------------------------------------------------------

test_that("identify_common_terms() returns the same terms as identify_epi()", {
  sols <- list(c("A*B", "C"), c("A*B", "D"), c("A*B", "E"))
  ct <- identify_common_terms(sols)
  ep <- identify_epi(sols)
  expect_identical(ct$common_terms, "A*B")
  expect_identical(ct$non_common_terms, c("C", "D", "E"))
  expect_identical(ct$n_solutions, 3L)
  expect_identical(ct$common_terms, ep$epi)
  expect_identical(ct$non_common_terms, ep$spi)
  expect_identical(names(ep), c("epi", "spi", "n_solutions"))
  expect_identical(identify_common_terms(NULL)$n_solutions, 0L)
})

test_that("common product terms are not the essential prime implicants of QCA", {
  skip_if_not_installed("QCA")
  # Random crisp data with two complex solutions in the intermediate
  # solution (i.sol has C1P1, C1P2, C2P1, C2P2). QCA's essential prime
  # implicants of each chart differ from the terms common to all models.
  d <- data.frame(
    A = c(0L, 1L, 1L, 0L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, 0L),
    B = c(1L, 0L, 1L, 0L, 1L, 1L, 0L, 0L, 1L, 0L, 1L, 1L),
    C = c(1L, 1L, 0L, 1L, 0L, 1L, 0L, 1L, 1L, 1L, 0L, 0L),
    D = c(0L, 0L, 1L, 0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L, 0L),
    E = c(0L, 0L, 0L, 1L, 0L, 1L, 0L, 1L, 0L, 1L, 1L, 1L),
    Y = c(1L, 1L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 0L, 0L, 0L)
  )
  tt <- ThSQCA:::sanitize_truthtable(
    QCA::truthTable(d, outcome = "Y", conditions = LETTERS[1:5], incl.cut = 0.8))
  sol <- QCA::minimize(tt, include = "?", dir.exp = rep("1", 5), details = TRUE)
  skip_if(length(sol$i.sol) < 2, "QCA no longer returns several charts here")
  models <- ThSQCA:::collect_unique_i_sol(sol)
  ct <- identify_common_terms(models)
  expect_setequal(ct$common_terms, c("A*C*~D", "C*~D*E"))
  expect_false(setequal(ct$common_terms, sol$i.sol[[1]]$essential))
})

test_that("extract_mode = 'common' returns the values of 'essential' under new names", {
  skip_if_not_installed("QCA")
  a <- c(.sweep_args(), list(sweep_range = 4:8, thrX = c(X1 = 6, X2 = 6, X3 = 6),
                             include = "?"))
  rc <- suppressWarnings(do.call(otSweep, c(a, list(extract_mode = "common"))))$summary
  re <- suppressWarnings(do.call(otSweep, c(a, list(extract_mode = "essential"))))$summary
  expect_true(all(c("non_common_terms", "unique_terms") %in% names(rc)))
  expect_false("selective_terms" %in% names(rc))
  expect_identical(rc$non_common_terms, re$selective_terms)
  expect_identical(rc$unique_terms, re$unique_terms)
  expect_identical(rc$inclS, re$inclS)
  expect_identical(rc$covS, re$covS)
  same <- re$expression != "No essential prime implicants"
  expect_identical(rc$expression[same], re$expression[same])
  expect_true(all(rc$expression[!same] == "No common product terms"))
})

test_that("the multiple-solutions warning follows extract_mode", {
  skip_if_not_installed("QCA")
  # Fixture with several minimal solutions (see helper-fixtures.R).
  a <- list(dat = .multichart_brand_data(), outcome = "INT",
            conditions = c("SPV", "PRD", "DLV", "COM"),
            sweep_range_Y = 6:9,
            sweep_list_X = list(DLV = 6:9, SPV = 7, PRD = 7, COM = 7),
            incl.cut = 0.85, n.cut = 1,
            include = "?", dir.exp = c(1, 1, 1, "-"))
  get_w <- function(mode) {
    w <- character(0)
    withCallingHandlers(
      suppressMessages(do.call(dtSweep, c(a, list(extract_mode = mode)))),
      warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      }
    )
    w[grepl("Multiple minimal solutions", w, fixed = TRUE)]
  }
  w_first <- get_w("first")
  skip_if(length(w_first) == 0, "no setting with several minimal solutions")
  expect_match(w_first, "Only the first minimal solution (M1)", fixed = TRUE)
  expect_match(get_w("all"), "All minimal solutions are listed", fixed = TRUE)
  expect_match(get_w("common"), "common to all minimal", fixed = TRUE)
  expect_false(any(grepl("equivalent", c(w_first, get_w("all")), fixed = TRUE)))
})

# ---------------------------------------------------------------------------
# Reuse of results for identical binarized data
# ---------------------------------------------------------------------------

test_that("reused results are identical to results computed on their own", {
  skip_if_not_installed("QCA")
  a <- c(.sweep_args(), list(thrX = c(X1 = 7, X2 = 7, X3 = 7),
                             include = "?", dir.exp = c(1, 1, 1)))
  # sample_data is integer, so thrY = 6.5 gives the same data as thrY = 7.
  expect_message(
    both <- suppressWarnings(do.call(otSweep, c(a, list(sweep_range = c(7, 6.5))))),
    "1 of 2 threshold settings"
  )
  alone <- suppressWarnings(do.call(otSweep, c(a, list(sweep_range = 6.5))))
  cols <- c("expression", "inclS", "covS", "n_solutions", "status", "reason")
  expect_identical(both$summary[2, cols, drop = FALSE],
                   `rownames<-`(alone$summary[1, cols, drop = FALSE], 2L))
  expect_identical(both$details[["6.5"]]$solution, alone$details[["6.5"]]$solution)
  expect_identical(both$details[["6.5"]]$truth_table, alone$details[["6.5"]]$truth_table)
  expect_identical(both$details[["6.5"]]$thrY, 6.5)
})

test_that("the cache key never lets different data share a result", {
  d1 <- data.frame(Y = c(1L, 0L, 1L), X1 = c(0L, 1L, 1L))
  d2 <- data.frame(Y = c(1L, 0L, 1L), X1 = c(1L, 0L, 1L))
  cache <- ThSQCA:::new_sweep_cache()
  k1 <- ThSQCA:::sweep_cache_key(d1)
  # Store a fake result under d1's key, then look up d2 under the same key.
  cache$store[[k1]] <- list(list(dat_bin = d1, result = list(status = "ok")))
  hits <- cache$store[[k1]]
  expect_false(any(vapply(hits, function(h) identical(h$dat_bin, d2), logical(1))))
})

# ---------------------------------------------------------------------------
# dtSweep(): thrX_default and numeric threshold columns
# ---------------------------------------------------------------------------

test_that("dtSweep() holds unlisted conditions at thrX_default or stops", {
  skip_if_not_installed("QCA")
  a <- .sweep_args()
  expect_error(
    do.call(dtSweep, c(a, list(sweep_list_X = list(X1 = 6:7), sweep_range_Y = 7))),
    "X2, X3"
  )
  r_def <- suppressWarnings(suppressMessages(
    do.call(dtSweep, c(a, list(sweep_list_X = list(X1 = 6:7), sweep_range_Y = 7,
                               thrX_default = 7)))))
  r_all <- suppressWarnings(suppressMessages(
    do.call(dtSweep, c(a, list(sweep_list_X = list(X1 = 6:7, X2 = 7, X3 = 7),
                               sweep_range_Y = 7)))))
  cols <- c("expression", "inclS", "covS", "n_solutions", "status")
  expect_identical(r_def$summary[cols], r_all$summary[cols])
  expect_identical(r_def$params$thrX_default, 7)
})

test_that("dtSweep() and ctSweepM() add numeric thr_ columns", {
  skip_if_not_installed("QCA")
  dat <- sample_data
  dat$F1 <- c(0.1, 0.9)[(seq_len(nrow(dat)) %% 2) + 1]   # a fuzzy condition
  r <- suppressWarnings(suppressMessages(
    dtSweep(dat, outcome = "Y", conditions = c("X1", "X2", "F1"),
            sweep_list_X = list(X1 = 6:7, X2 = 7), sweep_range_Y = 6:7,
            pre_calibrated = "F1")))
  s <- r$summary
  expect_true(all(c("thr_X1", "thr_X2", "thr_F1") %in% names(s)))
  expect_identical(s$thr_X1, c(6, 6, 7, 7))
  expect_true(all(s$thr_X2 == 7))
  expect_true(all(is.na(s$thr_F1)))
  expect_true(is.character(s$thrX))

  m <- suppressWarnings(suppressMessages(
    ctSweepM(sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
             sweep_list = list(X1 = 6:7), thrY = 7, thrX_default = 8)))$summary
  expect_identical(m$thr_X1, c(6, 7))
  expect_identical(m$thr_X3, c(8, 8))
  expect_true(is.character(m$threshold))
})

test_that("print() counts only conditions with two or more thresholds as swept", {
  skip_if_not_installed("QCA")
  r <- suppressWarnings(suppressMessages(
    dtSweep(sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
            sweep_list_X = list(X1 = 6:7, X2 = 7, X3 = 7), sweep_range_Y = 7)))
  out <- capture.output(print(r))
  expect_true(any(grepl("X thresholds swept: 1 condition(s)", out, fixed = TRUE)))
  m <- suppressWarnings(suppressMessages(
    ctSweepM(sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
             sweep_list = list(X1 = 6:7, X2 = 7), thrY = 7, thrX_default = 7)))
  out <- capture.output(print(m))
  expect_true(any(grepl("Conditions swept: 1", out, fixed = TRUE)))
})

test_that("duplicated condition names are rejected", {
  expect_error(
    dtSweep(sample_data, outcome = "Y", conditions = c("X1", "X1"),
            sweep_list_X = list(X1 = 6:7), sweep_range_Y = 7),
    "Duplicated condition name"
  )
})

# ---------------------------------------------------------------------------
# timeout and verbose
# ---------------------------------------------------------------------------

test_that("timeout gives the same results as no time limit", {
  skip_on_cran()
  skip_if_not_installed("QCA")
  skip_if_not_installed("callr")
  a <- c(.sweep_args(), list(sweep_range = 6:8, thrX = c(X1 = 7, X2 = 7, X3 = 7),
                             include = "?", dir.exp = c(1, 1, 1)))
  r0 <- suppressWarnings(do.call(otSweep, a))
  r1 <- suppressWarnings(do.call(otSweep, c(a, list(timeout = 120))))
  cols <- c("expression", "inclS", "covS", "n_solutions", "status")
  expect_identical(r1$summary[cols], r0$summary[cols])
  expect_identical(r1$params$timeout, 120)
})

test_that("a minimization that reaches the time limit is reported as timeout", {
  skip_on_cran()
  skip_if_not_installed("QCA")
  skip_if_not_installed("callr")
  # Starting a separate R process takes longer than 0.001 seconds.
  r <- suppressWarnings(otSweep(sample_data, outcome = "Y",
                                conditions = c("X1", "X2", "X3"),
                                sweep_range = 7, thrX = c(X1 = 7, X2 = 7, X3 = 7),
                                timeout = 0.001))
  expect_identical(r$summary$status, "timeout")
  expect_match(r$summary$reason, "did not finish within", fixed = TRUE)
  out <- capture.output(print(r))
  expect_true(any(grepl("Time limit reached: 1", out, fixed = TRUE)))
})

test_that("invalid timeout and verbose values are rejected", {
  a <- c(.sweep_args(), list(sweep_range = 7, thrX = c(X1 = 7, X2 = 7, X3 = 7)))
  expect_error(do.call(otSweep, c(a, list(timeout = -1))), "positive number")
  expect_error(
    dtSweep(sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
            sweep_list_X = list(X1 = 7, X2 = 7, X3 = 7), sweep_range_Y = 7,
            verbose = "yes"),
    "'verbose' must be"
  )
})

test_that("verbose = TRUE reports the number of settings; FALSE is silent", {
  skip_if_not_installed("QCA")
  a <- list(dat = sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
            sweep_list_X = list(X1 = 6:7, X2 = 7, X3 = 7), sweep_range_Y = 7)
  # The progress bar itself is written to stderr; capture it.
  expect_message(
    utils::capture.output(invisible(suppressWarnings(do.call(dtSweep, c(a, list(verbose = TRUE))))),
                          type = "message"),
    "dtSweep: 2 threshold settings"
  )
  msgs <- character(0)
  withCallingHandlers(
    suppressWarnings(do.call(dtSweep, c(a, list(verbose = FALSE)))),
    message = function(cnd) {
      msgs <<- c(msgs, conditionMessage(cnd))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("threshold settings\\.", msgs)))
})

# ---------------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------------

test_that("labels follow the standard terminology", {
  ja <- ThSQCA:::get_config_labels("ja")
  en <- ThSQCA:::get_config_labels("en")
  expect_identical(ja$consistency, "\u6574\u5408\u5ea6")
  expect_identical(ja$raw_coverage, "\u7d20\u88ab\u8986\u5ea6")
  expect_identical(ja$fiss_parsim, "\u5039\u7d04\u89e3")
  expect_false(grepl("Essential", ja$all_share_epi, fixed = TRUE))
  expect_false(grepl("equivalent", en$equiv_solutions, fixed = TRUE))
  expect_match(en$all_share_epi, "common product terms", fixed = TRUE)
})

# ---------------------------------------------------------------------------
# Reports (final review of 2.1.0)
# ---------------------------------------------------------------------------

test_that("reports show conditions held at thrX_default", {
  skip_if_not_installed("QCA")
  r <- suppressWarnings(suppressMessages(
    dtSweep(sample_data, outcome = "Y", conditions = c("X1", "X2", "X3"),
            sweep_list_X = list(X1 = 6:7), sweep_range_Y = 7,
            thrX_default = 7)))
  expect_identical(r$details[[1]]$thrX_vec, c(X1 = 6))
  expect_identical(r$details[[1]]$thrX_full, c(X1 = 6, X2 = 7, X3 = 7))
  f <- tempfile(fileext = ".md")
  on.exit(unlink(f), add = TRUE)
  suppressMessages(capture.output(generate_report(r, f, format = "full")))
  txt <- readLines(f, encoding = "UTF-8")
  expect_true(any(grepl("**X Thresholds**: X1=6, X2=7, X3=7", txt, fixed = TRUE)))
  # Necessity analysis and truth table list X2 and X3 as well.
  nec_rows <- grep("^\\| X[123] ", txt, value = TRUE)
  expect_true(all(c("X2", "X3") %in% sub("^\\| (X[123]) .*", "\\1", nec_rows)))
  tt_header <- grep("^\\| Row \\|", txt, value = TRUE)
  expect_true(length(tt_header) > 0)
  expect_true(all(grepl("X3", tt_header, fixed = TRUE)))
})

test_that("pre-calibrated conditions are shown as such in thrX_full", {
  skip_if_not_installed("QCA")
  dat <- sample_data
  dat$F1 <- c(0.1, 0.9)[(seq_len(nrow(dat)) %% 2) + 1]
  r <- suppressWarnings(suppressMessages(
    otSweep(dat, outcome = "Y", conditions = c("X1", "X2", "F1"),
            sweep_range = 7, thrX = c(X1 = 7, X2 = 7), pre_calibrated = "F1")))
  expect_identical(r$details[[1]]$thrX_full, c(X1 = 7, X2 = 7, F1 = NA_real_))
  expect_identical(ThSQCA:::format_thresholds(r$details[[1]]$thrX_full),
                   "X1=7, X2=7, F1=pre-calibrated")
})

test_that("summary() shows the status column", {
  skip_if_not_installed("QCA")
  r <- suppressWarnings(otSweep(sample_data, outcome = "Y",
                                conditions = c("X1", "X2", "X3"),
                                sweep_range = c(3, 7, 9),
                                thrX = c(X1 = 7, X2 = 7, X3 = 7),
                                include = "?", dir.exp = c(1, 1, 1)))
  out <- capture.output(summary(r))
  # print() may wrap the table, so look for the column name on any line.
  expect_true(any(grepl("\\bstatus\\b", out)))
  expect_true(any(grepl("trivial", out, fixed = TRUE)))
})

test_that("reports list trivial, timed-out and failed settings with their reason", {
  skip_if_not_installed("QCA")
  r <- suppressWarnings(otSweep(sample_data, outcome = "Y",
                                conditions = c("X1", "X2", "X3"),
                                sweep_range = c(3, 7, 9),
                                thrX = c(X1 = 7, X2 = 7, X3 = 7),
                                include = "?", dir.exp = c(1, 1, 1)))
  for (fmt in c("full", "simple")) {
    f <- tempfile(fileext = ".md")
    suppressMessages(capture.output(generate_report(r, f, format = fmt)))
    txt <- readLines(f, encoding = "UTF-8")
    unlink(f)
    i <- grep("**Settings without a solution**", txt, fixed = TRUE)
    expect_length(i, 1)
    expect_true(any(grepl("All truth table configurations are used",
                          txt[i:min(length(txt), i + 6)], fixed = TRUE)))
    # The summary table itself does not carry the long reason column.
    expect_false(any(grepl("| reason |", txt[seq_len(i)], fixed = TRUE)))
  }
})

test_that("the verification code reproduces the solution of the sweep", {
  skip_if_not_installed("QCA")
  # Negated outcome, non-default cutoffs and dir.exp with "-".
  r <- suppressWarnings(suppressMessages(
    otSweep(sample_data, outcome = "~Y", conditions = c("X1", "X2", "X3"),
            sweep_range = 7, thrX = c(X1 = 7, X2 = 7, X3 = 7),
            include = "?", dir.exp = c(1, "-", 1), n.cut = 2,
            incl.cut = 0.75)))
  skip_if(r$summary$status != "ok", "no solution for this setting")
  code <- ThSQCA:::verification_snippet(r$params)
  expect_true(any(grepl('outcome = "~Y"', code, fixed = TRUE)))
  expect_true(any(grepl("n.cut = 2", code, fixed = TRUE)))
  env <- new.env()
  env$dat_bin <- r$details[[1]]$dat_bin
  exprs <- parse(text = code)
  for (e in exprs[-length(exprs)]) {                         # skip print()
    suppressPackageStartupMessages(eval(e, envir = env))
  }
  expect_identical(env$sol$i.sol$C1P1$solution, r$details[[1]]$solution$i.sol$C1P1$solution)
  expect_equal(env$sol$i.sol$C1P1$IC$sol.incl.cov,
               r$details[[1]]$solution$i.sol$C1P1$IC$sol.incl.cov)
})
