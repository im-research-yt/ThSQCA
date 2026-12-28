###############################################
# Shared engine for the sweep functions (2.1.0)
#
# Every sweep function (otSweep, ctSweepS, ctSweepM, dtSweep) runs the same
# two QCA calls for each threshold setting: QCA::truthTable() and
# QCA::minimize(). This file holds that step once, so that the four functions
# classify outcomes, reuse results and apply time limits in the same way.
###############################################

#' Labels shown in the expression column when no solution is reported
#'
#' @keywords internal
#' @noRd
SWEEP_LABELS <- list(
  no_solution = "No solution",
  trivial     = "Trivial solution (all configurations used)"
)

#' TRUE for an expression string that is a real solution formula
#'
#' FALSE for NA, empty strings and the labels used when no solution is
#' reported ("No solution", the trivial label, "No essential prime
#' implicants", "No common product terms").
#'
#' @param expr Character vector.
#' @return Logical vector of the same length.
#' @keywords internal
#' @noRd
is_solution_expression <- function(expr) {
  if (is.null(expr) || length(expr) == 0) return(logical(0))
  bad <- c(SWEEP_LABELS$no_solution, SWEEP_LABELS$trivial,
           "No essential prime implicants", "No common product terms", "")
  !is.na(expr) & !(expr %in% bad)
}

#' Status of each row of a sweep summary
#'
#' Uses the \code{status} column when it exists (results of 2.1.0 and later)
#' and otherwise derives it from the expression, so that results saved with
#' earlier versions can still be summarised.
#'
#' @param df A sweep summary data frame.
#' @return Character vector of statuses.
#' @keywords internal
#' @noRd
sweep_status <- function(df) {
  if (!is.null(df$status)) return(as.character(df$status))
  ifelse(is.na(df$expression) | df$expression == SWEEP_LABELS$no_solution,
         "no_solution", "ok")
}

#' Classify the error message of a failed QCA call
#'
#' @param msg Character. The error message.
#' @return One of \code{"trivial"}, \code{"no_solution"}, \code{"error"}.
#' @keywords internal
#' @noRd
classify_qca_error <- function(msg) {
  if (grepl("All truth table configurations are used", msg, fixed = TRUE)) {
    # Every configuration (observed rows and, where included, the logical
    # remainders) is used, so the minimized expression is the constant 1.
    return("trivial")
  }
  if (grepl("None of the values in OUT is explained|There are no configurations", msg)) {
    # Nothing to minimize: no case in the outcome set, or no configuration
    # left after the cutoffs.
    return("no_solution")
  }
  "error"
}

#' Check that condition names are unique and give usable column names
#'
#' @param conditions Character vector.
#' @return Invisibly \code{NULL}; stops on duplicated names.
#' @keywords internal
#' @noRd
check_condition_names <- function(conditions) {
  dup <- unique(conditions[duplicated(conditions)])
  if (length(dup) > 0) {
    stop("Duplicated condition name(s): ", paste(dup, collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Add numeric threshold columns (thr_<condition>) to a summary
#'
#' One column per condition, holding the threshold used to binarize it in
#' that row; \code{NA} for pre-calibrated conditions, which are not
#' binarized. Existing columns are never overwritten.
#'
#' @param df Summary data frame.
#' @param thr_rows List with one named numeric vector per row (all
#'   conditions).
#' @param conditions Character vector of condition names.
#' @param pre_calibrated Character vector or \code{NULL}.
#' @return \code{df} with the new columns.
#' @keywords internal
#' @noRd
add_threshold_columns <- function(df, thr_rows, conditions, pre_calibrated) {
  cols <- paste0("thr_", conditions)
  clash <- intersect(cols, names(df))
  if (length(clash) > 0) {
    stop("Threshold column name(s) clash with existing columns: ",
         paste(clash, collapse = ", "), ".", call. = FALSE)
  }
  for (j in seq_along(conditions)) {
    x <- conditions[j]
    df[[cols[j]]] <- if (length(thr_rows) == 0) numeric(0) else
      vapply(thr_rows, function(v) {
        if (!is.null(pre_calibrated) && x %in% pre_calibrated) NA_real_
        else as.numeric(v[[x]])
      }, numeric(1))
  }
  df
}

#' Thresholds of every condition, NA for pre-calibrated ones
#'
#' @param conditions Character vector of condition names.
#' @param thr Named numeric vector of thresholds.
#' @param pre_calibrated Character vector or \code{NULL}.
#' @return Named numeric vector, one element per condition.
#' @keywords internal
#' @noRd
full_thresholds <- function(conditions, thr, pre_calibrated = NULL) {
  out <- stats::setNames(rep(NA_real_, length(conditions)), conditions)
  for (j in seq_along(conditions)) {
    x <- conditions[j]
    if (!is.null(pre_calibrated) && x %in% pre_calibrated) next
    # By name, as prepare_dat_bin() looks the threshold up.
    if (!is.null(names(thr)) && x %in% names(thr)) out[[x]] <- as.numeric(thr[[x]])
  }
  out
}

# ---------------------------------------------------------------------------
# Reuse of results for identical binarized data
# ---------------------------------------------------------------------------

#' Create the cache used within one sweep call
#'
#' Two threshold settings that produce exactly the same binarized data
#' (outcome and conditions, fuzzy memberships included, in the same case
#' order) give exactly the same truth table and minimization, because all
#' other settings are fixed within one call. The cache stores the result of
#' the first such setting and returns it for the later ones. Only results
#' that are deterministic are stored (a solution, no solution, or a trivial
#' solution); errors and time-outs are always recomputed.
#'
#' @return An environment.
#' @keywords internal
#' @noRd
new_sweep_cache <- function() {
  e <- new.env(parent = emptyenv())
  e$store <- new.env(parent = emptyenv())
  e$n_reused <- 0L
  e
}

#' Hash key of a binarized data frame
#'
#' A weighted sum of the columns, written exactly in hexadecimal. Different
#' data can share a key; the cache therefore also compares the data with
#' identical() before reusing a result, so the key only narrows the search.
#'
#' @param dat_bin Data frame.
#' @return Character scalar.
#' @keywords internal
#' @noRd
sweep_cache_key <- function(dat_bin) {
  n <- nrow(dat_bin)
  w <- sin(seq_len(n) * 0.7071) + 2
  parts <- vapply(seq_along(dat_bin), function(j) {
    v <- as.double(dat_bin[[j]])
    v[is.na(v)] <- -1.2345
    sum(v * w * (j + 0.5))
  }, numeric(1))
  paste(c(n, ncol(dat_bin), sprintf("%a", parts)), collapse = "/")
}

# ---------------------------------------------------------------------------
# One threshold setting
# ---------------------------------------------------------------------------

#' Convert a callr error into the result of a failed minimization
#'
#' @return An object of class \code{"sweep_timeout"} for a time-out, or a
#'   \code{try-error} carrying QCA's own message.
#' @keywords internal
#' @noRd
callr_failure <- function(e, timeout) {
  if (inherits(e, "callr_timeout_error")) {
    return(structure(list(seconds = timeout), class = "sweep_timeout"))
  }
  msg <- conditionMessage(e)
  par <- e$parent
  while (!is.null(par)) {
    msg <- conditionMessage(par)
    par <- par$parent
  }
  structure(msg, class = "try-error", condition = simpleError(msg))
}

#' Run one threshold setting
#'
#' @param dat_bin Binarized (or passed-through) data with column \code{Y}.
#' @param outcome_tt \code{"Y"} or \code{"~Y"}.
#' @param conditions,incl.cut,n.cut,pri.cut,include Passed to QCA.
#' @param dir.exp Directional expectations (already expanded) or \code{NULL}.
#' @param extract_mode Passed to \code{qca_extract()}.
#' @param timeout \code{NULL} or seconds for \code{QCA::minimize()}.
#' @param cache An environment from \code{new_sweep_cache()} or \code{NULL}.
#' @param keep_objects Logical. Store the truth table and solution in the
#'   cache (needed when details are returned).
#'
#' @return A list with \code{status} (\code{"ok"}, \code{"no_solution"},
#'   \code{"trivial"}, \code{"timeout"}, \code{"error"}), \code{reason}
#'   (message or \code{NA}), \code{stage} (\code{"truthTable"},
#'   \code{"minimize"} or \code{NA}), \code{tt}, \code{sol}, \code{info}
#'   (from \code{qca_extract()}, or \code{NULL}) and \code{reused}.
#' @keywords internal
#' @noRd
sweep_cell <- function(dat_bin, outcome_tt, conditions,
                       incl.cut, n.cut, pri.cut, include, dir.exp,
                       extract_mode, timeout = NULL, cache = NULL,
                       keep_objects = TRUE) {

  key <- NULL
  if (!is.null(cache)) {
    key <- sweep_cache_key(dat_bin)
    hits <- cache$store[[key]]
    for (h in hits) {
      if (identical(h$dat_bin, dat_bin)) {
        cache$n_reused <- cache$n_reused + 1L
        out <- h$result
        out$reused <- TRUE
        return(out)
      }
    }
  }

  result <- list(status = "ok", reason = NA_character_, stage = NA_character_,
                 tt = NULL, sol = NULL, info = NULL, reused = FALSE)

  tt <- quiet_try(
    QCA::truthTable(
      dat_bin,
      outcome    = outcome_tt,
      conditions = conditions,
      show.cases = FALSE,
      incl.cut1  = incl.cut,
      n.cut      = n.cut,
      pri.cut    = pri.cut
    ),
    silent = TRUE
  )

  if (inherits(tt, "try-error")) {
    msg <- sweep_failure_message(tt)
    result$status <- classify_qca_error(msg)
    result$reason <- msg
    result$stage  <- "truthTable"
  } else {
    tt <- sanitize_truthtable(tt)  # QCA 3.25 guard: char incl/PRI + '-' remainders
    result$tt <- tt
    # QCA re-evaluates parts of the truthTable() call (dat_bin, outcome_tt,
    # conditions, ...) in the frame that calls minimize(), and reads 'dir.exp'
    # through non-standard evaluation. minimize() is therefore called here,
    # where those variables exist under the same names as in 2.0.9.
    local_dir.exp <- dir.exp
    if (is.null(timeout)) {
      sol <- quiet_try(
        QCA::minimize(
          tt,
          include    = include,
          dir.exp    = local_dir.exp,
          details    = TRUE,
          show.cases = FALSE,
          pri.cut    = pri.cut
        ),
        silent = TRUE
      )
    } else {
      sol <- tryCatch(
        callr::r(
          function(tt, dat_bin, outcome_tt, conditions, incl.cut, n.cut,
                   pri.cut, include, local_dir.exp) {
            suppressMessages(QCA::minimize(
              tt,
              include    = include,
              dir.exp    = local_dir.exp,
              details    = TRUE,
              show.cases = FALSE,
              pri.cut    = pri.cut
            ))
          },
          args = list(tt = tt, dat_bin = dat_bin, outcome_tt = outcome_tt,
                      conditions = conditions, incl.cut = incl.cut,
                      n.cut = n.cut, pri.cut = pri.cut, include = include,
                      local_dir.exp = local_dir.exp),
          timeout = timeout,
          show = FALSE
        ),
        error = function(e) callr_failure(e, timeout)
      )
    }
    if (inherits(sol, "sweep_timeout")) {
      result$status <- "timeout"
      result$reason <- paste0("QCA::minimize() did not finish within ",
                              sol$seconds, " seconds")
      result$stage  <- "minimize"
    } else if (inherits(sol, "try-error")) {
      msg <- sweep_failure_message(sol)
      result$status <- classify_qca_error(msg)
      result$reason <- msg
      result$stage  <- "minimize"
    } else {
      result$sol  <- sol
      result$info <- qca_extract(sol, extract_mode = extract_mode)
    }
  }

  if (!is.null(cache) && result$status %in% c("ok", "no_solution", "trivial")) {
    stored <- result
    if (!keep_objects) {
      stored$tt <- NULL
      stored$sol <- NULL
    }
    cache$store[[key]] <- c(cache$store[[key]],
                            list(list(dat_bin = dat_bin, result = stored)))
  }
  result
}

#' Summary row values for one setting
#'
#' @param cell Result of \code{sweep_cell()}.
#' @param extract_mode Character.
#' @return A list with expression, inclS, covS, n_solutions, the
#'   mode-specific term columns, status and reason.
#' @keywords internal
#' @noRd
sweep_row_values <- function(cell, extract_mode) {
  if (cell$status == "ok" && identical(cell$info$expression, SWEEP_LABELS$no_solution)) {
    # A minimization result from which no model could be read.
    cell$status <- "no_solution"
  }
  if (cell$status == "ok") {
    v <- cell$info
  } else {
    v <- list(
      expression  = if (cell$status == "trivial") SWEEP_LABELS$trivial
                    else SWEEP_LABELS$no_solution,
      inclS       = NA_real_,
      covS        = NA_real_,
      n_solutions = 0L
    )
    if (extract_mode == "essential") {
      v$selective_terms <- NA_character_
      v$unique_terms    <- NA_character_
    } else if (extract_mode == "common") {
      v$non_common_terms <- NA_character_
      v$unique_terms     <- NA_character_
    }
  }
  v$status <- cell$status
  v$reason <- cell$reason
  v
}

#' Names of the mode-specific term columns
#' @keywords internal
#' @noRd
mode_term_columns <- function(extract_mode) {
  switch(extract_mode,
         essential = c("selective_terms", "unique_terms"),
         common    = c("non_common_terms", "unique_terms"),
         character(0))
}

#' Failure line for the end-of-sweep warning
#' @keywords internal
#' @noRd
sweep_fail_line <- function(label, cell) {
  if (!cell$status %in% c("error", "timeout", "no_solution")) return(NULL)
  paste0(label, " (", cell$stage, "): ", cell$reason)
}

# ---------------------------------------------------------------------------
# Messages at the end of a sweep
# ---------------------------------------------------------------------------

#' Warn once about settings with a trivial solution
#' @keywords internal
#' @noRd
warn_trivial <- function(labels) {
  if (length(labels) == 0) return(invisible(NULL))
  warning(length(labels), " setting(s) have a trivial solution: every ",
          "configuration is used, so the minimized expression is the constant 1 ",
          "(for example, the outcome threshold is so low that every observed ",
          "configuration passes the consistency cutoff and the remainders cover ",
          "the rest). They are reported as \"", SWEEP_LABELS$trivial,
          "\" with status \"trivial\": ", paste(utils::head(labels, 5), collapse = ", "),
          if (length(labels) > 5) ", ..." else "", ".",
          call. = FALSE)
  invisible(NULL)
}

#' Tell the user once that results were reused
#' @keywords internal
#' @noRd
message_reuse <- function(cache, n_total) {
  if (is.null(cache) || cache$n_reused == 0L) return(invisible(NULL))
  message(cache$n_reused, " of ", n_total, " threshold settings produced the ",
          "same binarized data as an earlier setting, and its results were reused ",
          "(the reported results are unchanged). This happens when no case has a ",
          "value between adjacent thresholds, for example when the thresholds are ",
          "finer than the resolution of the data; see Toyoda (2026, Section 3.2) ",
          "on choosing the sweep resolution.")
  invisible(NULL)
}

#' Warn about settings with several minimal solutions
#'
#' @param where Character. Description of the settings (for example
#'   "thrY = 5, 6" or "3 combination(s)").
#' @param extract_mode Character.
#' @keywords internal
#' @noRd
warn_multiple_solutions <- function(where, extract_mode) {
  detail <- switch(extract_mode,
    first = paste0("Only the first minimal solution (M1) is shown in 'expression', ",
                   "and inclS/covS are those of M1."),
    all = paste0("All minimal solutions are listed in 'expression'; inclS/covS ",
                 "describe the solutions as a whole, not each one."),
    essential = ,
    common = paste0("'expression' lists the product terms common to all minimal ",
                    "solutions; inclS/covS describe the solutions as a whole, not ",
                    "the common product terms alone.")
  )
  warning("Multiple minimal solutions exist for ", where, " (n_solutions > 1). ",
          detail, " Use generate_report() for full analysis.",
          call. = FALSE)
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Progress display
# ---------------------------------------------------------------------------

#' Start the progress display of a sweep
#'
#' @param n_total Integer. Number of threshold settings.
#' @param verbose \code{NULL} (automatic: shown in interactive sessions when
#'   there are 500 or more settings), \code{TRUE} or \code{FALSE}.
#' @param fun Character. Name of the sweep function.
#' @return A list with \code{tick()} and \code{close()} functions.
#' @keywords internal
#' @noRd
sweep_progress <- function(n_total, verbose, fun) {
  if (!is.null(verbose) && !(isTRUE(verbose) || isFALSE(verbose))) {
    stop("'verbose' must be NULL, TRUE or FALSE.", call. = FALSE)
  }
  show <- if (is.null(verbose)) interactive() && n_total >= 500 else verbose
  if (!show) {
    return(list(tick = function() invisible(NULL),
                close = function() invisible(NULL)))
  }
  message(fun, ": ", format(n_total, big.mark = ","), " threshold settings.")
  pb <- utils::txtProgressBar(min = 0, max = max(n_total, 1), style = 3,
                              file = stderr())
  i <- 0L
  list(
    tick = function() {
      i <<- i + 1L
      utils::setTxtProgressBar(pb, i)
      invisible(NULL)
    },
    close = function() {
      close(pb)
      invisible(NULL)
    }
  )
}

#' Check the timeout argument and the availability of callr
#' @keywords internal
#' @noRd
check_timeout <- function(timeout) {
  if (is.null(timeout)) return(invisible(NULL))
  if (!is.numeric(timeout) || length(timeout) != 1 || is.na(timeout) ||
      timeout <= 0) {
    stop("'timeout' must be NULL or a single positive number of seconds.",
         call. = FALSE)
  }
  if (!requireNamespace("callr", quietly = TRUE)) {
    stop("'timeout' requires the 'callr' package. Install it with ",
         "install.packages(\"callr\").", call. = FALSE)
  }
  invisible(NULL)
}
