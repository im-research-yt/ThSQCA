###############################################
# OTS (Y sweep) and DTS (2D sweep)
# v0.3.0: QCA-compatible argument names + negated outcome support
###############################################

#' OTS: Outcome threshold sweep
#'
#' Sweeps the threshold of the outcome Y while keeping the thresholds of
#' all X conditions fixed.
#'
#' @param dat Data frame containing the outcome and condition variables.
#' @param outcome Character. Outcome variable name. Supports negation with
#'   tilde prefix (e.g., \code{"~Y"}) following QCA package conventions.
#' @param conditions Character vector. Names of condition variables.
#' @param sweep_range Numeric vector. Candidate thresholds for Y.
#' @param thrX Named numeric vector. Fixed thresholds for X variables.
#'   Names must match the conditions that require binarization.
#'   Variables listed in \code{pre_calibrated} do not need a \code{thrX} entry.
#' @param pre_calibrated Character vector or \code{NULL}. Names of condition
#'   variables that have been pre-calibrated (e.g., via \code{QCA::calibrate()})
#'   and should be passed through to \code{QCA::truthTable()} without
#'   binarization. These variables must contain values in the \code{[0, 1]}
#'   range. Variables not listed here will be binarized using \code{thrX}
#'   thresholds as usual. Default is \code{NULL} (all variables binarized).
#'   Variables listed here are never swept: they are used as they are. To
#'   sweep a variable that holds membership scores, leave it out of this
#'   argument; it is then binarized at the thresholds you supply (for example
#'   0.3, 0.5, 0.7), like any other numeric variable.
#' @param dir.exp Directional expectations for \code{minimize}.
#'   If \code{NULL} (default), no directional expectations are applied.
#'   To compute the \strong{intermediate solution}, specify a numeric vector
#'   (1, 0, or -1 for each condition). Example: \code{dir.exp = c(1, 1, 1)}
#'   for three conditions all expected to contribute positively.
#' @param include Inclusion rule for \code{minimize}. 
#'   \code{""} (default, QCA compatible) computes the \strong{complex solution}
#'   without logical remainders.
#'   Use \code{"?"} to include logical remainders for \strong{parsimonious}
#'   (with \code{dir.exp = NULL}) or \strong{intermediate} solutions
#'   (with \code{dir.exp} specified).
#' @param incl.cut Consistency cutoff for \code{truthTable}.
#' @param n.cut Frequency cutoff for \code{truthTable}.
#' @param pri.cut PRI cutoff for \code{minimize}.
#' @param extract_mode Character. How to handle multiple solutions:
#'   \code{"first"} (default), \code{"all"}, \code{"common"} (2.1.0) or
#'   \code{"essential"}. \code{"common"} reports the product terms common to
#'   all minimal solutions, with the columns \code{non_common_terms} and
#'   \code{unique_terms}; \code{"essential"} is the former name of the same
#'   computation, kept for compatibility with the columns
#'   \code{selective_terms} and \code{unique_terms}.
#'   See \code{\link{qca_extract}} for details.
#' @param return_details Logical. If \code{TRUE} (default), returns both
#'   summary and detailed objects for use with \code{generate_report()}.
#' @param Yvar Deprecated. Use \code{outcome} instead.
#' @param Xvars Deprecated. Use \code{conditions} instead.
#' @param timeout \code{NULL} (default) or a positive number of seconds.
#'   When given, each call of \code{QCA::minimize()} runs in a separate R
#'   process (package \pkg{callr}) and is stopped after this many seconds; the
#'   setting is then reported with status \code{"timeout"} and the sweep
#'   continues. \code{NULL} applies no time limit, as in earlier versions. A
#'   time limit makes the results depend on the speed of the computer, so use
#'   it only when a minimization may not finish (for example with many
#'   conditions, sparse truth tables or contradictory rows).
#'
#' @return
#' If \code{return_details = FALSE}, a data frame with columns:
#' \itemize{
#'   \item \code{thrY} — threshold for Y
#'   \item \code{expression} — minimized solution expression
#'   \item \code{inclS} — solution consistency
#'   \item \code{covS} — solution coverage
#'   \item (additional columns depending on \code{extract_mode})
#'   \item \code{status}: \code{"ok"} (a solution was obtained),
#'     \code{"no_solution"}, \code{"trivial"} (every configuration is used, so
#'     the minimized expression is the constant 1; reported as
#'     "Trivial solution (all configurations used)"), \code{"timeout"} or
#'     \code{"error"} (QCA raised an error; see \code{reason}). Added in 2.1.0.
#'   \item \code{reason}: the message from QCA for settings without a
#'     solution, otherwise \code{NA}.
#' }
#'
#' If \code{return_details = TRUE}, a list with:
#' \itemize{
#'   \item \code{summary} — the data frame above
#'   \item \code{details} — per-Y-threshold list of
#'     \code{thrY}, \code{thrX_vec}, \code{truth_table}, \code{solution}
#' }
#'
#' Note that \code{return_details} changes the \emph{type} of the returned
#' object, not just its contents: with \code{TRUE} the summary table is at
#' \code{result$summary}, whereas with \code{FALSE} the summary table
#' \emph{is} the returned object and \code{result$summary} is \code{NULL}.
#' Code intended to work under both settings should branch on
#' \code{inherits(result, "data.frame")} (or simply always pass
#' \code{return_details = TRUE}) rather than assuming \code{result$summary}
#' exists.
#'
#' @section Reused results:
#' Within one call, threshold settings that produce exactly the same
#' binarized data (for example, adjacent thresholds finer than the
#' resolution of the data) give the same truth table and minimization, so
#' the result of the first such setting is reused for the others. The
#' reported results are the same as without reuse; a message reports how
#' many settings were reused. See Toyoda (2026, Section 3.2) on choosing the
#' sweep resolution.
#'
#' @section Case-level data in the result:
#' With \code{return_details = TRUE}, the result keeps the binarized data
#' of every case (\code{details[[i]]$dat_bin}) and the truth table objects,
#' which also hold case-level data. Do not share or publish the result
#' object itself when the data are confidential; share the summary table or
#' use \code{return_details = FALSE}.
#'
#' @references
#' Toyoda, Y. (2026). Threshold-sweep QCA: threshold dependence as an
#' analytical dimension. \emph{Quality & Quantity}, 60(6), 23739--23766.
#' \doi{10.1007/s11135-026-03092-3}
#'
#' @importFrom QCA truthTable minimize
#' @export
#' @examples
#' # Load sample data
#' data(sample_data)
#' 
#' # Set fixed thresholds for conditions
#' thrX <- c(X1 = 7, X2 = 7, X3 = 7)
#' 
#' # === Three Types of QCA Solutions ===
#' 
#' # 1. Complex Solution (default, QCA compatible)
#' #    Does not use logical remainders (most conservative)
#' result_comp <- otSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_range = 7,
#'   thrX = thrX
#'   # include = "" (default), dir.exp = NULL (default)
#' )
#' head(result_comp$summary)
#' 
#' # 2. Parsimonious Solution (include = "?")
#' #    Uses logical remainders without directional expectations
#' result_pars <- otSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_range = 7,
#'   thrX = thrX,
#'   include = "?"  # Include logical remainders
#' )
#' head(result_pars$summary)
#' 
#' # 3. Intermediate Solution (include = "?" + dir.exp)
#' #    Uses logical remainders with directional expectations
#' result_int <- otSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_range = 7,
#'   thrX = thrX,
#'   include = "?",
#'   dir.exp = c(1, 1, 1)  # All conditions expected positive
#' )
#' head(result_int$summary)
#' 
#' # === Threshold Sweep Example ===
#' 
#' # Sweep with complex solutions (default)
#' result_sweep <- otSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_range = 6:8,
#'   thrX = thrX
#' )
#' head(result_sweep$summary)
#' 
#' # Run with negated outcome (~Y)
#' # Analyzes conditions for Y < threshold
#' result_neg <- otSweep(
#'   dat = sample_data,
#'   outcome = "~Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_range = 6:8,
#'   thrX = thrX
#' )
#' head(result_neg$summary)
otSweep <- function(dat, 
                    outcome = NULL, conditions = NULL,
                    sweep_range, thrX,
                    pre_calibrated = NULL,
                    dir.exp = NULL, include = "",
                    incl.cut = 0.8, n.cut = 1, pri.cut = 0,
                    extract_mode = c("first", "all", "essential", "common"),
                    return_details = TRUE,
                    Yvar = NULL, Xvars = NULL,
                    timeout = NULL) {
  
  # === Backward compatibility for deprecated arguments ===
  if (!is.null(Yvar) && is.null(outcome)) {
    outcome <- Yvar
    warning("Argument 'Yvar' is deprecated. Use 'outcome' instead.",
            call. = FALSE)
  }
  if (!is.null(Xvars) && is.null(conditions)) {
    conditions <- Xvars
    warning("Argument 'Xvars' is deprecated. Use 'conditions' instead.",
            call. = FALSE)
  }
  
  # === Validate required arguments ===
  if (is.null(outcome)) {
    stop("Argument 'outcome' is required.")
  }
  if (is.null(conditions)) {
    stop("Argument 'conditions' is required.")
  }
  
  # === Handle negated outcome ===
  negate_outcome <- grepl("^~", outcome)
  outcome_clean <- sub("^~", "", outcome)
  
  # Validate outcome variable exists

  if (!outcome_clean %in% names(dat)) {
    stop("Variable '", outcome_clean, "' not found in data.")
  }
  
  # Validate condition variables exist
  missing_conds <- setdiff(conditions, names(dat))
  if (length(missing_conds) > 0) {
    stop("Condition variable(s) not found in data: ", 
         paste(missing_conds, collapse = ", "))
  }
  
  extract_mode <- match.arg(extract_mode)
  
  # Initialize output data frame based on extract_mode
  df_out <- data.frame(
    thrY       = numeric(0),
    expression = character(0),
    inclS      = numeric(0),
    covS       = numeric(0),
    n_solutions = integer(0),
    stringsAsFactors = FALSE
  )
  
  # Add columns based on extract_mode, then the status columns (2.1.0)
  term_cols <- mode_term_columns(extract_mode)
  for (cc in term_cols) df_out[[cc]] <- character(0)
  df_out$status <- character(0)
  df_out$reason <- character(0)
  
  details_list <- list()
  
  # Track thresholds with multiple solutions (for warning in "first" mode)
  multi_sol_thresholds <- c()
  sweep_fails <- character(0)
  warn_nonascii_names(conditions)
  
  # Handle dir.exp: scalar -> expand to vector; NULL is passed through

  # NULL -> parsimonious solution; c(1,1,...) -> intermediate solution
  local_dir.exp <- dir.exp
  if (!is.null(local_dir.exp) && length(local_dir.exp) == 1) {
    local_dir.exp <- rep(local_dir.exp[1], length(conditions))
    names(local_dir.exp) <- conditions
  } else if (!is.null(local_dir.exp) && is.null(names(local_dir.exp))) {
    names(local_dir.exp) <- conditions
  }

  # Validate pre_calibrated (once, before loop)
  validate_pre_calibrated(pre_calibrated, conditions, dat)

  check_timeout(timeout)
  cache <- new_sweep_cache()
  trivial_labels <- character(0)
  outcome_tt <- if (negate_outcome) "~Y" else "Y"

  for (thrY in sweep_range) {
    
    # Prepare data: binarize or pass through based on pre_calibrated
    dat_bin <- prepare_dat_bin(
      dat, outcome_clean, conditions,
      thrY, thrX,
      pre_calibrated = pre_calibrated
    )
    
    cell <- sweep_cell(dat_bin, outcome_tt, conditions,
                       incl.cut, n.cut, pri.cut, include, local_dir.exp,
                       extract_mode, timeout = timeout, cache = cache,
                       keep_objects = return_details)
    label <- paste0("thrY=", thrY)
    sweep_fails <- c(sweep_fails, sweep_fail_line(label, cell))
    if (cell$status == "trivial") trivial_labels <- c(trivial_labels, label)
    v <- sweep_row_values(cell, extract_mode)
    
    # Track multiple solutions (for warning)
    if (v$n_solutions > 1) {
      multi_sol_thresholds <- c(multi_sol_thresholds, thrY)
    }
    
    new_row <- data.frame(
      thrY        = thrY,
      expression  = v$expression,
      inclS       = v$inclS,
      covS        = v$covS,
      n_solutions = v$n_solutions,
      stringsAsFactors = FALSE
    )
    for (cc in term_cols) new_row[[cc]] <- v[[cc]]
    new_row$status <- v$status
    new_row$reason <- v$reason
    
    df_out <- rbind(df_out, new_row)
    
    if (return_details) {
      details_list[[as.character(thrY)]] <- list(
        thrY        = thrY,
        thrX_vec    = thrX,
        thrX_full   = full_thresholds(conditions, thrX, pre_calibrated),
        truth_table = cell$tt,
        solution    = cell$sol,
        dat_bin     = if (identical(cell$stage, "truthTable")) NULL else dat_bin,
        status      = cell$status
      )
    }
  }
  
  # Issue warning for multiple solutions
  if (length(multi_sol_thresholds) > 0) {
    warn_multiple_solutions(
      paste0("thrY = ", paste(multi_sol_thresholds, collapse = ", ")),
      extract_mode
    )
  }
  
  warn_trivial(trivial_labels)
  warn_sweep_failures(sweep_fails)
  message_reuse(cache, length(sweep_range))

  if (return_details) {
    result <- list(
      summary = df_out, 
      details = details_list,
      params = list(
        outcome = outcome,
        conditions = conditions,
        negate_outcome = negate_outcome,
        pre_calibrated = pre_calibrated,
        thrX = thrX,
        sweep_range = sweep_range,
        incl.cut = incl.cut,
        n.cut = n.cut,
        pri.cut = pri.cut,
        include = include,
        dir.exp = dir.exp,  # Store original value for reproducibility
        timeout = timeout
      )
    )
    class(result) <- c("otSweep_result", "tsqca_result", "list")
    return(result)
  }
  
  df_out
}


###############################################
# DTS (2D sweep)
###############################################

#' DTS: Two-dimensional X-Y threshold sweep
#'
#' Sweeps thresholds for multiple X variables and the outcome Y jointly.
#' For each combination of X thresholds and each candidate Y threshold, the
#' data are binarized and a crisp-set QCA is executed.
#'
#' @param dat Data frame containing the outcome and condition variables.
#' @param outcome Character. Outcome variable name. Supports negation with
#'   tilde prefix (e.g., \code{"~Y"}) following QCA package conventions.
#' @param conditions Character vector. Names of condition variables.
#' @param sweep_list_X Named list. Each element is a numeric vector of
#'   candidate thresholds for the corresponding X. Variables listed in
#'   \code{pre_calibrated} do not need a \code{sweep_list_X} entry.
#' @param sweep_range_Y Numeric vector. Candidate thresholds for Y.
#' @param pre_calibrated Character vector or \code{NULL}. Names of condition
#'   variables that have been pre-calibrated (e.g., via \code{QCA::calibrate()})
#'   and should be passed through to \code{QCA::truthTable()} without
#'   binarization. These variables must contain values in the \code{[0, 1]}
#'   range. Variables not listed here will be binarized using \code{sweep_list_X}
#'   thresholds as usual. Default is \code{NULL} (all variables binarized).
#'   Variables listed here are never swept: they are used as they are. To
#'   sweep a variable that holds membership scores, leave it out of this
#'   argument; it is then binarized at the thresholds you supply (for example
#'   0.3, 0.5, 0.7), like any other numeric variable.
#' @param dir.exp Directional expectations for \code{minimize}.
#'   If \code{NULL} (default), no directional expectations are applied.
#'   To compute the \strong{intermediate solution}, specify a numeric vector
#'   (1, 0, or -1 for each condition). Example: \code{dir.exp = c(1, 1, 1)}
#'   for three conditions all expected to contribute positively.
#' @param include Inclusion rule for \code{minimize}. 
#'   \code{""} (default, QCA compatible) computes the \strong{complex solution}
#'   without logical remainders.
#'   Use \code{"?"} to include logical remainders for \strong{parsimonious}
#'   (with \code{dir.exp = NULL}) or \strong{intermediate} solutions
#'   (with \code{dir.exp} specified).
#' @param incl.cut Consistency cutoff for \code{truthTable}.
#' @param n.cut Frequency cutoff for \code{truthTable}.
#' @param pri.cut PRI cutoff for \code{minimize}.
#' @param extract_mode Character. How to handle multiple solutions:
#'   \code{"first"} (default), \code{"all"}, \code{"common"} (2.1.0) or
#'   \code{"essential"}. \code{"common"} reports the product terms common to
#'   all minimal solutions, with the columns \code{non_common_terms} and
#'   \code{unique_terms}; \code{"essential"} is the former name of the same
#'   computation, kept for compatibility with the columns
#'   \code{selective_terms} and \code{unique_terms}.
#'   See \code{\link{qca_extract}} for details.
#' @param return_details Logical. If \code{TRUE} (default), returns both
#'   summary and detailed objects for use with \code{generate_report()}.
#' @param Yvar Deprecated. Use \code{outcome} instead.
#' @param Xvars Deprecated. Use \code{conditions} instead.
#' @param thrX_default Numeric or \code{NULL}. Threshold used to binarize any
#'   condition that is neither in \code{sweep_list_X} nor in
#'   \code{pre_calibrated} (added in 2.1.0, as in \code{ctSweepM()}). With
#'   \code{NULL} (default) every such condition must be listed, and the call
#'   stops otherwise.
#' @param timeout \code{NULL} (default) or a positive number of seconds.
#'   When given, each call of \code{QCA::minimize()} runs in a separate R
#'   process (package \pkg{callr}) and is stopped after this many seconds; the
#'   setting is then reported with status \code{"timeout"} and the sweep
#'   continues. \code{NULL} applies no time limit, as in earlier versions. A
#'   time limit makes the results depend on the speed of the computer, so use
#'   it only when a minimization may not finish (for example with many
#'   conditions, sparse truth tables or contradictory rows).
#' @param verbose \code{NULL} (default), \code{TRUE} or \code{FALSE}.
#'   Whether to report the number of threshold settings and show a progress
#'   bar. \code{NULL} shows them in interactive sessions when there are 500
#'   or more settings.
#'
#' @return
#' If \code{return_details = FALSE}, a data frame with columns:
#' \itemize{
#'   \item \code{combo_id} — index of threshold combination
#'   \item \code{thrY} — threshold for Y
#'   \item \code{thrX} — character summary of X thresholds
#'   \item \code{expression} — minimized solution expression
#'   \item \code{inclS} — solution consistency
#'   \item \code{covS} — solution coverage
#'   \item (additional columns depending on \code{extract_mode})
#'   \item \code{thr_<condition>}: numeric threshold used for each condition
#'     in that row (\code{NA} for pre-calibrated conditions). Added in 2.1.0.
#'   \item \code{status}: \code{"ok"} (a solution was obtained),
#'     \code{"no_solution"}, \code{"trivial"} (every configuration is used, so
#'     the minimized expression is the constant 1; reported as
#'     "Trivial solution (all configurations used)"), \code{"timeout"} or
#'     \code{"error"} (QCA raised an error; see \code{reason}). Added in 2.1.0.
#'   \item \code{reason}: the message from QCA for settings without a
#'     solution, otherwise \code{NA}.
#' }
#'
#' If \code{return_details = TRUE}, a list with:
#' \itemize{
#'   \item \code{summary} — the data frame above
#'   \item \code{details} — list of runs with
#'     \code{combo_id}, \code{thrY}, \code{thrX_vec},
#'     \code{truth_table}, \code{solution}
#' }
#'
#' Note that \code{return_details} changes the \emph{type} of the returned
#' object, not just its contents: with \code{TRUE} the summary table is at
#' \code{result$summary}, whereas with \code{FALSE} the summary table
#' \emph{is} the returned object and \code{result$summary} is \code{NULL}.
#' Code intended to work under both settings should branch on
#' \code{inherits(result, "data.frame")} (or simply always pass
#' \code{return_details = TRUE}) rather than assuming \code{result$summary}
#' exists.
#'
#' @section Reused results:
#' Within one call, threshold settings that produce exactly the same
#' binarized data (for example, adjacent thresholds finer than the
#' resolution of the data) give the same truth table and minimization, so
#' the result of the first such setting is reused for the others. The
#' reported results are the same as without reuse; a message reports how
#' many settings were reused. See Toyoda (2026, Section 3.2) on choosing the
#' sweep resolution.
#'
#' @section Case-level data in the result:
#' With \code{return_details = TRUE}, the result keeps the binarized data
#' of every case (\code{details[[i]]$dat_bin}) and the truth table objects,
#' which also hold case-level data. Do not share or publish the result
#' object itself when the data are confidential; share the summary table or
#' use \code{return_details = FALSE}.
#'
#' @section Sweeping several thresholds at once:
#' Toyoda (2026, Section 6) notes that the practical interpretability of
#' sweeps that vary two or more thresholds jointly has not been established:
#' as more thresholds vary, structural overlap across the grid may become
#' sparse, and the number of minimizations grows with the number of
#' threshold combinations. Define the grid ex ante, start with single-variable
#' sweeps, and expand the grid only while the results remain readable.
#'
#' @references
#' Toyoda, Y. (2026). Threshold-sweep QCA: threshold dependence as an
#' analytical dimension. \emph{Quality & Quantity}, 60(6), 23739--23766.
#' \doi{10.1007/s11135-026-03092-3}
#'
#' @importFrom QCA truthTable minimize
#' @examples
#' # Load sample data
#' data(sample_data)
#' 
#' # === Three Types of QCA Solutions ===
#' 
#' # Quick demonstration with 2 conditions
#' sweep_list_X <- list(X1 = 7, X2 = 7)
#' sweep_range_Y <- 7
#' 
#' # 1. Complex Solution (default, QCA compatible)
#' result_comp <- dtSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list_X = sweep_list_X,
#'   sweep_range_Y = sweep_range_Y
#'   # include = "" (default), dir.exp = NULL (default)
#' )
#' head(result_comp$summary)
#' 
#' # 2. Parsimonious Solution (include = "?")
#' result_pars <- dtSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list_X = sweep_list_X,
#'   sweep_range_Y = sweep_range_Y,
#'   include = "?"  # Include logical remainders
#' )
#' head(result_pars$summary)
#' 
#' # 3. Intermediate Solution (include = "?" + dir.exp)
#' result_int <- dtSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list_X = sweep_list_X,
#'   sweep_range_Y = sweep_range_Y,
#'   include = "?",
#'   dir.exp = c(1, 1)  # Positive expectations
#' )
#' head(result_int$summary)
#' 
#' # === Threshold Sweep Example ===
#' 
#' # Using 2 conditions and 2 threshold levels
#' sweep_list_X <- list(
#'   X1 = 6:7,
#'   X2 = 6:7
#' )
#' sweep_range_Y <- 6:7
#' 
#' # Run dual threshold sweep (complex solutions by default)
#' result_quick <- dtSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list_X = sweep_list_X,
#'   sweep_range_Y = sweep_range_Y
#' )
#' head(result_quick$summary)
#' 
#' \donttest{
#' # Full analysis with 3 conditions (81 combinations)
#' sweep_list_X_full <- list(
#'   X1 = 6:8,
#'   X2 = 6:8,
#'   X3 = 6:8
#' )
#' sweep_range_Y_full <- 6:8
#' 
#' result_full <- dtSweep(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_list_X = sweep_list_X_full,
#'   sweep_range_Y = sweep_range_Y_full
#' )
#' head(result_full$summary)
#' }
#' @export
dtSweep <- function(dat, 
                    outcome = NULL, conditions = NULL,
                    sweep_list_X, sweep_range_Y,
                    pre_calibrated = NULL,
                    dir.exp = NULL, include = "",
                    incl.cut = 0.8, n.cut = 1, pri.cut = 0,
                    extract_mode = c("first", "all", "essential", "common"),
                    return_details = TRUE,
                    Yvar = NULL, Xvars = NULL,
                    thrX_default = NULL, timeout = NULL,
                    verbose = NULL) {
  
  # === Backward compatibility for deprecated arguments ===
  if (!is.null(Yvar) && is.null(outcome)) {
    outcome <- Yvar
    warning("Argument 'Yvar' is deprecated. Use 'outcome' instead.",
            call. = FALSE)
  }
  if (!is.null(Xvars) && is.null(conditions)) {
    conditions <- Xvars
    warning("Argument 'Xvars' is deprecated. Use 'conditions' instead.",
            call. = FALSE)
  }
  
  # === Validate required arguments ===
  if (is.null(outcome)) {
    stop("Argument 'outcome' is required.")
  }
  if (is.null(conditions)) {
    stop("Argument 'conditions' is required.")
  }
  
  # === Handle negated outcome ===
  negate_outcome <- grepl("^~", outcome)
  outcome_clean <- sub("^~", "", outcome)
  
  # Validate outcome variable exists
  if (!outcome_clean %in% names(dat)) {
    stop("Variable '", outcome_clean, "' not found in data.")
  }
  
  # Validate condition variables exist
  missing_conds <- setdiff(conditions, names(dat))
  if (length(missing_conds) > 0) {
    stop("Condition variable(s) not found in data: ", 
         paste(missing_conds, collapse = ", "))
  }
  
  extract_mode <- match.arg(extract_mode)
  check_condition_names(conditions)
  check_timeout(timeout)
  
  # === Every condition needs a threshold (2.1.0) ===
  # A condition that is neither in sweep_list_X nor pre_calibrated used to be
  # binarized at NA, so every setting failed with "Missing values" and was
  # reported as "No solution". It is now held at thrX_default, or the call
  # stops with a clear message, as in ctSweepM().
  uncovered <- setdiff(conditions, c(names(sweep_list_X), pre_calibrated))
  if (length(uncovered) > 0 && is.null(thrX_default)) {
    stop("Condition(s) not covered by 'sweep_list_X', 'pre_calibrated', or ",
         "'thrX_default': ", paste(uncovered, collapse = ", "), ".\n",
         "Every condition needs a threshold. Either add them to ",
         "'sweep_list_X' as fixed values (for example ",
         paste(paste0(uncovered, " = 7"), collapse = ", "), "), ",
         "or supply 'thrX_default' to binarize them all at one value.",
         call. = FALSE)
  }
  
  combo_X <- expand.grid(
    sweep_list_X,
    KEEP.OUT.ATTRS  = FALSE,
    stringsAsFactors = FALSE
  )
  
  # Initialize output data frame based on extract_mode
  df_out <- data.frame(
    combo_id    = integer(0),
    thrY        = numeric(0),
    thrX        = character(0),
    expression  = character(0),
    inclS       = numeric(0),
    covS        = numeric(0),
    n_solutions = integer(0),
    stringsAsFactors = FALSE
  )
  
  # Add columns based on extract_mode, then the status columns (2.1.0)
  term_cols <- mode_term_columns(extract_mode)
  for (cc in term_cols) df_out[[cc]] <- character(0)
  df_out$status <- character(0)
  df_out$reason <- character(0)
  
  details_list <- list()
  
  # Handle dir.exp: scalar -> expand to vector; NULL is passed through
  # NULL -> parsimonious solution; c(1,1,...) -> intermediate solution
  local_dir.exp <- dir.exp
  if (!is.null(local_dir.exp) && length(local_dir.exp) == 1) {
    local_dir.exp <- rep(local_dir.exp[1], length(conditions))
    names(local_dir.exp) <- conditions
  } else if (!is.null(local_dir.exp) && is.null(names(local_dir.exp))) {
    names(local_dir.exp) <- conditions
  }

  # Validate pre_calibrated (once, before loop)
  validate_pre_calibrated(pre_calibrated, conditions, dat)

  # Warn if pre_calibrated variable is also a sweep target in sweep_list_X
  if (!is.null(pre_calibrated)) {
    swept_vars <- names(sweep_list_X)[
      sapply(sweep_list_X, function(x) length(x) > 1)
    ]
    conflict <- intersect(pre_calibrated, swept_vars)
    if (length(conflict) > 0) {
      warning("Variable(s) ", paste(conflict, collapse = ", "),
              " are both pre_calibrated and in sweep_list_X. ",
              "Pre-calibrated values will be used; sweep thresholds ignored. ",
              "To sweep a variable at membership-score thresholds instead, ",
              "remove it from 'pre_calibrated'.",
              call. = FALSE)
    }
  }

  # Track combinations with multiple solutions (for warning in "first" mode)
  multi_sol_combos <- c()
  sweep_fails <- character(0)
  warn_nonascii_names(conditions)
  
  combo_id <- 1L
  cache <- new_sweep_cache()
  trivial_labels <- character(0)
  thr_rows <- list()
  outcome_tt <- if (negate_outcome) "~Y" else "Y"
  n_settings <- nrow(combo_X) * length(sweep_range_Y)
  progress <- sweep_progress(n_settings, verbose, "dtSweep")
  
  for (i in seq_len(nrow(combo_X))) {
    
    thrX_vec <- as.numeric(combo_X[i, ])
    names(thrX_vec) <- names(combo_X)
    thrX_label <- paste(names(thrX_vec), thrX_vec,
                        sep = "=", collapse = ", ")
    
    # Thresholds for every condition: swept or fixed in sweep_list_X,
    # thrX_default for the others, NA for pre-calibrated conditions.
    thrX_full <- vapply(conditions, function(x) {
      if (!is.null(pre_calibrated) && x %in% pre_calibrated) NA_real_
      else if (x %in% names(thrX_vec)) unname(thrX_vec[x])
      else as.numeric(thrX_default)
    }, numeric(1))
    
    for (thrY in sweep_range_Y) {
      
      # Prepare data: binarize or pass through based on pre_calibrated
      dat_bin <- prepare_dat_bin(
        dat, outcome_clean, conditions,
        thrY, thrX_full,
        pre_calibrated = pre_calibrated
      )
      
      cell <- sweep_cell(dat_bin, outcome_tt, conditions,
                         incl.cut, n.cut, pri.cut, include, local_dir.exp,
                         extract_mode, timeout = timeout, cache = cache,
                         keep_objects = return_details)
      label <- paste0("combination ", combo_id, ", thrY=", thrY)
      sweep_fails <- c(sweep_fails, sweep_fail_line(label, cell))
      if (cell$status == "trivial") trivial_labels <- c(trivial_labels, label)
      v <- sweep_row_values(cell, extract_mode)
      
      # Track multiple solutions
      if (v$n_solutions > 1) {
        multi_sol_combos <- c(multi_sol_combos, 
                              paste0("combo_id=", combo_id, ", thrY=", thrY))
      }
      
      new_row <- data.frame(
        combo_id    = combo_id,
        thrY        = thrY,
        thrX        = thrX_label,
        expression  = v$expression,
        inclS       = v$inclS,
        covS        = v$covS,
        n_solutions = v$n_solutions,
        stringsAsFactors = FALSE
      )
      for (cc in term_cols) new_row[[cc]] <- v[[cc]]
      new_row$status <- v$status
      new_row$reason <- v$reason
      
      df_out <- rbind(df_out, new_row)
      thr_rows[[length(thr_rows) + 1L]] <- thrX_full
      
      if (return_details) {
        details_list[[length(details_list) + 1L]] <- list(
          combo_id    = combo_id,
          thrY        = thrY,
          thrX_vec    = thrX_vec,
          thrX_full   = thrX_full,
          truth_table = cell$tt,
          solution    = cell$sol,
          dat_bin     = if (identical(cell$stage, "truthTable")) NULL else dat_bin,
          status      = cell$status
        )
      }
      progress$tick()
    }
    
    combo_id <- combo_id + 1L
  }
  progress$close()
  
  # Numeric threshold columns, one per condition (2.1.0). The status columns
  # stay last.
  status_cols <- df_out[c("status", "reason")]
  df_out$status <- NULL
  df_out$reason <- NULL
  df_out <- add_threshold_columns(df_out, thr_rows, conditions, pre_calibrated)
  df_out <- cbind(df_out, status_cols)
  
  # Issue warning for multiple solutions
  if (length(multi_sol_combos) > 0) {
    warn_multiple_solutions(
      paste0(length(multi_sol_combos), " combination(s)"),
      extract_mode
    )
  }
  
  warn_trivial(trivial_labels)
  warn_sweep_failures(sweep_fails)
  message_reuse(cache, n_settings)

  if (return_details) {
    result <- list(
      summary = df_out, 
      details = details_list,
      params = list(
        outcome = outcome,
        conditions = conditions,
        negate_outcome = negate_outcome,
        pre_calibrated = pre_calibrated,
        sweep_list_X = sweep_list_X,
        sweep_range_Y = sweep_range_Y,
        thrX_default = thrX_default,
        incl.cut = incl.cut,
        n.cut = n.cut,
        pri.cut = pri.cut,
        include = include,
        dir.exp = dir.exp,
        timeout = timeout
      )
    )
    class(result) <- c("dtSweep_result", "tsqca_result", "list")
    return(result)
  }
  
  df_out
}
