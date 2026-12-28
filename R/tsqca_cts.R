###############################################
# CTS (single) and CTS (multiple)
# v0.3.0: QCA-compatible argument names + negated outcome support
###############################################

#' CTS (single): Single-condition threshold sweep
#'
#' Performs a threshold sweep for one focal condition X. For each threshold
#' in \code{sweep_range}, the outcome Y and all X variables are binarized
#' using user-specified thresholds, and a crisp-set QCA is executed.
#'
#' @param dat Data frame containing the outcome and condition variables.
#' @param outcome Character. Outcome variable name. Supports negation with
#'   tilde prefix (e.g., \code{"~Y"}) following QCA package conventions.
#' @param conditions Character vector. Names of condition variables.
#' @param sweep_var Character. Name of the condition to be swept.
#'   Must be one of \code{conditions}.
#' @param sweep_range Numeric vector. Candidate thresholds for \code{sweep_var}.
#' @param thrY Numeric. Threshold for Y (fixed).
#' @param thrX_default Numeric. Default threshold for non-swept X variables.
#'   Variables listed in \code{pre_calibrated} do not require this threshold.
#' @param pre_calibrated Character vector or \code{NULL}. Names of condition
#'   variables that have been pre-calibrated (e.g., via \code{QCA::calibrate()})
#'   and should be passed through to \code{QCA::truthTable()} without
#'   binarization. These variables must contain values in the \code{[0, 1]}
#'   range. Variables not listed here will be binarized using \code{thrX_default}
#'   as usual. Default is \code{NULL} (all variables binarized).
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
#' @param incl.cut Consistency cutoff for \code{\link[QCA]{truthTable}}.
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
#'   \item \code{threshold} — swept threshold for \code{sweep_var}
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
#'   \item \code{details} — per-threshold list of
#'     \code{threshold}, \code{thrX_vec}, \code{truth_table}, \code{solution}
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
#' # === Three Types of QCA Solutions ===
#' 
#' # 1. Complex Solution (default, QCA compatible)
#' result_comp <- ctSweepS(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_var = "X3",
#'   sweep_range = 7,
#'   thrY = 7,
#'   thrX_default = 7
#'   # include = "" (default), dir.exp = NULL (default)
#' )
#' head(result_comp$summary)
#' 
#' # 2. Parsimonious Solution (include = "?")
#' result_pars <- ctSweepS(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_var = "X3",
#'   sweep_range = 7,
#'   thrY = 7,
#'   thrX_default = 7,
#'   include = "?"  # Include logical remainders
#' )
#' head(result_pars$summary)
#' 
#' # 3. Intermediate Solution (include = "?" + dir.exp)
#' result_int <- ctSweepS(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_var = "X3",
#'   sweep_range = 7,
#'   thrY = 7,
#'   thrX_default = 7,
#'   include = "?",
#'   dir.exp = c(1, 1, 1)  # All conditions expected positive
#' )
#' head(result_int$summary)
#' 
#' # === Threshold Sweep Example ===
#' 
#' # Run single condition threshold sweep on X3 (complex solutions by default)
#' result <- ctSweepS(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_var = "X3",
#'   sweep_range = 6:8,
#'   thrY = 7,
#'   thrX_default = 7
#' )
#' head(result$summary)
#' 
#' # Run with negated outcome (~Y)
#' result_neg <- ctSweepS(
#'   dat = sample_data,
#'   outcome = "~Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_var = "X3",
#'   sweep_range = 6:8,
#'   thrY = 7,
#'   thrX_default = 7
#' )
#' head(result_neg$summary)
ctSweepS <- function(dat, 
                     outcome = NULL, conditions = NULL,
                     sweep_var, sweep_range,
                     thrY, thrX_default = 7,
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
  check_timeout(timeout)
  
  if (!sweep_var %in% conditions) {
    stop("sweep_var must be one of conditions.")
  }
  
  # Initialize output data frame based on extract_mode
  df_out <- data.frame(
    threshold   = numeric(0),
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

  cache <- new_sweep_cache()
  trivial_labels <- character(0)
  outcome_tt <- if (negate_outcome) "~Y" else "Y"

  for (thr in sweep_range) {
    
    # vector of thresholds for all X
    thrX_vec <- rep(thrX_default, length(conditions))
    names(thrX_vec) <- conditions
    thrX_vec[sweep_var] <- thr
    
    # Prepare data: binarize or pass through based on pre_calibrated
    dat_bin <- prepare_dat_bin(
      dat, outcome_clean, conditions,
      thrY, thrX_vec,
      pre_calibrated = pre_calibrated
    )
    
    cell <- sweep_cell(dat_bin, outcome_tt, conditions,
                       incl.cut, n.cut, pri.cut, include, local_dir.exp,
                       extract_mode, timeout = timeout, cache = cache,
                       keep_objects = return_details)
    label <- paste0("X thr=", thr)
    sweep_fails <- c(sweep_fails, sweep_fail_line(label, cell))
    if (cell$status == "trivial") trivial_labels <- c(trivial_labels, label)
    v <- sweep_row_values(cell, extract_mode)
    
    # Track multiple solutions
    if (v$n_solutions > 1) {
      multi_sol_thresholds <- c(multi_sol_thresholds, thr)
    }
    
    new_row <- data.frame(
      threshold   = thr,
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
      details_list[[as.character(thr)]] <- list(
        threshold   = thr,
        thrX_vec    = thrX_vec,
        thrX_full   = full_thresholds(conditions, thrX_vec, pre_calibrated),
        truth_table = cell$tt,
        solution    = cell$sol,
        dat_bin     = if (identical(cell$stage, "truthTable")) NULL else dat_bin,
        status      = cell$status
      )
    }
  }
  
  df_out <- df_out[order(df_out$threshold), ]
  
  # Issue warning for multiple solutions
  if (length(multi_sol_thresholds) > 0) {
    warn_multiple_solutions(
      paste0("threshold = ", paste(multi_sol_thresholds, collapse = ", ")),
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
        sweep_var = sweep_var,
        sweep_range = sweep_range,
        thrY = thrY,
        thrX_default = thrX_default,
        incl.cut = incl.cut,
        n.cut = n.cut,
        pri.cut = pri.cut,
        include = include,
        dir.exp = dir.exp,  # Store original value for reproducibility
        timeout = timeout
      )
    )
    class(result) <- c("ctSweepS_result", "tsqca_result", "list")
    return(result)
  }
  
  df_out
}


###############################################
# CTS (multiple)
###############################################

#' CTS (multiple): Multi-condition threshold sweep
#'
#' Performs a grid search over thresholds of multiple X variables.
#' For each combination of thresholds in \code{sweep_list}, the outcome Y
#' and all X variables are binarized, and a crisp-set QCA is executed.
#'
#' @param dat Data frame containing the outcome and condition variables.
#' @param outcome Character. Outcome variable name. Supports negation with
#'   tilde prefix (e.g., \code{"~Y"}) following QCA package conventions.
#' @param conditions Character vector. Names of condition variables.
#' @param sweep_list Named list. Each element is a numeric vector of
#'   candidate thresholds for the corresponding X. Names must match
#'   \code{conditions}. Variables listed in \code{pre_calibrated} do not
#'   need a \code{sweep_list} entry. Every condition must receive a threshold
#'   from one of \code{sweep_list}, \code{pre_calibrated}, or
#'   \code{thrX_default}; a condition covered by none of these raises an
#'   error. To hold a condition at a fixed value while sweeping others, give
#'   it a length-one entry (e.g. \code{list(SPV = 6:8, PRD = 7)}).
#' @param thrY Numeric. Threshold for Y (fixed).
#' @param thrX_default Numeric or \code{NULL}. Threshold used to binarize any
#'   condition that appears in neither \code{sweep_list} nor
#'   \code{pre_calibrated}, mirroring the argument of the same name in
#'   \code{\link{ctSweepS}}. Default is \code{NULL}, in which case such a
#'   condition is an error rather than being silently dropped.
#' @param pre_calibrated Character vector or \code{NULL}. Names of condition
#'   variables that have been pre-calibrated (e.g., via \code{QCA::calibrate()})
#'   and should be passed through to \code{QCA::truthTable()} without
#'   binarization. These variables must contain values in the \code{[0, 1]}
#'   range. Variables not listed here will be binarized using \code{sweep_list}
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
#' @param verbose \code{NULL} (default), \code{TRUE} or \code{FALSE}.
#'   Whether to report the number of threshold settings and show a progress
#'   bar. \code{NULL} shows them in interactive sessions when there are 500
#'   or more settings.
#'
#' @return
#' If \code{return_details = FALSE}, a data frame with columns:
#' \itemize{
#'   \item \code{combo_id} — index of the threshold combination
#'   \item \code{threshold} — character string summarizing thresholds,
#'     e.g. \code{"X1=6, X2=7, X3=7"}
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
#'   \item \code{details} — per-combination list of
#'     \code{combo_id}, \code{thrX_vec}, \code{truth_table}, \code{solution}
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
#' @export
#' @examples
#' # Load sample data
#' data(sample_data)
#' 
#' # === Three Types of QCA Solutions ===
#' 
#' # Quick demonstration with 2 conditions
#' sweep_list <- list(X1 = 7, X2 = 7)
#' 
#' # 1. Complex Solution (default, QCA compatible)
#' result_comp <- ctSweepM(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list = sweep_list,
#'   thrY = 7
#'   # include = "" (default), dir.exp = NULL (default)
#' )
#' head(result_comp$summary)
#' 
#' # 2. Parsimonious Solution (include = "?")
#' result_pars <- ctSweepM(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list = sweep_list,
#'   thrY = 7,
#'   include = "?"  # Include logical remainders
#' )
#' head(result_pars$summary)
#' 
#' # 3. Intermediate Solution (include = "?" + dir.exp)
#' result_int <- ctSweepM(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list = sweep_list,
#'   thrY = 7,
#'   include = "?",
#'   dir.exp = c(1, 1)  # Positive expectations
#' )
#' head(result_int$summary)
#' 
#' # === Threshold Sweep Example ===
#' 
#' # Using 2 conditions and 2 threshold levels
#' sweep_list <- list(
#'   X1 = 6:7,
#'   X2 = 6:7
#' )
#' 
#' # Run multiple condition threshold sweep (complex solutions by default)
#' result_quick <- ctSweepM(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list = sweep_list,
#'   thrY = 7
#' )
#' head(result_quick$summary)
#' 
#' # Run with negated outcome (~Y)
#' result_neg <- ctSweepM(
#'   dat = sample_data,
#'   outcome = "~Y",
#'   conditions = c("X1", "X2"),
#'   sweep_list = sweep_list,
#'   thrY = 7
#' )
#' head(result_neg$summary)
#' 
#' \donttest{
#' # Full multi-condition analysis (27 combinations)
#' sweep_list_full <- list(
#'   X1 = 6:8,
#'   X2 = 6:8,
#'   X3 = 6:8
#' )
#' 
#' result_full <- ctSweepM(
#'   dat = sample_data,
#'   outcome = "Y",
#'   conditions = c("X1", "X2", "X3"),
#'   sweep_list = sweep_list_full,
#'   thrY = 7
#' )
#' head(result_full$summary)
#' }
ctSweepM <- function(dat, 
                     outcome = NULL, conditions = NULL,
                     sweep_list, thrY,
                     thrX_default = NULL,
                     pre_calibrated = NULL,
                     dir.exp = NULL, include = "",
                     incl.cut = 0.8, n.cut = 1, pri.cut = 0,
                     extract_mode = c("first", "all", "essential", "common"),
                     return_details = TRUE,
                     Yvar = NULL, Xvars = NULL,
                     timeout = NULL, verbose = NULL) {
  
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
  
  # === Validate coverage of all conditions (Issue: silent "No solution") ===
  # Every condition must get a binarization threshold from somewhere: either
  # sweep_list (swept or held at a fixed value), pre_calibrated (already fuzzy),
  # or thrX_default. A condition covered by none of these previously had no
  # column created in dat_bin at all, which made truthTable() fail and produced
  # "No solution" in every cell with no error or warning.
  uncovered <- setdiff(conditions, c(names(sweep_list), pre_calibrated))
  if (length(uncovered) > 0 && is.null(thrX_default)) {
    stop("Condition(s) not covered by 'sweep_list', 'pre_calibrated', or ",
         "'thrX_default': ", paste(uncovered, collapse = ", "), ".\n",
         "Every condition needs a threshold. Either add them to 'sweep_list' ",
         "as fixed values (e.g. sweep_list = list(",
         paste(names(sweep_list)[1], " = ", 
               if (length(sweep_list) > 0) paste0(min(sweep_list[[1]]), ":", max(sweep_list[[1]])) else "6:8",
               sep = ""),
         ", ", paste(paste0(uncovered, " = 7"), collapse = ", "), ")), ",
         "or supply 'thrX_default' to binarize them all at one value.",
         call. = FALSE)
  }
  
  combo_mat <- expand.grid(
    sweep_list,
    KEEP.OUT.ATTRS  = FALSE,
    stringsAsFactors = FALSE
  )
  
  n_combos <- nrow(combo_mat)
  
  # Initialize output data frame based on extract_mode
  df_out <- data.frame(
    combo_id    = seq_len(n_combos),
    threshold   = NA_character_,
    expression  = NA_character_,
    inclS       = NA_real_,
    covS        = NA_real_,
    n_solutions = NA_integer_,
    stringsAsFactors = FALSE
  )
  
  # Add columns based on extract_mode, then the status columns (2.1.0)
  term_cols <- mode_term_columns(extract_mode)
  for (cc in term_cols) df_out[[cc]] <- NA_character_
  df_out$status <- NA_character_
  df_out$reason <- NA_character_
  
  details_list <- list()
  
  # Track combinations with multiple solutions (for warning in "first" mode)
  multi_sol_combos <- c()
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

  # Warn if pre_calibrated variable is also a sweep target in sweep_list
  if (!is.null(pre_calibrated)) {
    swept_vars <- names(sweep_list)[
      sapply(sweep_list, function(x) length(x) > 1)
    ]
    conflict <- intersect(pre_calibrated, swept_vars)
    if (length(conflict) > 0) {
      warning("Variable(s) ", paste(conflict, collapse = ", "),
              " are both pre_calibrated and in sweep_list. ",
              "Pre-calibrated values will be used; sweep thresholds ignored. ",
              "To sweep a variable at membership-score thresholds instead, ",
              "remove it from 'pre_calibrated'.",
              call. = FALSE)
    }
  }

  cache <- new_sweep_cache()
  trivial_labels <- character(0)
  thr_rows <- list()
  progress <- sweep_progress(n_combos, verbose, "ctSweepM")

  for (i in seq_len(n_combos)) {
    
    thrX_vec <- as.numeric(combo_mat[i, ])
    names(thrX_vec) <- names(combo_mat)
    
    thrX_label <- paste(names(thrX_vec), thrX_vec,
                        sep = "=", collapse = ", ")
    
    # Prepare data: binarize or pass through based on pre_calibrated
    # Note: prepare_dat_bin uses conditions (all vars); thrX_vec covers sweep_list vars only.
    # For conditions not in sweep_list, they are handled via pre_calibrated or thrX_vec lookup.
    dat_bin <- data.frame(Y = qca_bin(dat[[outcome_clean]], thrY))
    thrX_full <- stats::setNames(rep(NA_real_, length(conditions)), conditions)
    for (x in conditions) {
      if (!is.null(pre_calibrated) && x %in% pre_calibrated) {
        dat_bin[[x]] <- dat[[x]]
      } else if (x %in% names(thrX_vec)) {
        dat_bin[[x]] <- qca_bin(dat[[x]], thrX_vec[x])
        thrX_full[x] <- thrX_vec[x]
      } else {
        # Not swept and not pre-calibrated: fall back to thrX_default.
        # Guaranteed non-NULL here by the validation above.
        dat_bin[[x]] <- qca_bin(dat[[x]], thrX_default)
        thrX_full[x] <- thrX_default
      }
    }
    thr_rows[[i]] <- thrX_full
    
    # Determine outcome string for truthTable (with ~ if negated)
    outcome_tt <- if (negate_outcome) "~Y" else "Y"
    
    cell <- sweep_cell(dat_bin, outcome_tt, conditions,
                       incl.cut, n.cut, pri.cut, include, local_dir.exp,
                       extract_mode, timeout = timeout, cache = cache,
                       keep_objects = return_details)
    label <- paste0("combination ", i)
    sweep_fails <- c(sweep_fails, sweep_fail_line(label, cell))
    if (cell$status == "trivial") trivial_labels <- c(trivial_labels, label)
    v <- sweep_row_values(cell, extract_mode)
    
    # Track multiple solutions
    if (v$n_solutions > 1) {
      multi_sol_combos <- c(multi_sol_combos, i)
    }
    
    df_out$threshold[i]   <- thrX_label
    df_out$expression[i]  <- v$expression
    df_out$inclS[i]       <- v$inclS
    df_out$covS[i]        <- v$covS
    df_out$n_solutions[i] <- v$n_solutions
    for (cc in term_cols) df_out[[cc]][i] <- v[[cc]]
    df_out$status[i] <- v$status
    df_out$reason[i] <- v$reason
    
    if (return_details) {
      details_list[[i]] <- list(
        combo_id    = i,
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
  message_reuse(cache, n_combos)

  if (return_details) {
    result <- list(
      summary = df_out, 
      details = details_list,
      params = list(
        outcome = outcome,
        conditions = conditions,
        negate_outcome = negate_outcome,
        pre_calibrated = pre_calibrated,
        sweep_list = sweep_list,
        thrY = thrY,
        thrX_default = thrX_default,
        incl.cut = incl.cut,
        n.cut = n.cut,
        pri.cut = pri.cut,
        include = include,
        dir.exp = dir.exp,  # Store original value for reproducibility
        timeout = timeout
      )
    )
    class(result) <- c("ctSweepM_result", "tsqca_result", "list")
    return(result)
  }
  
  df_out
}
