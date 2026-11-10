#' Calculate confidence intervals from a matrix of parameter samples
#'
#' Takes as input a NxK matrix of parameter samples, with K parameters in columns and N 
#' samples in rows and, for each column, it computes a (1-alpha)\% two-sided confidence interval 
#' for that parameter using a percentile or normal-approximation method.
#' 
#' @param input_matrix The NxK input matrix, composed of N rows of K parameter vectors.
#' @param mle_pars Optional vector of parameter estimates associated with each
#' selected column. If omitted, estimates are computed from \code{input_matrix}
#' as column means (or the scalar mean for a vector input) for percentile intervals.
#' Required for normal intervals: named estimates are matched to selected column names
#' (names must be unique); otherwise a full-length vector follows the original column
#' order, or a shorter vector must follow the selected column order.
#' @param col_selection An optional vector of column indexes (e.g., \code{c(1,2,3,7:20)})
#' or column names (e.g., \code{c("A1B1_mean_A","A2B1_mean_B")}) for which the confidence interval
#' will be computed. If not provided, confidence intervals for all parameters are reported.
#' @param alpha Error probability parameter used to create (1-alpha)*100\% two-sided confidence
#' interval. Defaults to 0.05 (95\% confidence interval).
#' @param method Interval method: \code{"percentile"} (default) or \code{"normal"}.
#' @return A matrix including maximum likelihood estimates of each selected parameter, plus
#' lower and upper limits of the confidence interval.
#' 
#' @details Percentile intervals use the alpha/2 and 1-alpha/2 sample quantiles
#' and are not guaranteed to contain the original estimate. Normal intervals use
#' the original estimate plus or minus \code{stats::qnorm(1-alpha/2)} times
#' the bootstrap standard error, computed with \code{stats::sd}. They require at
#' least two finite bootstrap replicates, finite numeric estimates, and 0 < alpha < 1.
#' The normal approximation assumes an approximately normal sampling distribution
#' and negligible bias, with bootstrap variability representing sampling uncertainty.
#' It is not automatically preferable to percentile intervals, particularly for
#' skewed distributions or parameters near a boundary. No bias correction is used.
#' Validation of these requirements applies to the normal method; percentile behavior
#' is retained for compatibility.
#' For more details, see Carpenter and Bithell (2000).
#' 
#' @references 
#' Carpenter, J., & Bithell, J. (2000). Bootstrap confidence intervals: when, which, what? A practical guide for medical statisticians. Statistics in medicine, 19(9), 1141-1164.
#' 
#' @examples
#' # create a matrix of data that is ordered columnwise:
#' data <- matrix(c(161,41,66,32,24,147,64,65,37,41,179,43,14,62,22,202,
#' 26,82,67,25,8,188,54,50,34,75,172,19,7,103,14,176,
#' 117,64,89,30,11,186,69,34,21,81,176,22,10,98,30,162,
#' 168,57,47,28,15,203,33,49,58,54,156,32,9,96,9,186,
#' 169,53,53,25,34,168,69,29,38,48,180,34,19,44,60,177),nrow=5, ncol=16, byrow=TRUE)
#' 
#' #calculating 95\% confidence interval for all data
#' ci_data <- confidence_interval(data, alpha=0.05)
#' samples <- cbind(a = c(1, 2, 3, 4), b = c(4, 6, 8, 10))
#' estimates <- c(a = 2, b = 6)
#' confidence_interval(samples, estimates)
#' confidence_interval(samples, estimates, method = "normal")
#' 
#' 
#' @export
confidence_interval <- function(input_matrix, mle_pars = NULL, col_selection = NULL, alpha = 0.05,
                                method = c("percentile", "normal")){
  method <- match.arg(method)
  if (method == "normal") {
    if (!is.numeric(input_matrix) || !(is.null(dim(input_matrix)) || is.matrix(input_matrix))) {
      stop("'input_matrix' must be a numeric vector or matrix for normal intervals")
    }
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
      stop("'alpha' must be a finite number strictly between 0 and 1")
    }
    if (is.null(mle_pars)) {
      stop("'mle_pars' must be supplied explicitly for normal intervals")
    }
    if (!is.numeric(mle_pars) || !is.null(dim(mle_pars)) || any(!is.finite(mle_pars))) {
      stop("'mle_pars' must be a finite numeric vector for normal intervals")
    }
  }
  cn <- NULL
  
  if (is.null(dim(input_matrix))) {
    input_matrix <- matrix(input_matrix, ncol = 1)
  }
  
  # if no columns were selected, do all of them
  if (is.null(col_selection)){
    col_selection <- 1:ncol(input_matrix)
  }
  
  # keep column names if given
  if (is.character(colnames(input_matrix))){
    if (is.character(col_selection)){
      cn <- col_selection
    } else {
      cn <- colnames(input_matrix)[col_selection]
    }
  }
  
  if (method == "normal") {
    # Resolve the selection once, so full-length estimates follow the same order.
    indices <- tryCatch(seq_len(ncol(input_matrix))[col_selection], error = function(e) NULL)
    if (is.character(col_selection)) indices <- match(col_selection, colnames(input_matrix))
    if (!length(indices) || anyNA(indices) || any(indices < 1L | indices > ncol(input_matrix))) {
      stop("'col_selection' must select existing columns for normal intervals")
    }
    if (!length(mle_pars) || !(length(mle_pars) %in% c(ncol(input_matrix), length(indices)))) {
      stop("'mle_pars' must have one estimate per input column or per selected column")
    }
    selected_names <- colnames(input_matrix)[indices]
    if (!is.null(names(mle_pars)) && !is.null(selected_names)) {
      if (anyNA(names(mle_pars)) || any(names(mle_pars) == "") || anyDuplicated(names(mle_pars)) ||
          anyDuplicated(colnames(input_matrix)) || anyNA(match(selected_names, names(mle_pars)))) {
        stop("Names of 'mle_pars' must uniquely identify every selected parameter")
      }
      mle_pars <- mle_pars[match(selected_names, names(mle_pars))]
    } else if (length(mle_pars) == ncol(input_matrix)) {
      mle_pars <- mle_pars[indices]
    } else if (length(mle_pars) != length(indices)) {
      stop("'mle_pars' must have one estimate per input column or per selected column")
    }
    col_selection <- indices
  }
  input_matrix <- input_matrix[, col_selection, drop = FALSE]
  
  # deal with case of a single vector
  if (method == "normal") {
    if (nrow(input_matrix) < 2L) {
      stop("Normal intervals require at least two bootstrap replicates")
    }
    if (any(!is.finite(input_matrix))) {
      stop("Selected bootstrap samples must contain only finite values for normal intervals")
    }
    mle <- mle_pars
    se <- apply(input_matrix, 2, stats::sd)
    margin <- stats::qnorm(1 - alpha / 2) * se
    ci_low <- mle - margin
    ci_high <- mle + margin
    if (any(!is.finite(c(ci_low, ci_high)))) {
      stop("Normal confidence limits are not finite; check 'alpha' and parameter scales")
    }
    if (is.null(cn) && ncol(input_matrix) == 1L) cn <- "parameter"
  } else if (is.vector(input_matrix) || (is.matrix(input_matrix) && ncol(input_matrix) == 1)) {
    vec <- as.vector(input_matrix)
    # get parameter estimates and bounds of the confidence interval
    mle <- if (is.null(mle_pars)) mean(vec) else mle_pars
    ci_low <- quantile(vec, probs=alpha/2)
    ci_high <- quantile(vec, probs=1-alpha/2)
    if (is.null(cn)) {
      cn <- if (!is.null(colnames(input_matrix))) colnames(input_matrix) else "parameter"
    }
  } else {
    # get parameter estimates and bounds of the confidence interval
    mle <- if (is.null(mle_pars)) colMeans(input_matrix) else mle_pars
    ci_low <- apply(input_matrix, 2, quantile, probs=alpha/2)
    ci_high <- apply(input_matrix, 2, quantile, probs=1-alpha/2)
    if (is.null(cn)) {
      cn <- colnames(input_matrix)
    }
  }
  
  final_matrix <- matrix(c(mle, ci_low, ci_high), nrow = 3, byrow=T)
  colnames(final_matrix) <- cn
  rownames(final_matrix) <- c("Estimate:", 
                              paste((1-alpha)*100,"% confidence interval, lower bound:", sep=""), 
                              paste((1-alpha)*100,"% confidence interval, upper bound:", sep=""))
  
  return(final_matrix)
}
