library(grtools)
samples <- cbind(a = c(1, 2, 3, 5), b = c(3, 6, 8, 11), c = c(2, 4, 7, 9))
estimates <- c(a = 2, b = 6, c = 5)
expect_error <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
  stopifnot(!is.na(msg), grepl(pattern, msg))
}
for (alpha in c(0.05, 0.01)) {
  percentile <- confidence_interval(samples, estimates, alpha = alpha)
  stopifnot(identical(percentile, confidence_interval(samples, estimates, alpha = alpha, method = "percentile")))
  stopifnot(identical(unname(percentile), unname(rbind(estimates,
    apply(samples, 2, quantile, probs = alpha/2),
    apply(samples, 2, quantile, probs = 1-alpha/2)))))
  stopifnot(identical(confidence_interval(samples)[1, ], colMeans(samples)))
  normal <- confidence_interval(samples, estimates, alpha = alpha, method = "normal")
  margin <- qnorm(1-alpha/2) * apply(samples, 2, sd)
  stopifnot(isTRUE(all.equal(unname(normal), unname(rbind(estimates, estimates-margin, estimates+margin)))),
    all(normal[2, ] <= estimates), all(normal[3, ] >= estimates),
    isTRUE(all.equal((normal[2, ] + normal[3, ])/2, estimates)))
  for (selection in list(c(3, 1), c("c", "a"), 2, "b", c(3, 2, 1))) {
    selected <- samples[, selection, drop = FALSE]
    expected <- normal[, colnames(selected), drop = FALSE]
    stopifnot(identical(confidence_interval(samples, estimates[c(2, 3, 1)], selection, alpha, "normal"), expected),
      identical(confidence_interval(samples, unname(estimates), selection, alpha, "normal"), expected),
      identical(confidence_interval(samples, estimates[colnames(selected)], selection, alpha, "normal"), expected))
    if (ncol(selected) < ncol(samples)) stopifnot(identical(
      confidence_interval(samples, unname(estimates[colnames(selected)]), selection, alpha, "normal"), expected))
  }
  vector_ci <- confidence_interval(samples[, 1], estimates[1], alpha = alpha, method = "normal")
  stopifnot(identical(unname(vector_ci), unname(normal[, 1, drop = FALSE])))
}
expect_error(confidence_interval(samples, method = "normal"), "mle_pars.*explicitly")
expect_error(confidence_interval(samples, 1:2, method = "normal"), "one estimate")
expect_error(confidence_interval(samples, c(x=1, y=2, z=3), method = "normal"), "Names.*mle_pars")
expect_error(confidence_interval(samples[1, , drop=FALSE], estimates, method="normal"), "at least two")
expect_error(confidence_interval(c(1, NA), 1, method="normal"), "finite")
expect_error(confidence_interval(c(1, Inf), 1, method="normal"), "finite")
expect_error(confidence_interval(c("1", "2"), 1, method="normal"), "numeric")
expect_error(confidence_interval(samples, c(1, Inf, 2), method="normal"), "finite numeric")
expect_error(confidence_interval(samples, estimates, alpha=0, method="normal"), "alpha")
expect_error(confidence_interval(samples, estimates, col_selection="missing", method="normal"), "existing columns")
expect_error(confidence_interval(samples, estimates, method="unknown"), "arg")
stopifnot(all(confidence_interval(c(1, 1), 2, method="normal") == 2))
# CI calculations neither create nor advance RNG state.
if (exists(".Random.seed", .GlobalEnv)) rm(".Random.seed", envir=.GlobalEnv)
invisible(confidence_interval(samples, estimates, method="normal"))
stopifnot(!exists(".Random.seed", .GlobalEnv))
set.seed(27)
state <- .Random.seed
invisible(confidence_interval(samples, estimates))
invisible(confidence_interval(samples, estimates, method="normal"))
stopifnot(identical(state, .Random.seed))
# Exercise the bootstrap wrapper with a deterministic sampler, without model fits.
env <- new.env(parent = asNamespace("grtools"))
wrapper <- getS3method("bootstrap_sample", "grt_wind_fit")
environment(wrapper) <- env
env$bsample <- function(...) samples
fit <- list(fullpars = estimates)
p <- wrapper(fit, N_rows=10, N=4, n_cores=1)
n <- wrapper(fit, N_rows=10, N=4, n_cores=1, method="normal")
stopifnot(identical(p$samples, n$samples), identical(names(n), c("samples", "cis")),
  identical(n$cis, confidence_interval(samples, estimates, method="normal")),
  identical(p$cis, confidence_interval(samples, estimates)), identical(state, .Random.seed))
