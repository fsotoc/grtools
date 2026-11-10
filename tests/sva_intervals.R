library(grtools)
# Small deterministic fitted-parameter fixture: no optimization or resampling.
local({
  pars <- c(0, 0, 1, 0, 0, 0, 1, 0,
            1, 1, 0, 1, 1, 0, 1, 1, 0.1, 1, 1, 0.2,
            2, 0.5, 0, 1, 0, 1)
  samples <- matrix(rep(pars, each=4), nrow=4)
  samples[, 7] <- c(0.8, 1.1, 1.5, 1.9)
  samples[, 21] <- c(1.5, 2, 2.5, 3)
  saved_samples <- samples
  fit <- structure(list(fullpars=pars, means=matrix(pars[1:8], 4, byrow=TRUE),
                        restrictions="GRTapas", N=1, indpar=list(a2=1)), class="grt_wind_fit")
  boot <- structure(list(samples=samples, cis=NULL), class="model_samples")
  recorded <- new.env()
  # Capture the actual plotted line and band while rendering to a temporary PDF.
  invisible(capture.output(trace("plot.default", where=asNamespace("graphics"),
    tracer=substitute({ assign("line", list(x=x, y=y), envir=REC) }, list(REC=recorded)), print=FALSE)))
  invisible(capture.output(trace("polygon", where=asNamespace("graphics"),
    tracer=substitute({ assign("band", list(x=x, y=y), envir=REC) }, list(REC=recorded)), print=FALSE)))
  path <- tempfile(fileext=".pdf")
  grDevices::pdf(path)
  on.exit({
    grDevices::dev.off()
    invisible(capture.output(untrace("plot.default", where=asNamespace("graphics"))))
    invisible(capture.output(untrace("polygon", where=asNamespace("graphics"))))
    unlink(path)
  })
  set.seed(42)
  rng <- .Random.seed
  y <- seq(0.02, -0.02, by=-0.01)
  for (model_type in 1:2) {
    if (model_type == 2) fit$restrictions <- c("GRTapas", "r3x2")
    for (sub in list("group", 1)) for (curve in c("SvA", "SvM")) for (alpha in c(.05, .01)) {
      sensitivity <- if (identical(sub, "group")) {
        function(y, p) grtools:::sva_d_prime_cond(y, p)
      } else {
        function(y, p) grtools:::sva_d_prime_cond_ind(y, p, sub, model_type)
      }
      original <- vapply(y, sensitivity, numeric(1), p=pars)
      replicates <- vapply(y, function(z) apply(samples, 1, function(p) sensitivity(z, p)), numeric(4))
      run <- function(method=NULL) {
        args <- list(x=fit, bootstrap_samples=boot, sub=sub, curve=curve,
                     range_fact=.02, alpha=alpha, log_scale=TRUE)
        if (!is.null(method)) args$method <- method
        result <- withVisible(do.call(sva_curve, args))
        stopifnot(is.null(result$value), !result$visible)
        list(line=recorded$line, band=recorded$band)
      }
      default <- run()
      percentile <- run("percentile")
      normal <- run("normal")
      quantiles <- apply(replicates, 2, quantile, probs=c(alpha/2, 1-alpha/2))
      margin <- qnorm(1-alpha/2) * apply(replicates, 2, sd)
      stopifnot(identical(default, percentile),
        identical(normal$line, percentile$line),
        identical(normal$band$x, percentile$band$x),
        isTRUE(all.equal(normal$line$y, original)),
        isTRUE(all.equal(percentile$band$y, c(quantiles[1, ], rev(quantiles[2, ])))),
        isTRUE(all.equal(normal$band$y, c(original-margin, rev(original+margin)))),
        all(normal$band$y[1:5] <= original),
        all(rev(normal$band$y[6:10]) >= original))
    }
  }
  expect_error <- function(expr, pattern) {
    msg <- tryCatch({ force(expr); NA_character_ }, error=conditionMessage)
    stopifnot(!is.na(msg), grepl(pattern, msg))
  }
  for (sub in list("group", 1)) {
    expect_error(sva_curve(fit, boot, sub=sub, method="bad"), "arg")
    one <- boot
    one$samples <- samples[1, , drop=FALSE]
    expect_error(sva_curve(fit, one, sub=sub, method="normal"), "at least two")
    bad <- boot
    bad$samples[1, 7] <- NA_real_
    expect_error(sva_curve(fit, bad, sub=sub, method="normal"), "finite")
  }
  stopifnot(identical(samples, saved_samples), identical(rng, .Random.seed))
})
