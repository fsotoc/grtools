# grtools
**R package for the analysis of perceptual independence using general recognition theory.**

**grtools** provides functions for the following analyses:

1. Model-based analyses of separability and independence with GRT-wIND (Soto et al., 2015) for the 2x2 identification experiment.
2. Model-based analyses of separability and independence with traditional GRT models for the 2x2 identification experiment (Ashby & Soto, 2015).
3. Summary statistics analysis (i.e. Kadlec's MSDA; see Kadlec & Townsend, 1992) for the 2x2 identification experiment.
4. Summary statistics analysis for the 2x2 Garner filtering task (Ashby & Maddox, 1994).
5. Parametric bootstrap sampling and confidence intervals for fitted GRT-wIND models (see `bootstrap_sample` and `confidence_interval`; Soto et al., 2021).
6. Sensitivity-versus-awareness and sensitivity-versus-metacognition curves for fitted GRTapas models (see `sva_curve`, with `curve = "SvA"` or `curve = "SvM"`; Pournaghdali et al., 2023).

A tutorial introduction to GRT analyses using **grtools** can be found in [this *Frontiers In Psychology* paper](http://journal.frontiersin.org/article/10.3389/fpsyg.2017.00696/full). Please use the following reference when you report analyses performed using **grtools**:

Soto, F. A., Zheng, E., & Ashby, F. G. (2017). Testing separability and independence of perceptual dimensions with general recognition theory: A tutorial and new R package (grtools). *Frontiers in Psychology, 8*:696.

**Note that this package is still under development. We welcome your comments, feature requests, bug reports, etc.**

# Installation

Of course, you will need R, which you can download [here](http://cran.rstudio.com/). It is also a good idea to install RStudio, which you can download [here](http://www.rstudio.com/products/rstudio/download/).

## 1. Installing pre-requisites
**grtools** requires [Rcpp](http://cran.r-project.org/web/packages/Rcpp/index.html) to work, which in turn requires a development environment with a suitable compiler. If you already have this, go to step 2.

If you do not have a C++ compiler installed, see the [Rcpp FAQ](http://cran.r-project.org/web/packages/Rcpp/vignettes/Rcpp-FAQ.pdf), particularly points 1.2 and 1.3. More detailed instructions on how to install the compiler can be found [here](https://thecoatlessprofessor.com/programming/cpp/r-compiler-tools-for-rcpp-on-macos/) for Mac OS X, and [here](https://cran.r-project.org/bin/windows/Rtools/) for Windows.


## 2. Installing grtools
The easiest way to install **grtools** and its dependencies is using devtools. Open RStudio or R, and in the console type:

```R
install.packages("devtools")
devtools::install_github("fsotoc/grtools", dependencies="Imports")
```

After installation, type the following in the R console:

```R
library(grtools)
?grtools
```

This will open a document that includes links to help documentation for each of the main analyses included in **grtools** (including examples). Sometimes the command ```?grtools``` produces an error instead of displaying the documentation. Simply quitting and re-opening R typically solves this problem.

## New Functionality

### Bootstrap sampling and confidence intervals
For fitted GRT-wIND models, bootstrap sampling can be obtained with:

```R
bootstrap_samples <- bootstrap_sample(fitted_model, N_rows = lapply(cmats, rowSums), N = 100, n_cores = 1)
bootstrap_samples$cis
```

Confidence intervals can also be computed directly from a sample matrix using:

```R
confidence_interval(input_matrix, alpha = 0.05) # percentile (default)
confidence_interval(input_matrix, mle_pars = fitted_model$fullpars, method = "normal")
```

Request normal intervals directly with
`bootstrap_sample(fitted_model, N_rows = lapply(cmats, rowSums), N = 100, n_cores = 1, method = "normal")`.
This changes only the interval calculation. Percentile intervals use bootstrap
quantiles and need not contain the original estimate. Normal intervals use the
original estimate plus or minus `qnorm(1-alpha/2) * sd(samples)`; they assume an
approximately normal sampling distribution and negligible bias. They are not
necessarily preferable for skewed distributions or parameters near boundaries.

All bootstrap parameter samples and original estimates are already retained, so
save and reload results to change intervals without repeating model estimation:

```R
saveRDS(bootstrap_samples, "bootstrap-results.rds")
saved <- readRDS("bootstrap-results.rds")
confidence_interval(saved$samples, mle_pars = saved$cis[1, ], method = "normal")

# Small standalone example using a saved matrix
samples <- cbind(a = c(1, 2, 3, 4), b = c(4, 6, 8, 10))
saveRDS(samples, "bootstrap-matrix.rds")
samples <- readRDS("bootstrap-matrix.rds")
estimates <- c(a = 2, b = 6) # original fit, not bootstrap means
confidence_interval(samples, estimates)
confidence_interval(samples, estimates, alpha = 0.01, method = "normal")
```

RNG state is not automatically recorded. For provenance, call `set.seed()` and
save `.Random.seed`, `RNGkind()`, and `sessionInfo()` before bootstrap sampling.
A parent seed alone does not reproduce parallel worker streams. Retaining the
actual samples allows exact interval recomputation regardless of the backend.

### SvA and SvM curves for GRTapas
For fitted GRTapas models:

```R
# Group-level SvA (default)
sva_curve(fitted_model, bootstrap_samples)

# Group-level SvM
sva_curve(fitted_model, bootstrap_samples, curve = "SvM")

# Individual-level SvA or SvM
sva_curve(fitted_model, bootstrap_samples, sub = 1)
sva_curve(fitted_model, bootstrap_samples, sub = 1, curve = "SvM")

# Normal pointwise bands, using the same bootstrap samples
sva_curve(fitted_model, bootstrap_samples, method = "normal")
sva_curve(fitted_model, bootstrap_samples, sub = 1, curve = "SvM", method = "normal")
```

The curve's `method` is selected independently of `bootstrap_sample()` and defaults
to `"percentile"`. Normal bands are centered on the original fitted conditional
sensitivity at each curve point, using the bootstrap standard deviation of that
quantity. These are pointwise intervals, not simultaneous coverage of the whole
curve. Changing the method reuses the samples and leaves the fitted curve and
horizontal axis unchanged.

References
----------
Ashby, F. G., & Maddox, W. T. (1994). A response time theory of separability and integrality in speeded classification. *Journal of Mathematical Psychology, 38*(4), 423-466.

Ashby, F. G., & Soto, F. A. (2015). Multidimensional signal detection theory. In J. R. Busemeyer, J. T. Townsend, Z. J. Wang, & A. Eidels (Eds.), *Oxford handbook of computational and mathematical psychology* (pp. 13-34). Oxford University Press: New York, NY.

Kadlec, H., & Townsend, J. T. (1992). Signal detection analyses of multidimensional interactions. In F. G. Ashby
(Ed.), *Multidimensional models of perception and cognition* (pp. 181–231). Hillsdale, NJ: Erlbaum.

Soto, F. A., Musgrave, R., Vucovich, L., & Ashby, F. G. (2015). General recognition theory with individual differences: A new method for examining perceptual and decisional interactions with an application to face perception. *Psychonomic Bulletin & Review, 22*(1), 88-111.

Soto, F. A., Zheng, E., & Ashby, F. G. (2017). Testing separability and independence of perceptual dimensions with general recognition theory: A tutorial and new R package (grtools). *Frontiers in Psychology, 8*:696.

Soto, F. A., Stewart, R. A., Hosseini, S., Hays, J., & Beevers, C. G. (2021). A computational account of the mechanisms underlying face perception biases in depression. *Journal of Abnormal Psychology, 130*(5), 443.

Pournaghdali, A., Schwartz, B. L., Hays, J., & Soto, F. A. (2023). Sensitivity vs. awareness curve: A novel model-based analysis to uncover the processes underlying nonconscious perception. *Psychonomic Bulletin & Review, 30*(2), 553-563.
