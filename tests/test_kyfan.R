# Run with Rscript or source(), using a relative or absolute path.
files <- vapply(sys.frames(), function(frame) {
  if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1L]
}, character(1))
files <- files[nzchar(files)]
input <- if (length(files)) tail(files, 1L) else {
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(arg)) stop("Run this test with source() or Rscript.")
  sub("^--file=", "", arg[1L])
}
if (!file.exists(input) && file.exists(basename(input))) input <- basename(input)
root <- dirname(dirname(normalizePath(input, mustWork = TRUE)))
source(file.path(root, "R", "simulation_core.R"))
source(file.path(root, "R", "kyfan_test.R"))

near <- function(x, y) isTRUE(all.equal(unname(x), unname(y),
                                       tolerance = 1e-11, check.attributes = FALSE))

# Every split is at least as extreme as the observed one; both minimum ties count.
X <- matrix(c(.1, .3), 2)
Y <- matrix(c(.6, 1.2), 2)
assignments <- t(combn(4, 2))
fit <- kyfan_permutation(X, Y, ks = 1, assignments = assignments)
stopifnot(fit$p_value == 1, fit$exceedances == 6)

# A zero relative tolerance preserves the original direct comparison rule.
strict <- kyfan_permutation(X, Y, ks = 1, assignments = assignments,
                            keep_spectra = TRUE, relative_tolerance = 0)
stopifnot(strict$tie_tolerance == 0,
          strict$p_value == (1 + sum(strict$perm_spectra[, 1] >= strict$observed[1])) / 7)

# Identical samples have zero covariance difference, so every order has p = 1.
set.seed(7)
X <- matrix(rnorm(12), 4, 3)
for (scale in c(1, 1e-100, 1e100)) {
  same <- method_kyfan(scale * X, scale * X, k = 1:3, B = 199, seed = 17)
  stopifnot(all(same$p_value == 1))
}

# Compare all balanced splits with independent cov()/SVD calculations.
set.seed(103)
X <- matrix(rnorm(12), 4, 3)
Y <- matrix(rnorm(12), 4, 3)
Z <- rbind(X, Y)
assignments <- t(combn(8, 4))
reference <- function(ii) {
  D <- cov(Z[ii, , drop = FALSE]) - cov(Z[-ii, , drop = FALSE])
  cumsum(svd(D, nu = 0, nv = 0)$d)
}
observed <- reference(1:4)
permuted <- t(apply(assignments, 1, reference))
fit <- kyfan_permutation(X, Y, ks = 1:3, assignments = assignments, keep_spectra = TRUE)
stopifnot(near(fit$observed, observed), near(fit$perm_spectra, permuted))
# Independent enumeration with roundoff tolerance includes the identity/complement ties.
reference_p <- (1 + colSums(sweep(permuted, 2, observed - 1e-12, ">="))) / 71
stopifnot(near(fit$p_value, reference_p))

# Common rescaling preserves p-values and scales statistics/tolerances by c^2.
for (scale in c(1e-100, 1e100, -3)) {
  scaled <- kyfan_permutation(scale * X, scale * Y, ks = 1:3, assignments = assignments)
  stopifnot(identical(fit$p_value, scaled$p_value),
            near(scaled$statistic / scale^2, fit$statistic),
            near(scaled$tie_tolerance / scale^2, fit$tie_tolerance))
}

# The supplied-data interface and simulation engine use one shared tail rule.
slads_set_seed(23)
core <- kyfan_permutation(X, Y, ks = 1:3, B = 99)
wrapped <- method_kyfan(X, Y, k = 1:3, B = 99, seed = 23)
stopifnot(identical(core$p_value, wrapped$p_value),
          identical(unname(core$exceedances), wrapped$summary$exceedances),
          identical(unname(core$tie_tolerance), wrapped$summary$tie_tolerance))

# Constant data and invalid tolerances.
zero <- matrix(0, 2, 1)
stopifnot(method_kyfan(zero, zero, B = 9)$p_value == 1)
for (tol in list(-1, 1, NA_real_, Inf, numeric(), c(0, 1), 0i)) {
  result <- tryCatch(kyfan_permutation(X, Y, B = 9, relative_tolerance = tol), error = identity)
  stopifnot(inherits(result, "error"))
}
cat("PASS: Ky-Fan covariance, exhaustive permutations, numerical ties, scale invariance, and shared p-values.\n")
