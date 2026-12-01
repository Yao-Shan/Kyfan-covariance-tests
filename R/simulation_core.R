# Data generators and fixed-order Ky-Fan permutation tests (base R).

# Derive seeds from scenario/repetition/purpose tags, independent of worker count.
slads_seed <- function(master, ...) {
  key <- paste(..., collapse = "|")
  h <- as.double(master %% 2147483646)
  for (v in utf8ToInt(key)) h <- (131 * h + v) %% 2147483646
  as.integer(h + 1)
}

# Set reproducible RNG algorithms and seed.
slads_set_seed <- function(seed) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
}

# Paper covariance designs C1--C4; SPIKE10 is an extra spectral scenario.
slads_covariance <- function(p, model = "C1") {
  stopifnot(p >= 5L, p == as.integer(p))
  if (model == "C1")
    return(diag(p))
  if (model == "C2")
    return(0.5^abs(outer(seq_len(p), seq_len(p), "-")))
  if (model == "C3")
    return(diag(c(rep(4, 5), rep(1, p - 5))))
  if (model == "C4") {
    stopifnot(p %% 2L == 0L)
    S <- diag(p)
    start <- 1L
    # Blocks of size 4, then 2, with within-block correlation 0.6.
    for (d in c(4L, rep(2L, (p - 4L) / 2L))) {
      ii <- seq.int(start, length.out = d)
      S[ii, ii] <- 0.4 * diag(d) + 0.6
      start <- start + d
    }
    return(S)
  }
  if (model == "SPIKE10")
    return(diag(c(10, rep(1, p - 1))))
  stop("Unknown covariance model: ", model)
}

# Symmetric positive-definite square root of Sigma.
slads_sqrt <- function(Sigma) {
  e <- eigen(Sigma, symmetric = TRUE)
  stopifnot(min(e$values) > 0)
  tcrossprod(sweep(e$vectors, 2L, sqrt(e$values), "*"), e$vectors)
}

# Draw independent rows with the target covariance; T/E/G share a scale within each row.
# Laws: N normal, T t8, E exponential mixture, G gamma mixture, L logistic.
slads_draw <- function(n, law, sqrt_sigma) {
  p <- ncol(sqrt_sigma)
  if (law == "L") {
    Z <- matrix(rlogis(n * p), n, p) * sqrt(3) / pi
  } else {
    Z <- matrix(rnorm(n * p), n, p)
    scale <- switch(
      law,
      N = rep(1, n),
      T = sqrt(6 / rchisq(n, 8)),
      E = sqrt(rexp(n)),
      G = sqrt(rgamma(n, shape = 3, scale = 1 / 3)),
      stop("Unknown standardized law: ", law)
    )
    # R recycles the row scales across columns.
    Z <- Z * scale
  }
  Z %*% sqrt_sigma
}

# Cumulative sums of descending absolute eigenvalues; position k is the Ky-Fan norm.
kyfan_curve <- function(D) cumsum(sort(
  abs(eigen(D, symmetric = TRUE, only.values = TRUE)$values), decreasing = TRUE
))

# Test prespecified orders on two m x p samples, sharing permutations across orders.
# Optional assignments: one row of first-group indices per permutation; overrides B.
# Return separate, unadjusted p-values for each order.
kyfan_permutation <- function(X, Y, ks = c(1L, 3L), B = 1000L,
                             keep_spectra = FALSE, assignments = NULL,
                             relative_tolerance = 100 * .Machine$double.eps) {
  stopifnot(
    is.matrix(X), is.matrix(Y), nrow(X) == nrow(Y), ncol(X) == ncol(Y),
    all(is.finite(X)), all(is.finite(Y))
  )
  m <- nrow(X)
  p <- ncol(X)
  stopifnot(m > 1L, length(ks) > 0L, all(is.finite(ks)),
    all(ks >= 1L & ks <= p), all(ks == trunc(ks)))
  stopifnot(is.numeric(relative_tolerance), !is.complex(relative_tolerance),
    length(relative_tolerance) == 1L, is.finite(relative_tolerance),
    relative_tolerance >= 0, relative_tolerance < 1)
  ks <- sort(unique(as.integer(ks)))
  if (is.null(assignments)) {
    stopifnot(length(B) == 1L, is.finite(B), B >= 1L, B == as.integer(B))
  } else {
    stopifnot(is.matrix(assignments), ncol(assignments) == m, nrow(assignments) >= 1L,
      all(is.finite(assignments)), all(assignments == trunc(assignments)),
      all(assignments >= 1L & assignments <= 2L * m))
    B <- nrow(assignments)
  }
  Z <- rbind(X, Y)
  # Pooled centering improves stability without changing group covariances.
  Z <- sweep(Z, 2L, colMeans(Z), "-")
  total_sum <- colSums(Z)
  total_cross <- crossprod(Z)
  spectrum <- function(ii) {
    A <- Z[ii, , drop = FALSE]
    a <- colSums(A)
    b <- total_sum - a
    AA <- crossprod(A)
    # Group-centered covariance difference, with denominator m - 1.
    D <- (2 * AA - total_cross - (tcrossprod(a) - tcrossprod(b)) / m) / (m - 1)
    kyfan_curve(D)
  }
  observed <- spectrum(seq_len(m))
  out <- matrix(NA_real_, B, if (keep_spectra) p else length(ks))
  for (b in seq_len(B)) {
    ii <- if (is.null(assignments)) {
      sample.int(2L * m, m, replace = FALSE)
    } else {
      assignments[b, ]
    }
    if (!is.null(assignments)) {
      stopifnot(!anyDuplicated(ii))
    }
    v <- spectrum(ii)
    out[b, ] <- if (keep_spectra) v else v[ks]
  }
  chosen <- if (keep_spectra) out[, ks, drop = FALSE] else out
  # Use the covariance scale to include numerical ties, even near a zero difference.
  # This scale changes by c^2 under common rescaling; zero requests strict comparisons.
  tolerance <- rep(0, length(ks))
  if (relative_tolerance > 0) {
    covariance_scale <- kyfan_curve(total_cross / (m - 1))[ks]
    tolerance <- relative_tolerance * pmax(abs(observed[ks]), covariance_scale)
  }
  exceedances <- colSums(sweep(chosen, 2L, observed[ks] - tolerance, ">="))
  pv <- (1 + exceedances) / (B + 1)
  names(pv) <- paste0("k", ks)
  # Scale statistic/perm by sqrt(m); observed/perm_spectra remain unscaled.
  list(p_value = pv, statistic = setNames(sqrt(m) * observed[ks], names(pv)), observed = observed,
    perm = sqrt(m) * chosen, perm_spectra = if (keep_spectra) out else NULL, B = B, ks = ks,
    exceedances = setNames(exceedances, names(pv)),
    tie_tolerance = setNames(sqrt(m) * tolerance, names(pv)),
    relative_tolerance = relative_tolerance)
}
