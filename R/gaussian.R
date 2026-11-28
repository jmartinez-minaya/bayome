# Posterior of linear combinations of the latent field, from INLA's Gaussian
# approximation, without INLA::inla.posterior.sample().
#
# With `control.compute = list(config = TRUE)` INLA stores, for every
# hyperparameter configuration c it integrates over, the Gaussian
# approximation of the latent field x | theta_c ~ N(mean_c, Q_c^{-1}) and the
# log posterior of theta_c. With int_strategy = "eb" there is one
# configuration; otherwise the posterior is a mixture with weights
# proportional to exp(log posterior).
#
# A linear combination a = W' x (for example beta_jk = mu_k + u_jk, one column
# of W per feature) then has, within configuration c,
#   mean   W' mean_c
#   var    w' Q_c^{-1} w = || L_c^{-1} P_c w ||^2,   P_c' L_c L_c' P_c = Q_c,
# so one sparse Cholesky factorisation gives exact means, variances,
# quantiles and P(a > 0). The selected inverse INLA stores (`Qinv`) is not
# enough: it only holds the covariances on the sparsity pattern of the
# factor, and pairs such as (mu_k, u_jk) are often outside it.
#
# Draws (needed only for the median over features) are
#   x = mean_c + P_c' L_c^{-T} z,   z ~ N(0, I),
# the same Gaussian INLA samples from, drawn with R's random number generator
# (so set.seed() makes them reproducible).

# Gaussian approximation(s) of the latent field of an INLA fit run with
# config = TRUE.
.bm_latent_gaussian <- function(fit) {
  cfg <- fit$misc$configs
  if (is.null(cfg) || !length(cfg$config)) {
    stop("The INLA fit has no stored configurations (config = TRUE).", call. = FALSE)
  }
  ct <- cfg$contents
  n_lat <- nrow(cfg$config[[1]]$Q)
  lp <- vapply(cfg$config, function(z) z$log.posterior, numeric(1))
  w <- exp(lp - max(lp))
  comps <- lapply(cfg$config, function(z) {
    # INLA stores one triangle of the symmetric precision matrix.
    Q <- methods::as(z$Q, "CsparseMatrix")
    uplo <- if (any(Matrix::tril(Q, -1)@x != 0)) "L" else "U"
    Q <- Matrix::forceSymmetric(Q, uplo = uplo)
    mean <- if (length(z$improved.mean) == n_lat) z$improved.mean else z$mean
    list(mean = as.numeric(mean), theta = z$theta,
         chol = Matrix::Cholesky(Q, perm = TRUE, LDL = FALSE))
  })
  # The linear predictor, when listed in `contents`, comes first and is not
  # part of Q.
  list(contents = ct, offset = sum(ct$length) - n_lat, n = n_lat,
       weights = w / sum(w), configs = comps)
}

# Position in the latent field of elements `index` of component `tag`.
.bm_latent_index <- function(g, tag, index) {
  k <- match(tag, g$contents$tag)
  if (is.na(k)) stop(sprintf("Component `%s` not found in the INLA fit.", tag), call. = FALSE)
  if (any(index < 1 | index > g$contents$length[k])) {
    stop(sprintf("Index out of range for component `%s`.", tag), call. = FALSE)
  }
  g$contents$start[k] + index - 1L - g$offset
}

# Sparse matrix W (latent x m) of m linear combinations. `terms` is a list of
# list(tag, index, weight); `index` and `weight` are recycled to length m, so
# combination j adds weight[j] * x[tag][index[j]]. Zero weights are dropped.
.bm_lincombs <- function(g, m, terms) {
  i <- j <- x <- list()
  for (t in terms) {
    idx <- rep_len(t$index, m)
    wt <- rep_len(if (is.null(t$weight)) 1 else t$weight, m)
    keep <- wt != 0
    i[[length(i) + 1]] <- .bm_latent_index(g, t$tag, idx[keep])
    j[[length(j) + 1]] <- seq_len(m)[keep]
    x[[length(x) + 1]] <- wt[keep]
  }
  Matrix::sparseMatrix(i = unlist(i), j = unlist(j), x = unlist(x),
                       dims = c(g$n, m))
}

# Means and standard deviations of W' x within each configuration
# (m x configurations matrices).
.bm_lincomb_moments <- function(g, W, block = 2000) {
  m <- ncol(W)
  M <- S <- matrix(NA_real_, m, length(g$configs))
  for (c in seq_along(g$configs)) {
    cc <- g$configs[[c]]
    M[, c] <- as.numeric(Matrix::crossprod(W, cc$mean))
    for (b in split(seq_len(m), ceiling(seq_len(m) / block))) {
      Z <- Matrix::solve(cc$chol, Matrix::solve(cc$chol, W[, b, drop = FALSE],
                                                system = "P"), system = "L")
      S[b, c] <- sqrt(Matrix::colSums(Z^2))
    }
  }
  list(mean = M, sd = S)
}

# Posterior summaries of W' x: mean, sd, 95% interval, P(> 0) and lfsr.
# Exact for the Gaussian approximation(s), mixed over configurations.
.bm_lincomb_summary <- function(g, W) {
  mo <- .bm_lincomb_moments(g, W)
  w <- g$weights
  M <- mo$mean
  S <- mo$sd
  mean <- as.numeric(M %*% w)
  sd <- sqrt(pmax(as.numeric((S^2 + M^2) %*% w) - mean^2, 0))
  p_pos <- as.numeric(stats::pnorm(M / S) %*% w)
  p_pos <- pmin(pmax(p_pos, 0), 1)
  data.frame(coef = mean, stderr = sd,
             lower_95 = .bm_mixture_quantile(M, S, w, 0.025),
             upper_95 = .bm_mixture_quantile(M, S, w, 0.975),
             prob_positive = p_pos, lfsr = pmin(p_pos, 1 - p_pos))
}

# Quantile p of mixtures of normals (one per row of M, S), by bisection.
.bm_mixture_quantile <- function(M, S, w, p) {
  if (ncol(M) == 1) return(as.numeric(M + stats::qnorm(p) * S))
  lo <- apply(M - 10 * S, 1, min)
  hi <- apply(M + 10 * S, 1, max)
  for (it in seq_len(60)) {
    mid <- (lo + hi) / 2
    below <- as.numeric(stats::pnorm((mid - M) / S) %*% w) < p
    lo[below] <- mid[below]
    hi[!below] <- mid[!below]
  }
  (lo + hi) / 2
}

# n_draws joint posterior draws of W' x (m x n_draws). Each draw comes from
# one configuration, chosen with probability equal to its weight.
.bm_lincomb_draws <- function(g, W, n_draws, max_cells = 5e6) {
  out <- matrix(NA_real_, ncol(W), n_draws)
  from <- if (length(g$configs) == 1) rep(1L, n_draws) else
    sample.int(length(g$configs), n_draws, replace = TRUE, prob = g$weights)
  block <- max(1, floor(max_cells / g$n))
  for (c in unique(from)) {
    cc <- g$configs[[c]]
    mw <- as.numeric(Matrix::crossprod(W, cc$mean))
    d <- which(from == c)
    for (b in split(d, ceiling(seq_along(d) / block))) {
      Z <- matrix(stats::rnorm(g$n * length(b)), g$n)
      X <- Matrix::solve(cc$chol, Matrix::solve(cc$chol, Z, system = "Lt"),
                         system = "Pt")
      out[, b] <- as.matrix(Matrix::crossprod(W, X)) + mw
    }
  }
  out
}

# Summaries of the rows of a draws matrix.
.bm_draws_summary <- function(m) {
  data.frame(
    coef = rowMeans(m), stderr = apply(m, 1, stats::sd),
    lower_95 = apply(m, 1, stats::quantile, 0.025, names = FALSE),
    upper_95 = apply(m, 1, stats::quantile, 0.975, names = FALSE))
}

# Results of one coefficient and model part from the linear combinations W
# (one per feature). Without median comparison everything is exact. With
# it, the median over features is taken on joint draws: delta_j = beta_j -
# median_j(beta), and `prob_positive` and `lfsr` (and, with
# subtract_median, all the summaries) refer to delta.
.bm_coef_results <- function(g, W, compare, subtract_median, n_draws) {
  st <- .bm_lincomb_summary(g, W)
  null_h <- 0
  if (compare && ncol(W) >= 3) {
    draws <- .bm_lincomb_draws(g, W, n_draws)
    med <- apply(draws, 2, stats::median)
    delta <- sweep(draws, 2, med, "-")
    null_h <- mean(med)
    if (subtract_median) st[, c("coef", "stderr", "lower_95", "upper_95")] <-
      .bm_draws_summary(delta)
    st$prob_positive <- rowMeans(delta > 0)
    st$lfsr <- pmin(rowMeans(delta <= 0), rowMeans(delta >= 0))
  }
  st$null_hypothesis <- null_h
  st
}
