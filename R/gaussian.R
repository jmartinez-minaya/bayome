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
#
# Student-t correction for the "vb" residual variances (`df`, `W_scaled`).
# The abundance part is fitted with each residual variance sigma_j^2 fixed at
# its "vb" estimate, so the Gaussian approximation treats sigma_j^2 as known.
# Averaging over q(sigma_j^2) = scaled-Inv-chi2(nu_j, s_j^2), nu_j = d0 + n_j,
# turns the part of a coefficient whose variance is proportional to sigma_j^2
# into a Student t with nu_j degrees of freedom, as limma's moderated t. Only
# that part is inflated: `W_scaled` gives it as a linear combination (for
# example mu^A_k + e_jk, without the copy lambda_k * u^P_jk of the prevalence
# effect, which does not depend on sigma_j^2). With V = Var(W' x) and
# V_a = Var(W_scaled' x) within a configuration, the coefficient is
# approximated by a t (Welch-Satterthwaite)
#   nu_eff = nu * (V / V_a)^2,   variance V + 2 V_a / (nu - 2),
# whose scale is chosen so that the variance is the exact one (up to a term
# in the covariance of the two parts of order 1 / nu). With V_a = V it is the
# t with nu degrees of freedom; when the scaled part is negligible it is the
# Gaussian. Draws inflate only the scaled part: its deviation from its mean
# is multiplied by sqrt(nu / chi2_nu), one chi2 per feature and draw.
# `df = Inf` (the default) leaves everything Gaussian.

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

# Degrees of freedom and scale of the t correction (see the header), for
# m x configurations matrices of standard deviations: S of W' x and Sa of
# W_scaled' x, and `df` (one per row). Returns matrices `nu` (nu_eff; Inf
# means no correction), `scale` (the t scale; S where nu = Inf) and `sd` (the
# corrected standard deviation).
.bm_t_correction <- function(S, Sa, df) {
  df <- matrix(rep_len(df, nrow(S)), nrow(S), ncol(S))
  if (any(df <= 2)) {
    stop("The t correction needs more than 2 degrees of freedom.", call. = FALSE)
  }
  V <- S^2
  Va <- pmin(Sa^2, V)
  fin <- is.finite(df) & Va > 0
  nu <- matrix(Inf, nrow(S), ncol(S))
  nu[fin] <- df[fin] * (V[fin] / Va[fin])^2
  var_t <- V
  var_t[fin] <- V[fin] + 2 * Va[fin] / (df[fin] - 2)
  scale <- S
  scale[fin] <- sqrt(var_t[fin] * (nu[fin] - 2) / nu[fin])
  list(nu = nu, scale = scale, sd = sqrt(var_t))
}

# Posterior summaries of W' x: mean, sd, 95% interval, P(> 0) and lfsr.
# Exact for the Gaussian approximation(s), mixed over configurations. With a
# finite `df` (one per column of W), the part `W_scaled` of each combination
# (default: all of it) gets the t correction described in the header.
.bm_lincomb_summary <- function(g, W, df = Inf, W_scaled = NULL) {
  mo <- .bm_lincomb_moments(g, W)
  w <- g$weights
  M <- mo$mean
  S <- mo$sd
  S_var <- S
  nu <- Inf
  if (any(is.finite(df))) {
    Sa <- if (is.null(W_scaled)) S else .bm_lincomb_moments(g, W_scaled)$sd
    tc <- .bm_t_correction(S, Sa, df)
    nu <- tc$nu
    S <- tc$scale
    S_var <- tc$sd
  }
  mean <- as.numeric(M %*% w)
  sd <- sqrt(pmax(as.numeric((S_var^2 + M^2) %*% w) - mean^2, 0))
  p_pos <- as.numeric(.bm_pt(M / S, nu) %*% w)
  p_pos <- pmin(pmax(p_pos, 0), 1)
  data.frame(coef = mean, stderr = sd,
             lower_95 = .bm_mixture_quantile(M, S, w, 0.025, nu),
             upper_95 = .bm_mixture_quantile(M, S, w, 0.975, nu),
             prob_positive = p_pos, lfsr = pmin(p_pos, 1 - p_pos))
}

# Distribution function of the standard t with `nu` degrees of freedom, the
# normal where nu = Inf; keeps the shape of `q`.
.bm_pt <- function(q, nu = Inf) {
  nu <- rep_len(nu, length(q))
  out <- stats::pnorm(q)
  t <- is.finite(nu)
  out[t] <- stats::pt(q[t], nu[t])
  out
}

# Quantile p of mixtures of normals, or of scaled t with `nu` degrees of
# freedom (one row of M, S per combination), by bisection.
.bm_mixture_quantile <- function(M, S, w, p, nu = Inf) {
  nu <- rep_len(nu, length(M))
  if (ncol(M) == 1) {
    z <- stats::qnorm(rep_len(p, length(M)))
    t <- is.finite(nu)
    z[t] <- stats::qt(p, nu[t])
    return(as.numeric(M + z * S))
  }
  # 10 sd bracket a normal; heavier t tails need a wider bracket
  span <- rep(10, length(M))
  t <- is.finite(nu)
  span[t] <- pmax(10, -stats::qt(1e-6, nu[t]))
  lo <- apply(M - span * S, 1, min)
  hi <- apply(M + span * S, 1, max)
  for (it in seq_len(60)) {
    mid <- (lo + hi) / 2
    below <- as.numeric(.bm_pt((mid - M) / S, nu) %*% w) < p
    lo[below] <- mid[below]
    hi[!below] <- mid[!below]
  }
  (lo + hi) / 2
}

# n_draws joint posterior draws of W' x (m x n_draws). Each draw comes from
# one configuration, chosen with probability equal to its weight. With a
# finite `df` (one per column of W), the deviation of the part `W_scaled`
# (default: all of W) from its mean is multiplied by sqrt(df / chi2_df), one
# chi2 per combination and draw: the t correction described in the header.
.bm_lincomb_draws <- function(g, W, n_draws, max_cells = 5e6, df = Inf,
                              W_scaled = NULL) {
  m <- ncol(W)
  out <- matrix(NA_real_, m, n_draws)
  from <- if (length(g$configs) == 1) rep(1L, n_draws) else
    sample.int(length(g$configs), n_draws, replace = TRUE, prob = g$weights)
  correct <- any(is.finite(df))
  if (correct) {
    df <- rep_len(df, m)
    fin <- is.finite(df)
    if (any(df[fin] <= 2)) {
      stop("The t correction needs more than 2 degrees of freedom.", call. = FALSE)
    }
    if (is.null(W_scaled)) W_scaled <- W
  }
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
      if (correct) {
        # X holds deviations from the mean, so W_scaled' X is the deviation
        # of the scaled part
        dev_a <- as.matrix(Matrix::crossprod(W_scaled[, fin, drop = FALSE], X))
        f <- sqrt(df[fin] / matrix(stats::rchisq(sum(fin) * length(b), df[fin]),
                                   sum(fin)))
        out[fin, b] <- out[fin, b] + dev_a * (f - 1)
      }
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
# it (and at least three features), the median over features is taken on
# joint draws: delta_j = beta_j - median_j(beta), and `prob_positive` and
# `lfsr` (and, with subtract_median, all the summaries) refer to delta. With
# a `threshold` t > 0 an effect only counts beyond t from the median:
# lfsr = min(P(delta <= t), P(delta >= -t)). `df` and `W_scaled`: t
# correction of the "vb" residual variances (see the header).
.bm_coef_results <- function(g, W, compare, subtract_median, n_draws, threshold = 0,
                             df = Inf, W_scaled = NULL) {
  st <- .bm_lincomb_summary(g, W, df, W_scaled)
  null_h <- 0
  if (compare && ncol(W) >= 3) {
    draws <- .bm_lincomb_draws(g, W, n_draws, df = df, W_scaled = W_scaled)
    med <- apply(draws, 2, stats::median)
    delta <- sweep(draws, 2, med, "-")
    null_h <- mean(med)
    if (subtract_median) st[, c("coef", "stderr", "lower_95", "upper_95")] <-
      .bm_draws_summary(delta)
    st$prob_positive <- rowMeans(delta > 0)
    st$lfsr <- pmin(rowMeans(delta <= threshold), rowMeans(delta >= -threshold))
  }
  st$null_hypothesis <- null_h
  st
}
