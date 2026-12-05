# Posterior of linear combinations of the latent field, from INLA's Gaussian
# approximation, without sampling.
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
# quantiles and tail probabilities. The selected inverse INLA stores (`Qinv`)
# is not enough: it only holds the covariances on the sparsity pattern of
# the factor, and pairs such as (mu_k, u_jk) are often outside it.
#
# Compositional reference (median comparison). Each coefficient is compared
# with the mean of the central features: the share `central_share` (at
# least two; `median_comparison_central_share` of bayome(), default 50%) of
# features whose posterior means are closest to the median of the posterior
# means.
# The difference delta_j = beta_j - mean(central betas) is again a linear
# combination, so its posterior is exact, including the covariance between
# feature j and the reference (j may be one of the central features). Like
# the median, the reference is robust to features that change, and it needs
# no draws, so tail probabilities (lfsr) are continuous and reproducible.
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
# Gaussian. `df = Inf` (the default) leaves everything Gaussian.

# Default share of features averaged into the compositional reference.
.bm_central_share <- 0.5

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
# (default: all of it) gets the t correction described in the header. With a
# `threshold` t > 0 an effect only counts beyond t: lfsr = min(P(a <= t),
# P(a >= -t)).
.bm_lincomb_summary <- function(g, W, df = Inf, W_scaled = NULL, threshold = 0) {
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
  p_above <- function(q) pmin(pmax(as.numeric(.bm_pt((M - q) / S, nu) %*% w), 0), 1)
  p_pos <- p_above(0)
  lfsr <- if (threshold > 0) pmin(1 - p_above(threshold), p_above(-threshold)) else
    pmin(p_pos, 1 - p_pos)
  data.frame(coef = mean, stderr = sd,
             lower_95 = .bm_mixture_quantile(M, S, w, 0.025, nu),
             upper_95 = .bm_mixture_quantile(M, S, w, 0.975, nu),
             prob_positive = p_pos, lfsr = lfsr)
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


# Results of one coefficient and model part from the linear combinations W
# (one column per feature). Without median comparison these are the
# summaries of W' x. With it (and at least three features), `prob_positive`
# and `lfsr` (and, with subtract_median, all the summaries) refer to
# delta_j = beta_j - mean(central betas), the compositional reference of
# the header; `null_hypothesis` is the posterior mean of the reference. With
# a `threshold` t > 0 an effect only counts beyond t from the reference.
# `df` and `W_scaled`: t correction of the "vb" residual variances.
# `central_share`: share of features in the reference.
.bm_coef_results <- function(g, W, compare, subtract_median, threshold = 0, df = Inf,
                             W_scaled = NULL, central_share = .bm_central_share) {
  st <- .bm_lincomb_summary(g, W, df, W_scaled)
  st$null_hypothesis <- 0
  attr(st, "W_delta") <- W
  m <- ncol(W)
  if (!compare || m < 3) return(st)
  dist <- abs(rank(st$coef) - (m + 1) / 2)
  # at least two features, so that no difference is identically zero
  central <- order(dist)[seq_len(min(m, max(2, round(central_share * m))))]
  # W - (mean of the central columns) in every column, kept sparse
  avg <- Matrix::sparseMatrix(i = central, j = rep(1, length(central)),
                              x = 1 / length(central), dims = c(m, 1))
  ones <- Matrix::sparseMatrix(i = rep(1, m), j = seq_len(m), x = 1, dims = c(1, m))
  centre <- function(A) A - (A %*% avg) %*% ones
  dt <- .bm_lincomb_summary(g, centre(W), df,
                            if (is.null(W_scaled)) NULL else centre(W_scaled),
                            threshold = threshold)
  if (subtract_median) {
    st[, c("coef", "stderr", "lower_95", "upper_95")] <-
      dt[, c("coef", "stderr", "lower_95", "upper_95")]
  }
  st$prob_positive <- dt$prob_positive
  st$lfsr <- dt$lfsr
  st$null_hypothesis <- mean(st$coef[central])
  # the centred combinations, reused for the joint posterior of both parts
  attr(st, "W_delta") <- centre(W)
  st
}

# Joint posterior of two sets of linear combinations, column by column: for
# combination j, (a_j, b_j) = (WA[, j]' x, WB[, j]' x). Within configuration
# c the covariance is (Var(a + b) - Var(a) - Var(b)) / 2; the moments are
# mixed over configurations with the laws of total expectation and
# covariance. Returns means, sds and the correlation (Gaussian: no t
# correction).
.bm_joint_moments <- function(g, WA, WB) {
  ma <- .bm_lincomb_moments(g, WA)
  mb <- .bm_lincomb_moments(g, WB)
  ms <- .bm_lincomb_moments(g, WA + WB)
  cov_c <- (ms$sd^2 - ma$sd^2 - mb$sd^2) / 2
  w <- g$weights
  mean_a <- as.numeric(ma$mean %*% w)
  mean_b <- as.numeric(mb$mean %*% w)
  var_a <- as.numeric((ma$sd^2 + ma$mean^2) %*% w) - mean_a^2
  var_b <- as.numeric((mb$sd^2 + mb$mean^2) %*% w) - mean_b^2
  cov_ab <- as.numeric((cov_c + ma$mean * mb$mean) %*% w) - mean_a * mean_b
  sd_a <- sqrt(pmax(var_a, 0))
  sd_b <- sqrt(pmax(var_b, 0))
  data.frame(mean_a = mean_a, mean_b = mean_b, sd_a = sd_a, sd_b = sd_b,
             cor = pmax(pmin(cov_ab / (sd_a * sd_b), 1), -1))
}

# Probabilities of the four sign quadrants of bivariate normals: P(a > 0,
# b > 0), P(a > 0, b < 0), P(a < 0, b > 0) and P(a < 0, b < 0), from
# P(a > 0, b > 0) = int_{z > -ma/sa} phi(z) Phi((mb + r sb z) / (sb sqrt(1 - r^2))) dz.
.bm_quadrant_probs <- function(ma, mb, sa, sb, r) {
  r <- pmax(pmin(r, 0.999), -0.999)
  pp <- vapply(seq_along(ma), function(i) {
    f <- function(z) {
      stats::dnorm(z) * stats::pnorm((mb[i] + r[i] * sb[i] * z) / (sb[i] * sqrt(1 - r[i]^2)))
    }
    stats::integrate(f, -ma[i] / sa[i], Inf, rel.tol = 1e-8)$value
  }, numeric(1))
  pa <- stats::pnorm(ma / sa)
  pb <- stats::pnorm(mb / sb)
  clip <- function(p) pmin(pmax(p, 0), 1)
  data.frame(p_pos_pos = clip(pp), p_pos_neg = clip(pa - pp), p_neg_pos = clip(pb - pp),
             p_neg_neg = clip(1 - pa - pb + pp))
}
