# A fake INLA fit with stored configurations: a 5-element latent field
# (components a: 2, b: 2, c: 1) after a 3-element linear predictor.
fake_fit <- function(n_config = 1, seed = 1) {
  set.seed(seed)
  configs <- lapply(seq_len(n_config), function(k) {
    A <- matrix(stats::rnorm(25), 5)
    Q <- crossprod(A) + diag(5)
    Qu <- Matrix::triu(Matrix::Matrix(Q, sparse = TRUE))
    list(Q = Qu, mean = stats::rnorm(5), improved.mean = stats::rnorm(5),
         theta = c(`Beta_intern for x` = k), log.posterior = -k)
  })
  list(misc = list(configs = list(
    contents = list(tag = c("Predictor", "a", "b", "c"), start = c(1, 4, 6, 8),
                    length = c(3, 2, 2, 1)),
    config = configs)))
}

test_that("linear combinations get exact Gaussian moments", {
  fit <- fake_fit()
  g <- .bm_latent_gaussian(fit)
  expect_equal(g$offset, 3)
  expect_equal(.bm_latent_index(g, "b", 1:2), 3:4)
  # beta_j = c + a_j, j = 1, 2, and b_1 alone
  W <- .bm_lincombs(g, 2, list(list(tag = "c", index = 1),
                               list(tag = "a", index = 1:2)))
  Q <- as.matrix(Matrix::forceSymmetric(fit$misc$configs$config[[1]]$Q, "U"))
  V <- solve(Q)
  mu <- fit$misc$configs$config[[1]]$improved.mean
  Wd <- as.matrix(W)
  st <- .bm_lincomb_summary(g, W)
  expect_equal(st$coef, as.numeric(crossprod(Wd, mu)))
  expect_equal(st$stderr, sqrt(diag(t(Wd) %*% V %*% Wd)))
  expect_equal(st$lower_95, st$coef + stats::qnorm(0.025) * st$stderr)
  expect_equal(st$prob_positive, stats::pnorm(st$coef / st$stderr))
  expect_equal(st$lfsr, pmin(st$prob_positive, 1 - st$prob_positive))
  # zero weights are dropped
  W0 <- .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2, weight = c(1, 0))))
  expect_equal(Matrix::nnzero(W0), 1)
  expect_error(.bm_latent_index(g, "zz", 1), "not found")
  expect_error(.bm_latent_index(g, "c", 2), "out of range")
})

test_that("draws follow the Gaussian approximation", {
  fit <- fake_fit()
  g <- .bm_latent_gaussian(fit)
  W <- .bm_lincombs(g, 2, list(list(tag = "c", index = 1),
                               list(tag = "a", index = 1:2)))
  set.seed(3)
  d <- .bm_lincomb_draws(g, W, 20000, max_cells = 5 * 3000)
  Q <- as.matrix(Matrix::forceSymmetric(fit$misc$configs$config[[1]]$Q, "U"))
  Wd <- as.matrix(W)
  expect_equal(rowMeans(d), as.numeric(crossprod(Wd, g$configs[[1]]$mean)),
               tolerance = 0.05)
  expect_equal(stats::cov(t(d)), t(Wd) %*% solve(Q) %*% Wd, tolerance = 0.05,
               ignore_attr = TRUE)
  set.seed(3)
  expect_equal(.bm_lincomb_draws(g, W, 50), {
    set.seed(3)
    .bm_lincomb_draws(g, W, 50)
  })
})

test_that("several configurations give a mixture", {
  fit <- fake_fit(n_config = 3)
  g <- .bm_latent_gaussian(fit)
  expect_equal(g$weights, exp(-(1:3)) / sum(exp(-(1:3))))
  W <- .bm_lincombs(g, 1, list(list(tag = "b", index = 2)))
  mo <- .bm_lincomb_moments(g, W)
  st <- .bm_lincomb_summary(g, W)
  w <- g$weights
  expect_equal(st$coef, sum(w * mo$mean))
  expect_equal(st$stderr^2, sum(w * (mo$sd^2 + mo$mean^2)) - st$coef^2)
  cdf <- function(q) sum(w * stats::pnorm(q, mo$mean, mo$sd))
  expect_equal(cdf(st$lower_95), 0.025, tolerance = 1e-8)
  expect_equal(cdf(st$upper_95), 0.975, tolerance = 1e-8)
  expect_equal(st$prob_positive, 1 - cdf(0))
})

test_that("median comparison uses joint draws only when asked", {
  fit <- fake_fit()
  g <- .bm_latent_gaussian(fit)
  W <- .bm_lincombs(g, 4, list(list(tag = "a", index = c(1, 2, 1, 2)),
                               list(tag = "b", index = c(1, 1, 2, 2))))
  plain <- .bm_coef_results(g, W, compare = FALSE, subtract_median = FALSE, 100)
  expect_equal(plain$null_hypothesis, rep(0, 4))
  expect_equal(plain[, 1:6], .bm_lincomb_summary(g, W))
  set.seed(1)
  cmp <- .bm_coef_results(g, W, compare = TRUE, subtract_median = TRUE, 4000)
  expect_true(all(cmp$null_hypothesis == cmp$null_hypothesis[1]))
  expect_equal(median(cmp$coef), 0, tolerance = 0.1)
  # a threshold beyond every delta: no sign is certain
  set.seed(1)
  thr <- .bm_coef_results(g, W, compare = TRUE, subtract_median = FALSE, 4000,
                          threshold = 100)
  expect_equal(thr$lfsr, rep(1, 4))
  # fewer than three features: compared with zero
  few <- .bm_coef_results(g, W[, 1:2], compare = TRUE, subtract_median = FALSE, 100)
  expect_equal(few[, 1:6], .bm_lincomb_summary(g, W[, 1:2]))
})

test_that("t correction: df = Inf changes nothing", {
  fit <- fake_fit(n_config = 2)
  g <- .bm_latent_gaussian(fit)
  W <- .bm_lincombs(g, 2, list(list(tag = "c", index = 1),
                               list(tag = "a", index = 1:2)))
  expect_equal(.bm_lincomb_summary(g, W, df = Inf), .bm_lincomb_summary(g, W))
  set.seed(5)
  d1 <- .bm_lincomb_draws(g, W, 30)
  set.seed(5)
  expect_equal(.bm_lincomb_draws(g, W, 30, df = c(Inf, Inf)), d1)
})

test_that("t correction of the whole combination is a Student t", {
  fit <- fake_fit()
  g <- .bm_latent_gaussian(fit)
  W <- .bm_lincombs(g, 2, list(list(tag = "c", index = 1),
                               list(tag = "a", index = 1:2)))
  gs <- .bm_lincomb_summary(g, W)
  nu <- c(5, 12)
  st <- .bm_lincomb_summary(g, W, df = nu)
  expect_equal(st$coef, gs$coef)
  expect_equal(st$stderr, gs$stderr * sqrt(nu / (nu - 2)))
  expect_equal(st$lower_95, gs$coef + stats::qt(0.025, nu) * gs$stderr)
  expect_equal(st$upper_95, gs$coef + stats::qt(0.975, nu) * gs$stderr)
  expect_equal(st$prob_positive, stats::pt(gs$coef / gs$stderr, nu))
  expect_equal(st$lfsr, pmin(st$prob_positive, 1 - st$prob_positive))
  # wider than the Gaussian, and a larger lfsr
  expect_true(all(st$upper_95 - st$lower_95 > gs$upper_95 - gs$lower_95))
  expect_true(all(st$lfsr >= gs$lfsr))
})

test_that("t correction inflates only the scaled part (Welch-Satterthwaite)", {
  fit <- fake_fit()
  g <- .bm_latent_gaussian(fit)
  # combination = scaled part (a_j) + unscaled part (b_j)
  W <- .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2),
                               list(tag = "b", index = 1:2)))
  Wa <- .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2)))
  V <- .bm_lincomb_summary(g, W)$stderr^2
  Va <- .bm_lincomb_summary(g, Wa)$stderr^2
  nu <- c(6, 6)
  st <- .bm_lincomb_summary(g, W, df = nu, W_scaled = Wa)
  # variance: only the scaled part is multiplied by nu / (nu - 2)
  expect_equal(st$stderr^2, V + 2 * pmin(Va, V) / (nu - 2))
  # between no correction and the correction of the whole combination
  full <- .bm_lincomb_summary(g, W, df = nu)
  gs <- .bm_lincomb_summary(g, W)
  expect_true(all(st$stderr <= full$stderr + 1e-12 & st$stderr >= gs$stderr))
  expect_true(all(st$upper_95 <= full$upper_95 + 1e-12 & st$upper_95 >= gs$upper_95))
  # a negligible scaled part gives the Gaussian back
  W0 <- .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2, weight = 1e-8),
                                list(tag = "b", index = 1:2)))
  st0 <- .bm_lincomb_summary(g, W0, df = nu,
                             W_scaled = .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2,
                                                                    weight = 1e-8))))
  expect_equal(st0[, 1:6], .bm_lincomb_summary(g, W0)[, 1:6], tolerance = 1e-6)
})

test_that("t correction works with several configurations", {
  fit <- fake_fit(n_config = 3)
  g <- .bm_latent_gaussian(fit)
  W <- .bm_lincombs(g, 1, list(list(tag = "b", index = 2)))
  mo <- .bm_lincomb_moments(g, W)
  w <- g$weights
  nu <- 7
  st <- .bm_lincomb_summary(g, W, df = nu)
  cdf <- function(q) sum(w * stats::pt((q - mo$mean) / mo$sd, nu))
  expect_equal(cdf(st$lower_95), 0.025, tolerance = 1e-8)
  expect_equal(cdf(st$upper_95), 0.975, tolerance = 1e-8)
  expect_equal(st$prob_positive, 1 - cdf(0))
  expect_equal(st$stderr^2, sum(w * (mo$sd^2 * nu / (nu - 2) + mo$mean^2)) - st$coef^2)
  expect_error(.bm_lincomb_summary(g, W, df = 2), "more than 2")
})

test_that("t-corrected draws inflate only the scaled part", {
  fit <- fake_fit()
  g <- .bm_latent_gaussian(fit)
  W <- .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2),
                               list(tag = "b", index = 1:2)))
  Wa <- .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2)))
  nu <- c(6, Inf)
  st <- .bm_lincomb_summary(g, W, df = nu, W_scaled = Wa)
  set.seed(9)
  d <- .bm_lincomb_draws(g, W, 40000, df = nu, W_scaled = Wa)
  expect_equal(rowMeans(d), st$coef, tolerance = 0.02)
  expect_equal(apply(d, 1, stats::sd), st$stderr, tolerance = 0.03)
  # the second combination (df = Inf) keeps its Gaussian draws
  set.seed(9)
  d0 <- .bm_lincomb_draws(g, W, 40000)
  expect_equal(apply(d, 1, stats::sd)[2], apply(d0, 1, stats::sd)[2], tolerance = 0.02)
  # the median comparison passes the correction on
  W4 <- .bm_lincombs(g, 4, list(list(tag = "a", index = c(1, 2, 1, 2)),
                                list(tag = "b", index = c(1, 1, 2, 2))))
  set.seed(2)
  plain <- .bm_coef_results(g, W4, TRUE, FALSE, 4000)
  set.seed(2)
  tc <- .bm_coef_results(g, W4, TRUE, FALSE, 4000, df = rep(4, 4))
  expect_equal(tc$coef, plain$coef)
  expect_true(all(tc$stderr > plain$stderr))
})

test_that("joint model summaries match INLA's marginals", {
  skip_if_not_installed("INLA")
  set.seed(11)
  n <- 80
  meta <- data.frame(diagnosis = factor(sample(c("a", "b"), n, TRUE)),
                     age = stats::rnorm(n), row.names = paste0("s", seq_len(n)))
  x <- as.numeric(meta$diagnosis == "b")
  counts <- sapply(1:6, function(j) {
    p <- stats::rbinom(n, 1, stats::plogis(0.3 + (j <= 2) * x))
    p * round(exp(stats::rnorm(n, 4 + (j <= 2) * x, 0.5))) + p
  })
  colnames(counts) <- paste0("taxon", 1:6)
  rownames(counts) <- rownames(meta)
  # model type I: the prevalence effect of age is one latent element per
  # feature (gP_age), so its summaries are INLA's own
  for (strategy in c("auto", "ccd")) {
    fit <- bayome(counts, meta, output = NULL, formula = ~ diagnosis + age,
                  model_type = "I", save_models = TRUE, int_strategy = strategy,
                  verbosity = "quiet")
    jf <- fit$fits$joint
    feats <- names(attr(jf, "bm_residual_variance"))
    r <- fit$results[fit$results$name == "age" & fit$results$model == "prevalence", ]
    sr <- jf$summary.random$gP_age[match(r$feature, feats), ]
    expect_equal(r$coef, sr$mean, tolerance = 1e-3)
    expect_equal(r$stderr, sr$sd, tolerance = 0.05)
    expect_true(all(is.finite(fit$results$lfsr)))
    expect_null(fit$lambda)
  }
})

test_that("residual_t widens only the abundance effects of the joint model", {
  skip_if_not_installed("INLA")
  set.seed(12)
  n <- 60
  meta <- data.frame(diagnosis = factor(sample(c("a", "b"), n, TRUE)),
                     age = stats::rnorm(n), row.names = paste0("s", seq_len(n)))
  x <- as.numeric(meta$diagnosis == "b")
  counts <- sapply(1:8, function(j) {
    p <- stats::rbinom(n, 1, stats::plogis(-0.5 + (j <= 2) * x))
    p * round(exp(stats::rnorm(n, 4 + (j <= 2) * x, 0.3 + 0.2 * j))) + p
  })
  colnames(counts) <- paste0("taxon", 1:8)
  rownames(counts) <- rownames(meta)
  fits <- lapply(c(TRUE, FALSE), function(rt) {
    set.seed(1)
    bayome(counts, meta, output = NULL, formula = ~ diagnosis + age,
           save_models = TRUE, residual_t = rt, verbosity = "quiet")
  })
  rt <- fits[[1]]$results
  rg <- fits[[2]]$results
  key <- function(r) paste(r$feature, r$name, r$model)
  rg <- rg[match(key(rt), key(rg)), ]
  prev <- rt$model == "prevalence"
  # two INLA runs of the same model differ slightly (multithreading)
  tol <- 1e-3
  expect_equal(rt$coef, rg$coef, tolerance = tol)
  expect_equal(rt$stderr[prev], rg$stderr[prev], tolerance = tol)
  vb <- attr(fits[[1]]$fits$joint, "bm_vb")
  if (is.finite(vb$d0)) {
    expect_true(all(rt$stderr[!prev] >= rg$stderr[!prev] * (1 - tol)))
    # adjustment effects (age) get the full t: sd * sqrt(nu / (nu - 2))
    age <- rt$model == "abundance" & rt$name == "age"
    nu <- unname(vb$df[rt$feature[age]])
    expect_equal(rt$stderr[age], rg$stderr[age] * sqrt(nu / (nu - 2)), tolerance = tol)
  } else {
    expect_equal(rt$stderr, rg$stderr, tolerance = tol)
  }
  expect_true(all(is.finite(vb$df) | !is.finite(vb$d0)))
  expect_error(bayome(counts, meta, output = NULL, formula = ~ diagnosis,
                      residual_t = NA, verbosity = "quiet"), "residual_t")
})
