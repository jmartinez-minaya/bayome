# Small data set: 15 features, a 2-level exposure and an adjustment
# covariate (age) with no effect on any feature, so that pooling the age
# effects should shrink them towards their common mean.
types_data <- function(seed = 3) {
  set.seed(seed)
  n <- 80
  meta <- data.frame(group = factor(rep(c("a", "b"), each = n / 2)), age = stats::rnorm(n),
                     row.names = paste0("s", seq_len(n)))
  xb <- as.numeric(meta$group == "b")
  counts <- sapply(1:15, function(j) {
    p <- stats::rbinom(n, 1, stats::plogis(1 + (j <= 3) * xb))
    p * round(exp(stats::rnorm(n, 4 + (j <= 5) * 1.5 * xb, 0.3 + 0.1 * j))) + p
  })
  colnames(counts) <- paste0("taxon", 1:15)
  rownames(counts) <- rownames(meta)
  list(counts = counts, meta = meta)
}

test_that("the six model types fit, with the expected hyperparameters", {
  skip_if_not_installed("INLA")
  d <- types_data()
  fit_type <- function(ty) {
    set.seed(1)
    bayome(d$counts, d$meta, output = NULL, formula = ~ group + age, exposure = "group",
           model_type = ty, save_models = TRUE, verbosity = "quiet")
  }
  fits <- lapply(stats::setNames(nm = c("0", "I", "II", "III", "IV", "V")), fit_type)
  theta <- lapply(fits, function(f) names(f$fits$joint$mode$theta))
  # 0 and I: no hyperparameters; II: one tau per part for age; III: + tau of
  # the exposure; IV: + lambda; V: II + lambda
  expect_length(theta[["0"]], 0)
  expect_length(theta[["I"]], 0)
  expect_length(theta[["II"]], 2)
  expect_true(all(grepl("gP_age|gA_age", theta[["II"]])))
  expect_length(theta[["III"]], 3)
  expect_true(any(grepl("eA_groupb", theta[["III"]])))
  expect_length(theta[["IV"]], 4)
  expect_true(any(grepl("dPc_groupb", theta[["IV"]])))
  expect_length(theta[["V"]], 3)
  expect_true(any(grepl("dPc_groupb", theta[["V"]])))
  expect_false(any(grepl("eA_groupb", theta[["V"]])))
  for (ty in names(fits)) {
    r <- fits[[ty]]$results
    ok <- is.na(r$error)
    expect_true(all(is.finite(r$coef[ok]) & is.finite(r$stderr[ok]) & is.finite(r$lfsr[ok])))
    expect_equal(attr(fits[[ty]]$fits$joint, "bm_vb")$model_type, ty)
    expect_equal(fits[[ty]]$settings$model_type, ty)
  }
  for (ty in c("0", "I", "II", "III")) expect_null(fits[[ty]]$lambda)
  expect_true(unname(fits[["IV"]]$lambda) != 0)
  expect_true(unname(fits[["V"]]$lambda) != 0)

  # type 0: each feature's own variance, t correction with n_j - p df
  vb0 <- attr(fits[["0"]]$fits$joint, "bm_vb")
  expect_equal(vb0$d0, 0)
  ab <- fits[["0"]]$results
  ab <- ab[ab$model == "abundance" & is.na(ab$error) & ab$name == "age", ]
  expect_equal(unname(vb0$df[ab$feature]), ab$N_not_zero - 3)
  # type I: moderated variances
  expect_gt(attr(fits[["I"]]$fits$joint, "bm_vb")$d0, 0)

  # type II pools the age effects (no true effect): less spread than type I
  spread <- function(f) {
    r <- f$results
    stats::sd(r$coef[r$model == "abundance" & r$name == "age" & is.na(r$error)])
  }
  expect_lt(spread(fits[["II"]]), spread(fits[["I"]]))
})

test_that("model type 0 follows per-feature least squares", {
  skip_if_not_installed("INLA")
  d <- types_data()
  set.seed(1)
  f <- bayome(d$counts, d$meta, output = NULL, formula = ~ group + age, exposure = "group",
              model_type = "0", verbosity = "quiet")
  r <- f$results
  r <- r[r$model == "abundance" & r$name == "groupb" & is.na(r$error), ]
  rel <- d$counts / rowSums(d$counts)
  ls <- vapply(r$feature, function(j) {
    i <- rel[, j] > 0
    unname(stats::coef(stats::lm(log(rel[i, j]) ~ group + age, d$meta[i, ]))["groupb"])
  }, numeric(1))
  expect_gt(stats::cor(r$coef, ls), 0.99)
})

test_that("type IV pools features without a prevalence part with their own tau0", {
  skip_if_not_installed("INLA")
  # 10 features with absences (prevalence part) and 10 present in every
  # sample (abundance only), whose abundance effects of the exposure differ.
  set.seed(5)
  n <- 80
  meta <- data.frame(group = factor(rep(c("a", "b"), each = n / 2)),
                     row.names = paste0("s", seq_len(n)))
  xb <- as.numeric(meta$group == "b")
  eff <- c(rep(0, 10), seq(-1, 1, length.out = 10))
  counts <- sapply(1:20, function(j) {
    p <- if (j <= 10) stats::rbinom(n, 1, stats::plogis(0.5 + (j <= 3) * xb)) else rep(1, n)
    p * (round(exp(stats::rnorm(n, 4 + eff[j] * xb, 0.4))) + 1)
  })
  colnames(counts) <- paste0("taxon", 1:20)
  rownames(counts) <- rownames(meta)
  fit_type <- function(ty) {
    set.seed(1)
    bayome(counts, meta, output = NULL, formula = ~ group, exposure = "group",
           model_type = ty, save_models = TRUE, verbosity = "quiet")
  }
  f4 <- fit_type("IV")
  theta <- names(f4$fits$joint$mode$theta)
  # tau, tau0 and lambda
  expect_length(theta, 3)
  expect_true(any(grepl("eA0_groupb", theta)))
  # type III keeps one tau
  expect_false(any(grepl("eA0_", names(fit_type("III")$fits$joint$mode$theta))))
  # the decomposition still adds up, and the features without a prevalence
  # part keep their own effects (no copy, specific part not shrunk to 0)
  dc <- f4$decomposition
  expect_equal(dc$common + dc$shared + dc$specific, dc$total, tolerance = 1e-6)
  ab <- dc[dc$feature %in% paste0("taxon", 11:20), ]
  expect_true(all(ab$shared == 0))
  expect_gt(stats::cor(ab$specific, eff[11:20]), 0.9)
})
