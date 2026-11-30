test_that("bm_prior() stores and checks effect_df", {
  expect_equal(bm_prior()$effect_df, 3)
  expect_equal(bm_prior(effect_df = 7)$effect_df, 7)
  expect_error(bm_prior(effect_df = 0), "effect_df")
  expect_error(bm_prior(effect_df = Inf), "effect_df")
  expect_error(bm_prior(effect_df = c(1, 2)), "effect_df")
})

# Small data set: 12 taxa, the first 3 with large abundance effects of the
# exposure (a factor with 3 levels: 2 exposure columns) and no prevalence
# effects, so that the prevalence link lambda * u^P cannot explain them and
# they must go through the deviations e_j.
effect_data <- function(seed = 21) {
  set.seed(seed)
  n <- 90
  meta <- data.frame(diagnosis = factor(rep(c("a", "b", "c"), each = n / 3)),
                     age = stats::rnorm(n), row.names = paste0("s", seq_len(n)))
  xb <- as.numeric(meta$diagnosis == "b")
  xc <- as.numeric(meta$diagnosis == "c")
  counts <- sapply(1:12, function(j) {
    big <- j <= 3
    p <- stats::rbinom(n, 1, stats::plogis(0.8))
    p * round(exp(stats::rnorm(n, 4 + big * 2 * (xb - xc), 0.4 + 0.05 * j))) + p
  })
  colnames(counts) <- paste0("taxon", 1:12)
  rownames(counts) <- rownames(meta)
  list(counts = counts, meta = meta)
}

test_that("effect_prior = \"t\" is only for the joint model", {
  skip_if_not_installed("INLA")
  d <- effect_data()
  expect_error(bayome(d$counts, d$meta, output = NULL, formula = ~ diagnosis,
                      shrinkage = "hierarchical", effect_prior = "t", verbosity = "quiet"),
               "only available")
  expect_error(bayome(d$counts, d$meta, output = NULL, formula = ~ diagnosis,
                      evaluate_only = "abundance", effect_prior = "t", verbosity = "quiet"),
               "only available")
})

test_that("effect_prior = \"t\" fits and gives one weight per feature and column", {
  skip_if_not_installed("INLA")
  d <- effect_data()
  fit_with <- function(...) {
    set.seed(1)
    bayome(d$counts, d$meta, output = NULL, formula = ~ diagnosis + age,
           exposure = "diagnosis", save_models = TRUE, verbosity = "quiet", ...)
  }
  fn <- fit_with()
  ft <- fit_with(effect_prior = "t")
  vn <- attr(fn$fits$joint, "bm_vb")
  vt <- attr(ft$fits$joint, "bm_vb")
  # normal prior: as before, no weights
  expect_equal(vn$effect_prior, "normal")
  expect_null(vn$effect_weights)
  # t prior: a J x 2 matrix of weights in (0, (nu + 1) / nu]
  expect_equal(vt$effect_prior, "t")
  expect_equal(vt$effect_df, 3)
  w <- vt$effect_weights
  expect_equal(dim(w), c(12, 2))
  expect_setequal(colnames(w), c("diagnosisb", "diagnosisc"))
  expect_true(all(is.finite(w) & w > 0 & w <= 4 / 3 + 1e-8))
  # the taxa with large effects get the smallest weights (widest prior)
  expect_lt(max(w[paste0("taxon", 1:3), "diagnosisb"]),
            min(w[paste0("taxon", 4:12), "diagnosisb"]))
  # all summaries finite; prevalence and adjustment effects barely change
  ok <- is.na(ft$results$error)
  expect_true(all(is.finite(ft$results$coef[ok]) & is.finite(ft$results$lfsr[ok])))
  key <- function(r) paste(r$feature, r$name, r$model)
  rn <- fn$results[match(key(ft$results), key(fn$results)), ]
  big <- ft$results$model == "abundance" & ft$results$feature %in% paste0("taxon", 1:3) &
    startsWith(ft$results$name, "diagnosis")
  # the large abundance effects are shrunk less under the t prior
  expect_gt(mean(abs(ft$results$coef[big])), mean(abs(rn$coef[big])))
})

test_that("a t prior with many degrees of freedom gives the normal prior back", {
  skip_if_not_installed("INLA")
  d <- effect_data()
  fit_with <- function(...) {
    set.seed(1)
    bayome(d$counts, d$meta, output = NULL, formula = ~ diagnosis,
           save_models = TRUE, verbosity = "quiet", cores = 1, ...)
  }
  fn <- fit_with()
  ft <- fit_with(effect_prior = "t", prior = bm_prior(effect_df = 1e6))
  key <- function(r) paste(r$feature, r$name, r$model)
  rn <- fn$results[match(key(ft$results), key(fn$results)), ]
  expect_equal(ft$results$coef, rn$coef, tolerance = 0.02)
  expect_equal(ft$results$stderr, rn$stderr, tolerance = 0.02)
  w <- attr(ft$fits$joint, "bm_vb")$effect_weights
  expect_true(all(abs(w - 1) < 1e-3))
})

test_that("effect_prior = \"t\" works without the prevalence link and with ccd", {
  skip_if_not_installed("INLA")
  d <- effect_data()
  for (args in list(list(joint_link = "none"), list(int_strategy = "ccd"))) {
    set.seed(1)
    ft <- do.call(bayome, c(list(d$counts, d$meta, output = NULL, formula = ~ diagnosis,
                                 save_models = TRUE, verbosity = "quiet",
                                 effect_prior = "t"), args))
    ok <- is.na(ft$results$error)
    expect_true(all(is.finite(ft$results$coef[ok]) & is.finite(ft$results$stderr[ok])))
    expect_equal(attr(ft$fits$joint, "bm_vb")$effect_prior, "t")
  }
})
