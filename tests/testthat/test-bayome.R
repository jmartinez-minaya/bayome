sim_hurdle <- function(n = 80, J = 4, seed = 7) {
  set.seed(seed)
  meta <- data.frame(
    diagnosis = factor(sample(c("nonIBD", "CD"), n, TRUE),
                       levels = c("nonIBD", "CD")),
    age = rnorm(n, 45, 12),
    stage = factor(sample(c("low", "mid", "high"), n, TRUE),
                   levels = c("low", "mid", "high")),
    subject = rep(paste0("s", seq_len(n / 4)), each = 4),
    row.names = paste0("S", seq_len(n))
  )
  dx <- as.numeric(meta$diagnosis == "CD")
  counts <- sapply(seq_len(J), function(j) {
    bp <- if (j == 1) 2 else 0
    pres <- rbinom(n, 1, stats::plogis(0.2 + bp * dx))
    round(pres * exp(4 + rnorm(n, 0, 0.4)))
  })
  colnames(counts) <- paste0("taxon", seq_len(J))
  rownames(counts) <- rownames(meta)
  list(meta = meta, counts = counts)
}

test_that("preprocessing mirrors maaslin3 (TSS, NA for zeros, log2)", {
  x <- data.frame(a = c(0, 2, 6), b = c(4, 2, 2), row.names = c("s1", "s2", "s3"))
  nx <- .bm_normalize(x, "TSS", 0)
  expect_true(is.na(nx$a[1]))
  expect_equal(nx$b, c(1, 0.5, 0.25))
  expect_equal(.bm_transform(nx, "LOG")$b, log2(c(1, 0.5, 0.25)))
  expect_equal(ncol(.bm_filter(nx, 0, 0.7, 1.01, 0)), 1)
})

test_that("arguments are checked", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 2)
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis, model_type = "VI",
                      verbosity = "quiet"), "model_type")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis + ordered(stage),
                      verbosity = "quiet"), "ordered")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis, exposure = "nope",
                      verbosity = "quiet"), "not found")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis, residual_t = NA,
                      verbosity = "quiet"), "residual_t")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis, prior = list(),
                      verbosity = "quiet"), "bm_prior")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis, verbosity = "loud"),
               "verbosity")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis,
                      median_comparison_central_share = 0, verbosity = "quiet"),
               "median_comparison_central_share")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis,
                      median_comparison_central_share = 1.5, verbosity = "quiet"),
               "median_comparison_central_share")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis,
                      inla_args = list(num.threads = 4), verbosity = "quiet"), "cores")
})

test_that("verbosity follows MaAsLin3's levels, ignoring case", {
  expect_identical(.bm_check_verbosity("info"), "INFO")
  expect_identical(.bm_check_verbosity("quiet"), "QUIET")
  expect_error(.bm_check_verbosity("verbose"), "verbosity")
  expect_error(.bm_check_verbosity(c("INFO", "DEBUG")), "verbosity")
})

test_that("inla_args is checked and merged with bayome's INLA settings", {
  allowed <- c("verbose", "control.inla", "control.compute", "num.threads",
               "control.fixed", "safe")
  expect_null(.bm_check_inla_args(list(), allowed))
  expect_null(.bm_check_inla_args(list(verbose = TRUE, safe = FALSE), allowed))
  expect_error(.bm_check_inla_args(TRUE, allowed), "named list")
  expect_error(.bm_check_inla_args(list(TRUE), allowed), "names")
  expect_error(.bm_check_inla_args(list(verbos = TRUE), allowed), "does not know: verbos")
  expect_error(.bm_check_inla_args(list(control.fixed = list()), allowed), "bm_prior")
  expect_error(.bm_check_inla_args(list(control.inla = "laplace"), allowed), "a list")
  expect_error(.bm_check_inla_args(list(control.inla = list(int.strategy = "ccd")),
                                   allowed), "int_strategy")
  expect_error(.bm_check_inla_args(list(control.compute = list(config = FALSE)),
                                   allowed), "config")

  args <- list(control.compute = list(config = TRUE, return.marginals = FALSE),
               control.inla = list(int.strategy = "eb"), verbose = FALSE)
  m <- .bm_merge_inla_args(args, list(verbose = TRUE, safe = FALSE,
                                      control.inla = list(strategy = "laplace"),
                                      control.compute = list(return.marginals = TRUE)))
  expect_true(m$verbose)
  expect_false(m$safe)
  expect_identical(m$control.inla, list(int.strategy = "eb", strategy = "laplace"))
  expect_identical(m$control.compute, list(config = TRUE, return.marginals = TRUE))
  expect_identical(.bm_merge_inla_args(args, list()), args)
})

test_that("inla_args reaches INLA and verbosity = \"INFO\" hides the vb iterations", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 4)
  msgs <- character()
  fit <- withCallingHandlers(
    bayome(s$counts, s$meta, formula = ~ diagnosis, save_models = TRUE,
           inla_args = list(control.inla = list(strategy = "gaussian")),
           verbosity = "INFO"),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_identical(fit$fits$joint$.args$control.inla$strategy, "gaussian")
  expect_identical(fit$fits$joint$.args$control.inla$int.strategy, "eb")
  expect_true(any(grepl("converged after", msgs)))
  expect_false(any(grepl("vb iteration [0-9]", msgs)))
  expect_identical(fit$settings$verbosity, "INFO")
})

test_that("the default model fits both parts and recovers a prevalence effect", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 6)
  out <- file.path(tempdir(), "bm_test_out")
  set.seed(3)
  fit <- bayome(s$counts, s$meta, output = out,
                formula = ~ diagnosis + (1 | subject),
                reference = "diagnosis,nonIBD", save_models = TRUE,
                verbosity = "quiet")
  expect_s3_class(fit, "bayome")
  expect_identical(fit$settings$model_type, "IV")
  r <- fit$results
  expect_setequal(unique(r$model), c("prevalence", "abundance"))
  expect_true(all(c("coef", "stderr", "qval_individual", "qval_joint",
                    "lfsr", "N_not_zero") %in% names(r)))
  ok <- r[is.na(r$error), ]
  expect_true(all(is.finite(ok$coef) & is.finite(ok$lfsr)))
  expect_true(all(ok$lower_95 <= ok$coef & ok$coef <= ok$upper_95))
  hit <- r[r$feature == "taxon1" & r$model == "prevalence" & r$name == "diagnosisCD", ]
  expect_equal(nrow(hit), 1)
  expect_gt(hit$coef, 0.5)
  expect_lt(hit$lfsr, 0.05)
  # lambda: one per exposure coefficient, also stored with the fit
  expect_named(fit$lambda, "diagnosisCD")
  expect_true(is.finite(fit$lambda))
  expect_identical(attr(fit$fits$joint, "bm_lambda"), fit$lambda)
  expect_true(file.exists(file.path(out, "all_results.tsv")))
  expect_true(file.exists(file.path(out, "significant_results.tsv")))
})

test_that("parts that cannot be fitted get a reason", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 4)
  s$counts[, 2] <- 10 + seq_len(nrow(s$counts))  # present everywhere
  s$counts[-(1:2), 3] <- 0                        # two non-zero samples
  s$counts[1:2, 4] <- 0                           # two absences
  s$counts[-(1:2), 4] <- 50
  set.seed(1)
  fit <- bayome(s$counts, s$meta, formula = ~ diagnosis,
                verbosity = "quiet")
  r <- fit$results
  err <- function(f, part) r$error[r$feature == f & r$model == part]
  expect_match(err("taxon2", "prevalence"), "present in all samples")
  expect_true(is.na(err("taxon2", "abundance")))
  # two presences: no abundance part (min_nonzero_abundance) and no
  # prevalence part (min_prevalence_events)
  expect_match(err("taxon3", "abundance"), "Too few")
  expect_match(err("taxon3", "prevalence"), "Fewer than 3 presences or absences \\(2 and")
  # two absences: abundance only
  expect_match(err("taxon4", "prevalence"), "Fewer than 3 presences or absences")
  expect_true(is.na(err("taxon4", "abundance")))

  # min_prevalence_events = 1 fits every feature with presences and absences
  f2 <- bayome(s$counts, s$meta, formula = ~ diagnosis, min_prevalence_events = 1,
               verbosity = "quiet")
  r2 <- f2$results
  expect_true(all(is.na(r2$error[r2$model == "prevalence" & r2$feature %in%
                                   c("taxon3", "taxon4")])))
  expect_identical(f2$settings$min_prevalence_events, 1)

  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis, min_nonzero_abundance = 2,
                      verbosity = "quiet"), "min_nonzero_abundance")
  expect_error(bayome(s$counts, s$meta, formula = ~ diagnosis, min_prevalence_events = 0,
                      verbosity = "quiet"), "min_prevalence_events")

  # with fewer than two features left, nothing is fitted and every row says why
  f1 <- bayome(s$counts[, 1, drop = FALSE], s$meta, formula = ~ diagnosis,
               normalization = "NONE", verbosity = "quiet")
  expect_equal(nrow(f1$results), 2)
  expect_true(all(!is.na(f1$results$error)))
  expect_true(all(grepl("Fewer than two", f1$results$error)))
})

test_that("sparse features keep their abundance part in the shared models only", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 6)
  s$counts[-(1:4), 3] <- 0     # four non-zero samples, fewer than p + 1 = 5 columns + 1
  form <- ~ diagnosis + age + stage
  set.seed(1)
  f4 <- bayome(s$counts, s$meta, formula = form, verbosity = "quiet")
  f0 <- bayome(s$counts, s$meta, formula = form, model_type = "0", verbosity = "quiet")
  ab <- function(f) f$results[f$results$feature == "taxon3" & f$results$model == "abundance", ]
  expect_true(all(is.na(ab(f4)$error)))
  expect_true(all(is.finite(ab(f4)$coef) & is.finite(ab(f4)$lfsr)))
  # few data: wide intervals
  wide <- ab(f4)$upper_95 - ab(f4)$lower_95
  other <- f4$results[f4$results$feature == "taxon4" & f4$results$model == "abundance", ]
  expect_true(all(wide > other$upper_95 - other$lower_95))
  expect_true(all(grepl("Too few", ab(f0)$error)))
})

test_that("unsupported arguments warn", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 3)
  expect_warning(bayome(s$counts, s$meta, formula = ~ diagnosis,
                        augment = TRUE, verbosity = "quiet"),
                 "augment")
})

test_that("the median used as null hypothesis is reported", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 4)
  set.seed(1)
  fit <- bayome(s$counts, s$meta, formula = ~ diagnosis,
                verbosity = "quiet")
  r <- fit$results
  ab <- r[r$model == "abundance" & is.na(r$error), ]
  expect_true(all(ab$null_hypothesis != 0))
  expect_true(all(r$null_hypothesis[r$model == "prevalence"] == 0))

  off <- bayome(s$counts, s$meta, formula = ~ diagnosis,
                median_comparison_abundance = FALSE, verbosity = "quiet")
  expect_true(all(off$results$null_hypothesis == 0))

  # a threshold larger than any effect leaves nothing beyond the median
  set.seed(1)
  thr <- bayome(s$counts, s$meta, formula = ~ diagnosis,
                median_comparison_abundance_threshold = 50, verbosity = "quiet")
  ta <- thr$results[thr$results$model == "abundance" & is.na(thr$results$error), ]
  expect_true(all(ta$lfsr > 0.99))
})

test_that("moment estimator recovers a common variance prior", {
  set.seed(4)
  d <- rep(20, 400)
  sigma2 <- 30 * 0.5 / rchisq(400, df = 30)       # Inv-chi2(d0 = 30, s0^2 = 0.5)
  s2 <- sigma2 * rchisq(400, df = d) / d
  m <- .bm_moderate_variances(s2, d)
  expect_equal(m$s02, 0.5, tolerance = 0.1)
  expect_gt(m$d0, 15)
  expect_lt(m$d0, 60)
  expect_identical(.bm_moderate_variances(rep(1, 50), rep(10, 50))$d0, Inf)
})

test_that("the prevalence intercept has its own prior, separate from strata", {
  h <- bm_prior()$hyper
  expect_equal(h$intercept_prevalence$prec$initial, -2 * log(5))
  expect_true(h$intercept_prevalence$prec$fixed)
  expect_equal(h$strata$prec$initial, -10)
  p <- bm_prior(intercept_sd_prevalence = 2, strata_log_prec = -8)$hyper
  expect_equal(p$intercept_prevalence$prec$initial, -2 * log(2))
  expect_equal(p$strata$prec$initial, -8)
  # Inf: the free intercept of earlier versions
  expect_equal(bm_prior(intercept_sd_prevalence = Inf)$hyper$intercept_prevalence$prec$initial,
               -10)
  expect_error(bm_prior(intercept_sd_prevalence = 0), "intercept_sd_prevalence")
  expect_error(bm_prior(intercept_sd_prevalence = c(1, 2)), "intercept_sd_prevalence")
})

test_that("adjustment_sd sets both parts; each part can be set on its own", {
  f <- bm_prior()$fixed
  expect_equal(f$adjustment_prevalence, 1 / 2.5^2)
  expect_equal(f$adjustment_abundance, 1 / 2.5^2)
  f <- bm_prior(adjustment_sd = 4)$fixed
  expect_equal(c(f$adjustment_prevalence, f$adjustment_abundance), c(1, 1) / 16)
  f <- bm_prior(adjustment_sd_prevalence = 2.5, adjustment_sd_abundance = 10)$fixed
  expect_equal(c(f$adjustment_prevalence, f$adjustment_abundance), 1 / c(2.5, 10)^2)
  f <- bm_prior(adjustment_sd = 10, adjustment_sd_prevalence = 2)$fixed
  expect_equal(c(f$adjustment_prevalence, f$adjustment_abundance), 1 / c(2, 10)^2)
  expect_error(bm_prior(adjustment_sd_abundance = -1), "adjustment_sd_abundance")
  expect_error(bm_prior(adjustment_sd_prevalence = Inf), "adjustment_sd_prevalence")
})

test_that("the two adjustment priors reach their INLA terms", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 4)
  fit <- bayome(s$counts, s$meta, formula = ~ diagnosis + age, model_type = "0",
                prior = bm_prior(adjustment_sd_prevalence = 2, adjustment_sd_abundance = 8),
                save_models = TRUE, verbosity = "quiet")
  # the fixed log-precisions INLA used for the age effects of each part
  ah <- fit$fits$joint$all.hyper$random
  init <- function(term) {
    i <- which(vapply(ah, function(z) identical(z$hyperid, term) ||
                        identical(z$label, term), logical(1)))
    as.numeric(ah[[i]]$hyper$theta$initial)
  }
  expect_equal(init("gP_age"), log(1 / 4))
  expect_equal(init("gA_age"), log(1 / 64))
  rhs <- deparse1(fit$fits$joint$.args$formula)
  expect_match(rhs, "f(gP_age, wgP_age, model = \"iid\", n = 4, hyper = .bm_hyper$adjP)",
               fixed = TRUE)
  expect_match(rhs, "f(gA_age, wgA_age, model = \"iid\", n = 4, hyper = .bm_hyper$adjA)",
               fixed = TRUE)
  expect_match(rhs, "hyper = .bm_hyper$adjA)", fixed = TRUE)
  expect_false(grepl("$adj)", rhs, fixed = TRUE))
})

test_that("a prior on the prevalence intercept keeps a quasi-separated feature finite", {
  skip_if_not_installed("INLA")
  # taxon4 is absent only in the sample with an extreme covariate value
  s <- sim_hurdle(J = 4, n = 60)
  s$meta$depth <- c(-6, rnorm(59))
  s$counts[, 4] <- c(0, round(exp(4 + rnorm(59, 0, 0.4))))
  fit <- bayome(s$counts, s$meta, formula = ~ diagnosis + depth,
                min_prevalence_events = 1, verbosity = "quiet")
  r <- fit$results
  hit <- r[r$feature == "taxon4" & r$model == "prevalence", ]
  expect_true(all(is.na(hit$error)))
  expect_true(all(is.finite(hit$coef) & is.finite(hit$stderr)))
  expect_true(all(abs(hit$coef) < 15))
})

test_that("bm_prior(residual = ) fixes the residual variance prior", {
  expect_null(bm_prior()$residual)
  expect_equal(bm_prior(residual = c(3, 1))$residual, c(d0 = 3, s0_2 = 1))
  expect_error(bm_prior(residual = 1), "residual")
  expect_error(bm_prior(residual = c(3, -1)), "residual")
  expect_error(bm_prior(residual = c(Inf, 1)), "residual")
  m <- .bm_moderate_variances(c(0.1, 5, 2), c(10, 10, 10), fixed = c(d0 = 3, s0_2 = 1))
  expect_equal(m, list(d0 = 3, s02 = 1))
})

test_that("a fixed residual prior is used by the vb updates", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 6)
  # A very strong prior pulls every residual variance to s0_2.
  set.seed(3)
  fj <- bayome(s$counts, s$meta, formula = ~ diagnosis,
               prior = bm_prior(residual = c(1e6, 0.3)), save_models = TRUE,
               verbosity = "quiet")
  vj <- attr(fj$fits$joint, "bm_residual_variance")
  expect_equal(unname(vj), rep(0.3, length(vj)), tolerance = 1e-3)
  expect_equal(attr(fj$fits$joint, "bm_vb")$d0, 1e6)
})

test_that("the exposure gets its own structure, adjustment covariates are pooled", {
  skip_if_not_installed("INLA")
  s <- sim_hurdle(J = 6)
  set.seed(3)
  expect_message(
    fit <- bayome(s$counts, s$meta, formula = ~ diagnosis + age + (1 | subject),
                  save_models = TRUE, verbosity = "INFO"),
    "exposure = \"diagnosis\"")
  expect_named(fit$lambda, "diagnosisCD")
  expect_identical(fit$settings$exposure, "diagnosis")
  r <- fit$results[is.na(fit$results$error), ]
  age <- r[r$name == "age", ]
  expect_setequal(unique(age$model), c("prevalence", "abundance"))
  expect_true(all(is.finite(age$coef) & age$lower_95 <= age$upper_95))
  # Hyperparameters: lambda and tau for diagnosisCD, one tau per part for
  # age, one random-effect precision per part.
  hp <- rownames(fit$fits$joint$summary.hyperpar)
  expect_length(hp, 6)
  expect_equal(sum(grepl("age", hp)), 2)

  # Every covariate as exposure: one lambda each.
  fit2 <- bayome(s$counts, s$meta, formula = ~ diagnosis + age,
                 exposure = c("diagnosis", "age"),
                 verbosity = "quiet")
  expect_named(fit2$lambda, c("diagnosisCD", "age"))
})

test_that("q-values are BH on 2 * lfsr within each coefficient and part", {
  res <- data.frame(
    feature = rep(c("a", "b", "c"), each = 2), name = "x",
    model = rep(c("prevalence", "abundance"), 3),
    lfsr = c(0.001, 0.3, 0.4, 0.45, 0.01, 0.002), stringsAsFactors = FALSE)
  bh <- .bm_add_qvalues(res)
  pr <- res$model == "prevalence"
  expect_equal(bh$qval_individual[pr], p.adjust(pmin(2 * res$lfsr[pr], 1), "BH"))
  pj <- pbeta(pmin(2 * c(0.001, 0.4, 0.002), 1), 1, 2)
  expect_equal(unname(bh$qval_joint[c(1, 3, 5)]), p.adjust(pj, "BH"))
  expect_equal(bh$lfsr_joint, rep(c(0.001, 0.4, 0.002), each = 2))
})

test_that("q-values are computed separately for each coefficient", {
  # Coefficient "z" has many strong effects; "x" has none. Pooling them would
  # let the null features of "x" through.
  set.seed(1)
  n <- 100
  res <- data.frame(
    feature = rep(sprintf("f%03d", seq_len(n)), 2),
    name = rep(c("x", "z"), each = n), model = "prevalence",
    lfsr = c(stats::runif(n, 0.002, 0.5), rep(1e-4, n)), stringsAsFactors = FALSE)
  bh <- .bm_add_qvalues(res)
  ix <- res$name == "x"
  expect_equal(bh$qval_individual[ix], p.adjust(pmin(2 * res$lfsr[ix], 1), "BH"))
  expect_true(all(bh$qval_individual[ix] > 0.1))
  expect_true(all(bh$qval_individual[!ix] < 0.01))
  # Pooled BH would have selected some null features of "x".
  pooled <- p.adjust(pmin(2 * res$lfsr, 1), "BH")
  expect_gt(sum(pooled[ix] <= 0.1), 0)
  expect_equal(bh$qval_joint[ix], bh$qval_individual[ix])
})
