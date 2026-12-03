test_that("quadrant probabilities of bivariate normals are right", {
  set.seed(1)
  ma <- c(0.5, -1, 0.2)
  mb <- c(0.8, 0.3, -0.1)
  sa <- c(1, 0.7, 0.4)
  sb <- c(0.6, 1.2, 0.5)
  r <- c(0.6, -0.3, 0)
  qp <- .bm_quadrant_probs(ma, mb, sa, sb, r)
  expect_equal(rowSums(qp), rep(1, 3), tolerance = 1e-8)
  for (i in 1:3) {
    z1 <- stats::rnorm(4e5)
    z2 <- r[i] * z1 + sqrt(1 - r[i]^2) * stats::rnorm(4e5)
    a <- ma[i] + sa[i] * z1
    b <- mb[i] + sb[i] * z2
    # Monte Carlo sd is at most 0.0008 with 4e5 draws
    expect_lt(abs(qp$p_pos_pos[i] - mean(a > 0 & b > 0)), 0.004)
    expect_lt(abs(qp$p_neg_pos[i] - mean(a < 0 & b > 0)), 0.004)
  }
  # independent: product of the marginals
  expect_equal(qp$p_pos_pos[3], stats::pnorm(0.2 / 0.4) * stats::pnorm(-0.1 / 0.5),
               tolerance = 1e-6)
})

test_that("joint moments match the exact covariance of the latent field", {
  set.seed(1)
  A <- matrix(stats::rnorm(25), 5)
  Q <- crossprod(A) + diag(5)
  mu <- stats::rnorm(5)
  fit <- list(misc = list(configs = list(
    contents = list(tag = c("Predictor", "a", "b"), start = c(1, 3, 6), length = c(2, 3, 2)),
    config = list(list(Q = Matrix::triu(Matrix::Matrix(Q, sparse = TRUE)), mean = mu,
                       improved.mean = mu, theta = numeric(), log.posterior = 0)))))
  g <- .bm_latent_gaussian(fit)
  WA <- .bm_lincombs(g, 2, list(list(tag = "a", index = 1:2)))
  WB <- .bm_lincombs(g, 2, list(list(tag = "a", index = 3), list(tag = "b", index = 1:2)))
  jm <- .bm_joint_moments(g, WA, WB)
  V <- solve(Q)
  A_ <- as.matrix(WA)
  B_ <- as.matrix(WB)
  expect_equal(jm$mean_a, as.numeric(crossprod(A_, mu)))
  expect_equal(jm$sd_a, sqrt(diag(t(A_) %*% V %*% A_)))
  expect_equal(jm$cor, diag(t(A_) %*% V %*% B_) / (jm$sd_a * jm$sd_b))
})

test_that("the fit stores the joint posterior, consistent with the results", {
  skip_if_not_installed("INLA")
  set.seed(4)
  n <- 60
  meta <- data.frame(score = stats::rnorm(n), row.names = paste0("s", seq_len(n)))
  x <- as.numeric(scale(meta$score))
  counts <- sapply(1:15, function(j) {
    e <- if (j <= 4) 1 else 0
    p <- stats::rbinom(n, 1, stats::plogis(0.3 + e * x))
    p * round(exp(stats::rnorm(n, 5 + 0.6 * e * x, 0.5))) + p
  })
  colnames(counts) <- paste0("taxon", 1:15)
  rownames(counts) <- rownames(meta)
  f4 <- bayome(counts, meta, output = NULL, formula = ~ score, residual_t = FALSE,
               verbosity = "quiet")
  jp <- bm_joint_probabilities(f4, "score")
  expect_setequal(colnames(jp)[1:7], c("feature", "name", "mean_prevalence",
                                       "mean_abundance", "sd_prevalence",
                                       "sd_abundance", "cor"))
  expect_equal(rowSums(jp[, c("p_pos_pos", "p_pos_neg", "p_neg_pos", "p_neg_neg")]),
               rep(1, nrow(jp)), tolerance = 1e-6)
  r <- f4$results[f4$results$name == "score", ]
  pr <- r[r$model == "prevalence", ][match(jp$feature, r$feature[r$model == "prevalence"]), ]
  ab <- r[r$model == "abundance", ][match(jp$feature, r$feature[r$model == "abundance"]), ]
  # the marginals of the joint posterior are the results' probabilities
  expect_equal(jp$p_pos_pos + jp$p_pos_neg, pr$prob_positive, tolerance = 1e-6)
  expect_equal(jp$p_pos_pos + jp$p_neg_pos, ab$prob_positive, tolerance = 1e-6)
  expect_equal(jp$mean_abundance, ab$coef - ab$null_hypothesis, tolerance = 1e-8)
  expect_equal(jp$mean_prevalence, pr$coef, tolerance = 1e-8)
  # the link correlates the two effects; without it they are nearly independent
  expect_gt(stats::median(jp$cor), 0.1)
  f2 <- bayome(counts, meta, output = NULL, formula = ~ score, model_type = "II",
               residual_t = FALSE, verbosity = "quiet")
  expect_lt(abs(stats::median(bm_joint_probabilities(f2)$cor)), 0.05)
  # plot
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(print(bm_plot_joint_posterior(f4, "score")))
  expect_no_error(print(bm_plot_joint_posterior(f4, "score", features = c("taxon1", "taxon9"))))
  expect_error(bm_joint_probabilities(f4, "nope"), "exposure coefficient")

  # posterior of lambda: stored without save_models, consistent with fit$lambda
  lp <- f4$lambda_posterior$score
  expect_true(is.matrix(lp$marginal) || is.data.frame(lp$marginal))
  expect_equal(unname(lp$summary$mean), unname(f4$lambda[["score"]]), tolerance = 0.05)
  expect_gt(lp$prob_positive, 0.95)
  expect_no_error(print(bm_plot_lambda(f4)))
  expect_error(bm_plot_lambda(f2), "no lambda")
  expect_error(bm_plot_lambda(f4, "nope"), "No lambda")

  # decomposition: the terms add up to the abundance effect
  dc <- f4$decomposition
  ab <- r[r$model == "abundance", ][match(dc$feature, r$feature[r$model == "abundance"]), ]
  expect_equal(dc$common + dc$shared + dc$specific, dc$total, tolerance = 1e-6)
  expect_equal(dc$total, ab$coef, tolerance = 1e-8)
  expect_length(unique(round(dc$common, 10)), 1)
  expect_true(all(f2$decomposition$shared == 0))
  expect_no_error(print(bm_plot_decomposition(f4, "score")))
  expect_no_error(print(bm_plot_decomposition(f4, "score", features = c("taxon1", "taxon9"))))
  expect_error(bm_plot_decomposition(f4, "nope"), "exposure coefficient")
})
