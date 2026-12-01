crit_data <- function(seed = 5) {
  set.seed(seed)
  n <- 50
  meta <- data.frame(group = factor(rep(c("a", "b"), each = n / 2)), age = stats::rnorm(n),
                     row.names = paste0("s", seq_len(n)))
  x <- as.numeric(meta$group == "b")
  counts <- sapply(1:12, function(j) {
    p <- stats::rbinom(n, 1, stats::plogis(0.5 + (j <= 3) * x))
    p * round(exp(stats::rnorm(n, 4 + (j <= 3) * x, 0.5))) + p
  })
  colnames(counts) <- paste0("taxon", 1:12)
  rownames(counts) <- rownames(meta)
  list(counts = counts, meta = meta)
}

test_that("Gauss-Hermite quadrature integrates polynomials exactly", {
  gh <- .bm_gauss_hermite(30)
  w <- gh$w / sqrt(pi)                      # E over N(0, 1/2) ...
  z <- sqrt(2) * gh$x                       # ... so z ~ N(0, 1)
  expect_equal(sum(w), 1)
  expect_equal(sum(w * z^2), 1)
  expect_equal(sum(w * z^4), 3)
})

test_that("pointwise criteria agree with numerical integration", {
  obs <- data.frame(part = c("prevalence", "prevalence", "abundance"), feature = "f",
                    y = c(1, 0, 1.3), prec = c(NA, NA, 2))
  m <- c(0.4, -1, 1)
  s <- c(0.8, 0.5, 0.3)
  pc <- .bm_pointwise_criteria(obs, m, s)
  logp <- function(i, eta) {
    if (obs$part[i] == "abundance") stats::dnorm(obs$y[i], eta, sqrt(1 / obs$prec[i]), log = TRUE)
    else if (obs$y[i] == 1) stats::plogis(eta, log.p = TRUE) else stats::plogis(-eta, log.p = TRUE)
  }
  for (i in 1:3) {
    E <- function(f) stats::integrate(function(e) f(e) * stats::dnorm(e, m[i], s[i]),
                                      m[i] - 12 * s[i], m[i] + 12 * s[i],
                                      rel.tol = 1e-10)$value
    e1 <- E(function(e) logp(i, e))
    expect_equal(pc$dbar[i], -2 * e1, tolerance = 1e-6)
    expect_equal(pc$dhat[i], -2 * logp(i, m[i]), tolerance = 1e-8)
    expect_equal(pc$lppd[i], log(E(function(e) exp(logp(i, e)))), tolerance = 1e-6)
    expect_equal(pc$pwaic[i], E(function(e) logp(i, e)^2) - e1^2, tolerance = 1e-5)
    expect_equal(pc$lcpo[i], -log(E(function(e) exp(-logp(i, e)))), tolerance = 1e-6)
  }
  # no Gaussian CPO when the posterior of eta is wider than the residual sd
  wide <- .bm_pointwise_criteria(obs[3, ], 1, 1)
  expect_true(is.na(wide$lcpo))
})

test_that("bm_criteria() matches INLA's own DIC, WAIC and CPO", {
  skip_if_not_installed("INLA")
  d <- crit_data()
  suppressMessages(trace(INLA::inla, tracer = quote({
    control.compute$dic <- TRUE
    control.compute$waic <- TRUE
    control.compute$cpo <- TRUE
  }), where = asNamespace("INLA"), print = FALSE))
  on.exit(suppressMessages(untrace(INLA::inla, where = asNamespace("INLA"))), add = TRUE)
  f <- bayome(d$counts, d$meta, output = NULL, formula = ~ group + age, save_models = TRUE,
              verbosity = "quiet")
  jf <- f$fits$joint
  obs <- attr(jf, "bm_obs")
  cr <- bm_criteria(f)
  for (p in c("prevalence", "abundance")) {
    i <- obs$part == p
    r <- cr[cr$part == p, ]
    expect_equal(r$n, sum(i))
    expect_equal(r$DIC, sum(jf$dic$local.dic[i]), tolerance = 1e-3)
    expect_equal(r$pD, sum(jf$dic$local.p.eff[i]), tolerance = 1e-3)
    expect_equal(r$WAIC, sum(jf$waic$local.waic[i]), tolerance = 1e-3)
    expect_equal(r$LCPO, -mean(log(jf$cpo$cpo[i])), tolerance = 1e-3)
  }
  expect_equal(cr$mlik[cr$part == "total"], unname(jf$mlik[1, 1]))
  byf <- bm_criteria(f, by = "feature")
  expect_equal(sum(byf$DIC), cr$DIC[cr$part == "total"])
})

test_that("bm_compare() compares fits on the shared features", {
  skip_if_not_installed("INLA")
  d <- crit_data()
  f4 <- bayome(d$counts, d$meta, output = NULL, formula = ~ group + age, save_models = TRUE,
               verbosity = "quiet")
  f1 <- bayome(d$counts, d$meta, output = NULL, formula = ~ group + age, model_type = "I",
               save_models = TRUE, verbosity = "quiet")
  cmp <- bm_compare(f1, f4)
  expect_setequal(cmp$model, c("I", "IV"))
  expect_setequal(cmp$part, c("prevalence", "abundance", "total"))
  for (p in unique(cmp$part)) {
    expect_equal(min(cmp$dDIC[cmp$part == p]), 0)
    expect_equal(min(cmp$dLCPO[cmp$part == p]), 0)
  }
  expect_error(bm_compare(f4, f4), "Name the fits")
  expect_error(bm_criteria(bayome(d$counts, d$meta, output = NULL, formula = ~ group,
                                  verbosity = "quiet")), "save_models")
})
