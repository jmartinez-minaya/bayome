make_plot_fit <- function() {
  set.seed(1)
  n <- 40
  feats <- c("taxon_a", "taxon_b", "taxon_c")
  data <- as.data.frame(matrix(stats::rnorm(n * 3, -5), n, 3,
                               dimnames = list(paste0("s", 1:n), feats)))
  data[sample(n, 10), "taxon_a"] <- NA
  metadata <- data.frame(diagnosis = factor(rep(c("nonIBD", "CD"), n / 2)),
                         age = stats::rnorm(n), reads = stats::rnorm(n),
                         row.names = rownames(data))
  res <- expand.grid(feature = feats, name = c("diagnosisCD", "age", "reads"),
                     model = c("prevalence", "abundance"),
                     stringsAsFactors = FALSE)
  res$metadata <- ifelse(res$name == "diagnosisCD", "diagnosis", res$name)
  res$coef <- stats::rnorm(nrow(res))
  res$lower_95 <- res$coef - 1
  res$upper_95 <- res$coef + 1
  res$lfsr <- stats::runif(nrow(res), 0, 0.5)
  res$lfsr[1] <- 0.001
  res$lfsr_joint <- res$lfsr
  res$prob_positive <- stats::pnorm(res$coef / 0.4)
  res$null_hypothesis <- ifelse(res$model == "abundance", 0.1, 0)
  res$error <- NA_character_
  res$error[nrow(res)] <- "Too few non-zero samples for the abundance model"
  structure(list(results = res, data = data, metadata = metadata,
                 lambda = c(diagnosisCD = 0.4, age = 0, reads = 0),
                 settings = list(max_significance = 0.05)),
            class = "bayome")
}

draws <- function(p) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  print(p)
  invisible(TRUE)
}

test_that("plot functions return plots that draw", {
  fit <- make_plot_fit()
  plots <- list(
    bm_plot_summary(fit),
    bm_plot_summary(fit$results, coef_names = "diagnosisCD"),
    bm_plot_summary(fit, coef_names = c("diagnosisCD", "age"),
                    heatmap_names = character()),
    bm_plot_summary(fit, n_top = 2),
    bm_plot_effects(fit, "diagnosisCD"),
    bm_plot_link(fit, "diagnosisCD"),
    bm_plot_probability_map(fit, "diagnosisCD"),
    bm_plot_probability_map(fit$results, "diagnosisCD", prob = 0.9, n_labels = 2),
    bm_plot_association(fit, "taxon_a", "diagnosis"),
    bm_plot_association(fit, "taxon_a", "age")
  )
  for (p in plots) {
    expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
    expect_no_error(draws(p))
  }
})

test_that("coefficient plots draw when only one part, or none, is selected", {
  fit <- make_plot_fit()
  fit$results$lfsr <- 0.5
  fit$results$lfsr[fit$results$model == "abundance"][1] <- 0.001
  expect_no_error(draws(bm_plot_effects(fit, "diagnosisCD")))
  expect_no_error(draws(bm_plot_summary(fit)))
  fit$results$lfsr <- 0.5
  expect_no_error(draws(bm_plot_effects(fit, "diagnosisCD")))
})

test_that("bm_plot_probability_map classifies the patterns", {
  fit <- make_plot_fit()
  r <- fit$results
  r <- r[r$name == "diagnosisCD", ]
  r$prob_positive[r$feature == "taxon_a"] <- c(0.99, 0.97)   # prevalence, abundance
  r$prob_positive[r$feature == "taxon_b"] <- c(0.02, 0.10)
  r$prob_positive[r$feature == "taxon_c"] <- c(0.95, 0.60)
  r$error <- NA_character_
  p <- bm_plot_probability_map(r, "diagnosisCD")
  pat <- stats::setNames(as.character(p$data$pattern), p$data$feature)
  expect_equal(pat[["taxon_a"]], "Both positive")
  expect_equal(pat[["taxon_b"]], "Both negative")
  expect_equal(pat[["taxon_c"]], "Uncertain")
  r$prob_positive[r$feature == "taxon_c"] <- c(0.95, 0.05)
  p2 <- bm_plot_probability_map(r, "diagnosisCD")
  expect_equal(as.character(p2$data$pattern[p2$data$feature == "taxon_c"]),
               "Opposite directions")
  expect_error(bm_plot_probability_map(r, "diagnosisCD", prob = 0.4), "prob")
})

test_that("bm_plot_summary puts the exposure on the left and the rest in the heatmap", {
  fit <- make_plot_fit()
  fit$settings$exposure <- "diagnosis"
  p <- bm_plot_summary(fit)
  expect_s3_class(p, "patchwork")
  # Left: coefficient plot of the exposure; right: heatmap of the others.
  expect_setequal(unique(as.character(p[[1]]$data$name)), "diagnosisCD")
  expect_setequal(unique(as.character(p[[2]]$data$name)), c("age", "reads"))
  q <- bm_plot_summary(fit$results, coef_names = "age")
  expect_setequal(unique(as.character(q[[2]]$data$name)), c("diagnosisCD", "reads"))
})

test_that("bm_plot_summary ranks features on the coefficient plot only", {
  # "reads" has the strongest associations, in f04 to f10; the exposure
  # (diagnosisCD) only in f01 to f03.
  feats <- sprintf("f%02d", 1:10)
  res <- expand.grid(feature = feats, name = c("diagnosisCD", "reads"),
                     model = c("prevalence", "abundance"), stringsAsFactors = FALSE)
  res$metadata <- ifelse(res$name == "diagnosisCD", "diagnosis", "reads")
  res$coef <- seq_len(nrow(res)) / 10
  strong <- (res$name == "diagnosisCD" & res$feature %in% feats[1:3]) |
    (res$name == "reads" & res$feature %in% feats[4:10])
  res$lfsr <- ifelse(strong & res$name == "reads", 1e-8,
                     ifelse(strong, 0.01, 0.5))
  res$lfsr_joint <- res$lfsr
  res$error <- NA_character_
  fit <- structure(list(results = res, settings = list(max_significance = 0.05,
                                                       exposure = "diagnosis")),
                   class = "bayome")
  p <- bm_plot_summary(fit, n_top = 3)
  shown <- levels(droplevels(p[[1]]$data$feature))
  expect_setequal(shown, feats[1:3])
  expect_setequal(shown, levels(bm_plot_effects(fit, "diagnosisCD", n_top = 3)$data$feature))
  # the heatmap shows the other coefficients of the same features
  expect_setequal(unique(as.character(p[[2]]$data$feature)), feats[1:3])
  expect_setequal(unique(as.character(p[[2]]$data$name)), "reads")
})

test_that("bm_plot_summary shows prevalence and abundance in separate panels", {
  fit <- make_plot_fit()
  p <- bm_plot_summary(fit, coef_names = "diagnosisCD")
  expect_identical(levels(p[[1]]$data$panel),
                   c("Prevalence (log-odds)", "Abundance (log2)"))
  expect_setequal(unique(as.character(p[[1]]$data$panel[p[[1]]$data$model == "abundance"])),
                  "Abundance (log2)")
  p2 <- bm_plot_summary(fit, coef_names = c("diagnosisCD", "age"))
  expect_length(levels(p2[[1]]$data$panel), 4)
  expect_no_error(draws(p2))
})

test_that("plot helpers rank features and drop errors", {
  fit <- make_plot_fit()
  res <- .bm_plot_results(fit)
  expect_false(any(!is.na(res$error)))
  expect_identical(.bm_top_features(fit$results, 1), "taxon_a")
  fit$settings$max_significance <- 0.1
  expect_equal(.bm_plot_threshold(fit, NULL), 0.1)
  expect_equal(.bm_plot_threshold(fit$results, NULL), 0.05)
  expect_equal(.bm_plot_threshold(fit$results, 0.2), 0.2)
})

test_that("bm_plot_link shows lambda and plot inputs are checked", {
  fit <- make_plot_fit()
  p <- bm_plot_link(fit, "diagnosisCD")
  expect_match(ggplot2::get_labs(p)$subtitle, "0.40")
  expect_error(bm_plot_effects(fit, "nope"), "not found")
  expect_error(bm_plot_summary(fit, coef_names = "nope"), "not found")
  expect_error(bm_plot_summary(list(a = 1)), "bayome object")
  expect_error(bm_plot_association(fit, "nope", "diagnosis"), "not found")
  expect_error(bm_plot_association(fit$results, "taxon_a", "diagnosis"),
               "are needed")
})
