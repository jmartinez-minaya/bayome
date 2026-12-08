#' Bayesian occurrence-abundance microbiome estimation (MaAsLin3-compatible)
#'
#' Main entry point of bayome. The arguments follow `maaslin3::maaslin3()`
#' so that an existing MaAsLin3 call can be reused by changing only the
#' function name. Bayesian settings are optional extras.
#'
#' bayome fits a two-part (hurdle) model:
#' * **prevalence**: presence/absence, binomial likelihood with logit link,
#'   using all samples;
#' * **abundance**: transformed abundance (log2 of the normalised value by
#'   default), Gaussian likelihood, using only the samples where the feature
#'   is present.
#'
#' All features and both parts are fitted in one INLA model. The model
#' distinguishes the `exposure` (the variable of interest) from the
#' adjustment covariates (all the others), and `model_type` sets how much
#' information is shared across features and between the two parts.
#'
#' As in MaAsLin3, the pipeline is normalise, filter, transform, then fit.
#'
#' @param input_data Feature table (data frame or matrix). Samples may be in
#'   rows or columns; they are matched to `input_metadata` by name.
#' @param input_metadata Metadata data frame with samples in rows.
#' @param output Output directory for `all_results.tsv` and
#'   `significant_results.tsv`, or `NULL` to write nothing.
#' @param formula One-sided formula or string in MaAsLin3 notation, e.g.
#'   `~ diagnosis + age + (1 | subject)`.
#' @param fixed_effects,random_effects,group_effects,ordered_effects,strata_effects
#'   Alternative to `formula`, as in `maaslin3()`. Ignored if `formula` is
#'   given.
#' @param reference Reference levels, as in `maaslin3()`, e.g.
#'   `"diagnosis,nonIBD"` or `c("diagnosis,nonIBD", "site,A")`.
#' @param min_abundance,min_prevalence,max_prevalence,zero_threshold,min_variance
#'   Feature filtering thresholds, as in `maaslin3()`.
#' @param min_nonzero_abundance Minimum number of non-zero samples for a
#'   feature to get an abundance part (default 3; at least 3, so that the t
#'   correction has more than 2 degrees of freedom). In model types `"I"` to
#'   `"V"` a feature with fewer non-zero samples than columns of the design
#'   is still fitted: its abundance effects borrow from the priors, the
#'   pooled effects and, in types `"IV"` and `"V"`, its prevalence effect, and
#'   their intervals are correspondingly wide. Model type `"0"` shares
#'   nothing, so it needs at least `p + 3` non-zero samples (`p`: columns of
#'   the design; `p + 1` with `residual_t = FALSE`).
#' @param min_prevalence_events Minimum number of presences, and of absences,
#'   for a feature to get a prevalence part (default 3). With fewer, the
#'   logistic regression is (quasi-)separated: its effects say little beyond
#'   the prior, and the poorly identified prevalence effect would also enter
#'   the abundance part through the link `lambda`. Such features keep their
#'   abundance part (without the link) and get an `error` in the prevalence
#'   rows, as features present in every sample. `1` fits every feature with
#'   at least one presence and one absence, as earlier versions.
#' @param max_significance Threshold on `lfsr` / `lfsr_joint` for selected
#'   associations (default 0.05): the printed summary, the plots and
#'   `significant_results.tsv`. See Details.
#' @param normalization,transform Pre-processing, as in `maaslin3()`.
#' @param standardize Z-score continuous metadata used as fixed effects.
#' @param prior Priors, see [bm_prior()].
#' @param model_type How information is shared. For feature `j` and exposure
#'   coefficient `k`, the effects are `beta^P_jk = mu^P_k + u^P_jk`
#'   (prevalence) and `beta^A_jk = mu^A_k + lambda_k * u^P_jk + e_jk`
#'   (abundance); the prevalence deviations `u^P_jk` are never pooled. Types
#'   `"0"` to `"IV"` are nested, each adding one way of sharing information
#'   across features to the previous one:
#'   * `"0"`: nothing shared, as one model per feature (MaAsLin3's model,
#'     fitted the Bayesian way). Exposure deviations and adjustment effects
#'     get fixed normal priors (`adjustment_sd_prevalence` and
#'     `adjustment_sd_abundance` in [bm_prior()]), `lambda = 0`, and each
#'     feature its own residual variance. The t correction then uses `n_j - p`
#'     degrees of freedom (`p`: columns of the design), so the abundance part
#'     needs at least `p + 3` non-zero samples.
#'   * `"I"`: + residual variances moderated across features, as in limma
#'     (`d0`, `s0^2`; see `residual_t`).
#'   * `"II"`: + adjustment effects pooled across features, in each part
#'     separately: `g_jl = m_l + h_jl`, `h_jl ~ N(0, 1/tau_l)`, with a common
#'     mean `m_l` and `tau_l` estimated (PC prior, `random` in [bm_prior()]).
#'     Shrinks the adjustment effects of features with little data towards
#'     the common effect, not towards 0.
#'   * `"III"`: + exposure deviations in the abundance pooled across
#'     features, `e_jk ~ N(0, 1/tau_k)`.
#'   * `"IV"` (default): + the prevalence-abundance link `lambda_k`, one per
#'     exposure coefficient, estimated from all features (`N(0, 1)` prior).
#'     The abundance data then also inform the prevalence effects, and the
#'     other way round. Features without a prevalence part (present in
#'     nearly every sample, see `min_prevalence_events`) have no copy
#'     `lambda_k * u^P_jk`, so their deviations `e_jk` get their own pooled
#'     precision `tau0_k`: with one `tau_k` for all features, the features
#'     with the link, where `lambda_k * u^P_jk` explains most of the
#'     variation, would pull it up and shrink the others towards `mu^A_k`,
#'     making their abundance effects nearly identical and overconfident.
#'   * `"V"`: type `"II"` + `lambda_k`, without pooling `e_jk`.
#'
#'   Types `"III"` and `"V"` are meant for ablation studies: in simulations,
#'   type `"IV"` ranked true associations better than both, and type `"V"`
#'   behaved like type `"II"`. Pooling the exposure (types `"III"` and
#'   `"IV"`) shrinks the abundance effects towards their common value; for
#'   effect sizes, types `"0"` to `"II"` are unbiased. With strong
#'   confounders that have large effects on a few features, pooling the
#'   adjustment effects (types `"II"` to `"V"`) can under-adjust them; type
#'   `"I"` adjusts each feature fully.
#' @param exposure The variable(s) of interest: names of fixed-effect
#'   variables of the formula (for example `"diagnosis"`). Their coefficients
#'   get the structure set by `model_type`; the other covariates are
#'   adjustment covariates. Default: the first variable of the formula.
#' @param int_strategy How INLA integrates over the hyperparameters (INLA's
#'   `int.strategy`): `"auto"`, `"ccd"`, `"grid"` or `"eb"` (empirical Bayes:
#'   only the posterior mode of the hyperparameters). `"auto"` means `"eb"`:
#'   the hyperparameters are well estimated from all features, and
#'   integrating over them (`"ccd"`) changes the results little but makes
#'   the final fit several times slower. With `"eb"`, once the `"vb"`
#'   residual variances have converged the last `"vb"` fit is used as the
#'   final fit, with no extra INLA run.
#' @param residual_t Account for the uncertainty of the `"vb"` residual
#'   variances in the abundance effects (default `TRUE`). INLA fits the
#'   abundance part with each residual variance fixed at its `"vb"`
#'   estimate, which treats it as known and makes the intervals of features
#'   with few non-zero samples too narrow. Averaging over the variational
#'   posterior of the variance, `sigma_j^2 ~ scaled-Inv-chi2(d0 + n_j, .)`,
#'   turns the effect into a Student t with `d0 + n_j` degrees of freedom
#'   (`n_j`: non-zero samples of feature `j`), as limma's moderated t. Only
#'   the part of the effect that depends on `sigma_j^2` is inflated (not the
#'   prevalence-linked part `lambda * u_P`; Welch-Satterthwaite approximation
#'   for the sum). It changes `stderr`, the credible interval,
#'   `prob_positive`, `lfsr` and the median comparison, not `coef`; with
#'   many non-zero samples the correction is negligible. No correction when
#'   all variances are estimated equal (`d0 = Inf`). `FALSE` gives the
#'   Gaussian summaries.
#' @param median_comparison_abundance,median_comparison_prevalence Compare
#'   each coefficient with the median of that coefficient across features
#'   instead of with zero, as in `maaslin3()`. This corrects for
#'   compositionality: with relative abundances, when some features increase
#'   the others appear to decrease. On by default for abundance, off for
#'   prevalence (as in MaAsLin3); see Details.
#' @param median_comparison_abundance_threshold,median_comparison_prevalence_threshold
#'   Minimum distance from the reference for an effect to count, on the
#'   coefficient scale. With threshold `t`, `lfsr = min(P(delta <= t),
#'   P(delta >= -t))` where `delta = coef - reference`.
#' @param median_comparison_central_share Share of features averaged into the
#'   reference of the median comparison (default 0.5): the reference is the
#'   mean of the coefficients of the features whose posterior means are
#'   closest to the median, at least two. Small shares approach the median
#'   but give a noisier reference; `1` is the mean of all features. The
#'   number of associations can depend strongly on this choice when the
#'   coefficients are skewed across features, so it is worth checking a few
#'   values (for example 0.2, 0.5 and 1); see Details.
#' @param subtract_median If `TRUE`, `coef`, `stderr` and the credible
#'   interval describe `coef - reference` instead of the raw coefficient.
#' @param save_models Keep the INLA fit in the result (`fits$joint`).
#' @param cores Number of threads used by INLA.
#' @param inla_args A named list of extra arguments for [INLA::inla()], used
#'   in every INLA fit (the `"vb"` fits and the final fit). For example,
#'   `list(verbose = TRUE)` prints INLA's own output, and
#'   `list(control.inla = list(strategy = "laplace"))` changes INLA's
#'   approximation. The lists `control.compute` and `control.inla` are merged
#'   with bayome's own settings. Arguments that bayome sets itself cannot be
#'   given here: the model (`formula`, `data`, `family`, `Ntrials`, `scale`,
#'   `E`, `offset`, `weights`, `strata`, `control.family`,
#'   `control.predictor`, `control.mode`, ...), the priors (`control.fixed`;
#'   use [bm_prior()]), the threads (`num.threads`; use `cores`), the
#'   integration strategy (`control.inla$int.strategy`; use `int_strategy`)
#'   and `control.compute$config`, which the posterior summaries need.
#' @param verbosity How much progress to print, with MaAsLin3's levels:
#'   `"FINEST"` or `"DEBUG"` print every step, including each `"vb"`
#'   iteration with its time; `"INFO"` prints the main steps only (filtering,
#'   the model, the number of `"vb"` iterations, the final fit and `lambda`);
#'   `"WARN"`, `"ERROR"` or `"quiet"` print nothing. Case is ignored.
#'   Warnings and errors are always shown. INLA's own output is controlled
#'   by `inla_args = list(verbose = TRUE)`.
#' @param ... Other `maaslin3()` arguments. They are accepted for
#'   compatibility but not used; a warning lists them.
#'
#' @return An object of class `bayome`: a list with `results` (one row per
#'   feature, coefficient and model part), `fits` (the INLA fit in
#'   `fits$joint` if `save_models = TRUE`), `lambda` (the estimated
#'   prevalence-abundance links, one per exposure coefficient; `NULL` for
#'   model types without the link), `lambda_posterior` (for each `lambda`,
#'   its posterior `marginal`, a `summary` and `prob_positive` = P(lambda >
#'   0 | data); see [bm_plot_lambda()]), `joint_posterior` (the joint posterior of
#'   the prevalence and abundance effects of the exposure, one row per
#'   feature with both parts; see [bm_joint_probabilities()]),
#'   `decomposition` (the abundance effect of the exposure split into its
#'   common, shared and specific terms; see [bm_plot_decomposition()]), the processed
#'   `data` and `metadata`, the
#'   INLA `model` specification and the `settings`. Results columns follow
#'   MaAsLin3 (`feature`, `metadata`, `value`, `name`, `coef`, `stderr`,
#'   `error`, `model`, `N`, `N_not_zero`): `coef` and `stderr` are the
#'   posterior mean and standard deviation. There are no p-values or
#'   q-values. Extra columns: `lower_95`, `upper_95` (95% credible interval),
#'   `prob_positive` (posterior probability that the effect is positive),
#'   `lfsr` (local false sign rate of each part), `lfsr_joint` (the smaller
#'   `lfsr` of the two parts) and `null_hypothesis`
#'   (the posterior mean of the reference; 0 when the coefficient was
#'   compared with zero).
#'
#' @details
#' **Median comparison.** For each coefficient (for example `diagnosisCD`),
#' each feature is compared with a robust reference, as MaAsLin3 does with
#' the median across features: the mean of the central 50% of features
#' (those whose posterior means are closest to the median;
#' `median_comparison_central_share`). The reference stands for "no change
#' relative to the other features" and the data do not fix it: when the
#' coefficients are skewed across features, wider shares move it towards
#' the mean and change which features differ from it. The difference
#' `delta = beta - reference` is a linear combination of the latent field,
#' so its posterior, including the uncertainty of the reference and its
#' covariance with the feature, is computed exactly from INLA's Gaussian
#' approximation, without sampling: the results are reproducible and the
#' `lfsr` keeps its resolution for very small values. Coefficients present
#' in fewer than three features are compared with zero.
#'
#' **Selection.** An association is selected when its `lfsr` is at most
#' `max_significance` (default 0.05), that is, when the posterior
#' probability of the sign of the effect (relative to its reference) is at
#' least 95% (Stephens, 2017). `lfsr_joint` selects features associated in
#' at least one part. The lfsr controls sign errors: the mean `lfsr` of the
#' selected associations is their posterior expected proportion of wrong
#' signs, whatever the number of features, and in the hierarchical model
#' types partial pooling across features provides the adjustment for
#' multiplicity (Gelman et al., 2012). It does not control false
#' discoveries of exactly null effects: with the continuous (normal) priors
#' of bayome the posterior puts no mass on "no effect". A minimum effect
#' (`median_comparison_abundance_threshold`,
#' `median_comparison_prevalence_threshold`) makes near-null effects count
#' as errors.
#' @references
#' Stephens M (2017). False discovery rates: a new deal. Biostatistics,
#' 18(2), 275-294. \doi{10.1093/biostatistics/kxw041}
#'
#' Gelman A, Hill J, Yajima M (2012). Why we (usually) don't have to worry
#' about multiple comparisons. Journal of Research on Educational
#' Effectiveness, 5(2), 189-211. \doi{10.1080/19345747.2011.618213}
#'
#' Nickols WA, Kuntz T, Shen J, Maharjan S, Mallick H, Franzosa EA,
#' Thompson KN, Nearing JT, Huttenhower C (2026). MaAsLin 3: refining and
#' extending generalized multivariable linear models for meta-omic
#' association discovery. Nature Methods, 23, 554-564.
#' \doi{10.1038/s41592-025-02923-9}
#' @author Joaquín Martínez-Minaya
#' @export
bayome <- function(input_data,
                   input_metadata = NULL,
                   output = NULL,
                   formula = NULL,
                   fixed_effects = NULL,
                   reference = NULL,
                   random_effects = NULL,
                   group_effects = NULL,
                   ordered_effects = NULL,
                   strata_effects = NULL,
                   min_abundance = 0,
                   min_prevalence = 0,
                   max_prevalence = 1.01,
                   zero_threshold = 0,
                   min_variance = 0,
                   min_nonzero_abundance = 3,
                   min_prevalence_events = 3,
                   max_significance = 0.05,
                   normalization = c("TSS", "CLR", "NONE"),
                   transform = c("LOG", "PLOG", "NONE"),
                   standardize = TRUE,
                   prior = bm_prior(),
                   model_type = "IV",
                   exposure = NULL,
                   int_strategy = c("auto", "ccd", "grid", "eb"),
                   residual_t = TRUE,
                   median_comparison_abundance = TRUE,
                   median_comparison_prevalence = FALSE,
                   median_comparison_abundance_threshold = 0,
                   median_comparison_prevalence_threshold = 0,
                   median_comparison_central_share = 0.5,
                   subtract_median = FALSE,
                   save_models = FALSE,
                   cores = 1,
                   inla_args = list(),
                   verbosity = "FINEST",
                   ...) {
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("bayome needs the INLA package: install.packages(\"INLA\", ",
         "repos = c(getOption(\"repos\"), ",
         "INLA = \"https://inla.r-inla-download.org/R/stable\"))",
         call. = FALSE)
  }
  normalization <- match.arg(normalization)
  transform <- match.arg(transform)
  model_type <- as.character(model_type)
  if (length(model_type) != 1 || !model_type %in% .bm_model_types) {
    stop(sprintf("`model_type` must be one of %s.",
                 paste0("\"", .bm_model_types, "\"", collapse = ", ")), call. = FALSE)
  }
  int_strategy <- match.arg(int_strategy)
  if (!is.logical(residual_t) || length(residual_t) != 1 || is.na(residual_t)) {
    stop("`residual_t` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(min_nonzero_abundance) || length(min_nonzero_abundance) != 1 ||
      is.na(min_nonzero_abundance) || min_nonzero_abundance < 3) {
    stop("`min_nonzero_abundance` must be a number of at least 3.", call. = FALSE)
  }
  if (!is.numeric(median_comparison_central_share) ||
      length(median_comparison_central_share) != 1 ||
      is.na(median_comparison_central_share) || median_comparison_central_share <= 0 ||
      median_comparison_central_share > 1) {
    stop("`median_comparison_central_share` must be a number in (0, 1].", call. = FALSE)
  }
  if (!is.numeric(min_prevalence_events) || length(min_prevalence_events) != 1 ||
      is.na(min_prevalence_events) || min_prevalence_events < 1) {
    stop("`min_prevalence_events` must be a number of at least 1.", call. = FALSE)
  }
  if (!inherits(prior, "bm_prior")) {
    stop("`prior` must be created with bm_prior().", call. = FALSE)
  }
  if (is.null(input_metadata)) {
    stop("`input_metadata` is required.", call. = FALSE)
  }
  .bm_check_inla_args(inla_args, names(formals(INLA::inla)))
  verbosity <- .bm_check_verbosity(verbosity)
  extra <- list(...)
  if (length(extra)) {
    warning(sprintf("These arguments are not supported and were ignored: %s",
                    paste(names(extra), collapse = ", ")), call. = FALSE)
  }
  # `say`: main steps ("INFO" and above); `say_detail`: every step.
  say <- function(...) {
    if (verbosity %in% c("FINEST", "DEBUG", "INFO")) message(...)
  }
  say_detail <- function(...) {
    if (verbosity %in% c("FINEST", "DEBUG")) message(...)
  }

  if (is.null(formula)) {
    formula <- bm_compose_formula(fixed_effects, random_effects, group_effects,
                                  ordered_effects, strata_effects)
  }
  parsed <- bm_parse_formula(formula)
  if (length(parsed$ordered)) {
    stop("ordered() is not supported yet; use the variable as a fixed effect.",
         call. = FALSE)
  }
  candidates <- c(parsed$fixed, parsed$group)
  if (!length(candidates)) {
    stop("The model needs at least one fixed-effect covariate.", call. = FALSE)
  }
  if (is.null(exposure)) {
    exposure <- candidates[1]
    say(sprintf(paste0("exposure = \"%s\" (the first variable of the formula); ",
                       "the other covariates are adjustment covariates."), exposure))
  }
  miss <- setdiff(exposure, candidates)
  if (length(miss)) {
    stop(sprintf("`exposure` must be fixed-effect variables of the formula; not found: %s.",
                 paste(miss, collapse = ", ")), call. = FALSE)
  }

  aligned <- .bm_align_samples(input_data, input_metadata)
  metadata <- .bm_apply_reference(aligned$metadata, reference)
  metadata <- .bm_drop_incomplete(metadata, parsed, say)
  features <- aligned$data[rownames(metadata), , drop = FALSE]

  features <- .bm_normalize(features, normalization, zero_threshold)
  n_before <- ncol(features)
  features <- .bm_filter(features, min_abundance, min_prevalence,
                         max_prevalence, min_variance)
  say(sprintf("%d of %d features kept after filtering.", ncol(features), n_before))
  if (!ncol(features)) stop("No features left after filtering.", call. = FALSE)
  features <- .bm_transform(features, transform)

  if (standardize) metadata <- .bm_standardize(metadata, parsed)
  model <- bm_inla_formula(parsed, metadata, response = "Y", prior = prior)
  design <- .bm_design(model)
  info <- design$coef_info
  exposure_cols <- info$column[info$metadata %in% exposure]

  # Parts that cannot be fitted for a feature. In model types I-V the
  # abundance effects of a feature with few non-zero samples are informed by
  # the priors, the pooled effects, its prevalence effect (lambda) and the
  # moderated residual variance, so `min_nonzero_abundance` is enough.
  # Model type 0 shares nothing: each feature needs more samples than
  # columns of the design, and nu_j = n_nz - p > 2 for its t correction.
  min_nz <- if (model_type == "0") {
    max(min_nonzero_abundance, ncol(design$X) + if (residual_t) 3 else 1)
  } else {
    min_nonzero_abundance
  }
  # The prevalence part needs `min_prevalence_events` presences and as many
  # absences: with fewer, the logistic regression is (quasi-)separated and
  # its effects are only the prior. Such features keep their abundance part,
  # without the lambda link.
  skip_reason <- function(y, part) {
    n_nz <- sum(!is.na(y))
    if (part == "prevalence") {
      if (n_nz == 0) return("Feature absent in all samples")
      if (n_nz == length(y)) return("Feature present in all samples: prevalence model not fitted")
      if (min(n_nz, length(y) - n_nz) < min_prevalence_events) {
        return(sprintf(paste("Fewer than %d presences or absences (%d and %d):",
                             "prevalence model not fitted"),
                       min_prevalence_events, n_nz, length(y) - n_nz))
      }
    } else if (n_nz < min_nz) {
      return("Too few non-zero samples for the abundance model")
    }
    NA_character_
  }
  reasons <- vapply(.bm_parts, function(part) {
    vapply(features, skip_reason, character(1), part = part)
  }, character(ncol(features)))
  reasons <- matrix(reasons, ncol = 2, dimnames = list(colnames(features), .bm_parts))
  ok_prev <- is.na(reasons[, "prevalence"])
  ok_abun <- is.na(reasons[, "abundance"])
  if (sum(ok_prev | ok_abun) < 2) {
    reasons[ok_prev, "prevalence"] <- "Fewer than two features can be fitted"
    reasons[ok_abun, "abundance"] <- "Fewer than two features can be fitted"
    ok_prev[] <- ok_abun[] <- FALSE
  }
  empty_rows <- function(j, part, msg) {
    .bm_empty_rows(design, part, colnames(features)[j], features[[j]], msg)
  }
  pieces <- list()
  for (part in .bm_parts) {
    for (j in which(!is.na(reasons[, part]))) {
      pieces[[length(pieces) + 1]] <- empty_rows(j, part, reasons[j, part])
    }
  }

  fits <- NULL
  lambda <- NULL
  joint_posterior <- NULL
  lambda_posterior <- NULL
  decomposition <- NULL
  if (any(ok_prev | ok_abun)) {
    say(sprintf("Fitting the joint model for %d features (%d prevalence, %d abundance)...",
                sum(ok_prev | ok_abun), sum(ok_prev), sum(ok_abun)))
    control <- list(num.threads = paste0(cores, ":1"), int_strategy = int_strategy,
                    vb_tol = 0.01, vb_max_iter = 10, residual_t = residual_t,
                    inla_args = inla_args, say = say, say_detail = say_detail,
                    central_share = median_comparison_central_share)
    jf <- tryCatch(
      .bm_fit_joint(features, ok_prev, ok_abun, model, design, prior, model_type,
                    exposure_cols,
                    compare = c(prevalence = median_comparison_prevalence,
                                abundance = median_comparison_abundance),
                    threshold = c(prevalence = median_comparison_prevalence_threshold,
                                  abundance = median_comparison_abundance_threshold),
                    subtract_median = subtract_median,
                    control = control),
      error = function(e) conditionMessage(e))
    if (is.character(jf)) {
      for (part in .bm_parts) {
        ok <- if (part == "prevalence") ok_prev else ok_abun
        for (j in which(ok)) {
          pieces[[length(pieces) + 1]] <- empty_rows(j, part, paste("INLA error:", jf))
        }
      }
    } else {
      pieces[[length(pieces) + 1]] <- jf$results
      if (save_models) fits <- list(joint = jf$fit)
      lambda <- jf$lambda
      joint_posterior <- jf$joint
      lambda_posterior <- jf$lambda_posterior
      decomposition <- jf$decomposition
      if (!is.null(lambda)) {
        say(sprintf("Prevalence-abundance link (lambda): %s",
                    paste(sprintf("%s = %.2f", names(lambda), lambda), collapse = ", ")))
      }
    }
  }
  res <- .bm_add_lfsr_joint(do.call(rbind, pieces))
  res <- res[order(!is.na(res$error), res$lfsr), c(
    "feature", "metadata", "value", "name", "coef", "stderr", "lower_95",
    "upper_95", "prob_positive", "lfsr", "lfsr_joint", "null_hypothesis",
    "error", "model", "N", "N_not_zero")]
  rownames(res) <- NULL

  if (!is.null(output)) .bm_write_results(res, output, max_significance)

  structure(
    list(
      results = res,
      fits = fits,
      lambda = lambda,
      lambda_posterior = lambda_posterior,
      joint_posterior = joint_posterior,
      decomposition = decomposition,
      data = features,
      metadata = metadata,
      model = model,
      settings = list(
        output = output, formula = formula,
        min_abundance = min_abundance, min_prevalence = min_prevalence,
        max_prevalence = max_prevalence, zero_threshold = zero_threshold,
        min_variance = min_variance, min_nonzero_abundance = min_nonzero_abundance,
        min_prevalence_events = min_prevalence_events,
        max_significance = max_significance,
        normalization = normalization, transform = transform,
        standardize = standardize, prior = prior, model_type = model_type,
        exposure = exposure, int_strategy = int_strategy, residual_t = residual_t,
        median_comparison_abundance = median_comparison_abundance,
        median_comparison_central_share = median_comparison_central_share,
        median_comparison_prevalence = median_comparison_prevalence,
        median_comparison_abundance_threshold = median_comparison_abundance_threshold,
        median_comparison_prevalence_threshold = median_comparison_prevalence_threshold,
        subtract_median = subtract_median,
        cores = cores, inla_args = inla_args, verbosity = verbosity
      )
    ),
    class = "bayome"
  )
}

#' @export
print.bayome <- function(x, ...) {
  r <- x$results
  thr <- x$settings$max_significance
  cat("<bayome>\n")
  cat(sprintf("  %d samples, %d features, formula: %s\n", nrow(x$data),
              ncol(x$data), deparse1(.bm_as_rhs_formula(x$settings$formula))))
  for (part in unique(r$model)) {
    i <- r$model == part
    cat(sprintf("  %-10s %d associations with lfsr <= %g\n", part,
                sum(r$lfsr[i] <= thr & is.na(r$error[i]), na.rm = TRUE),
                thr))
  }
  invisible(x)
}

# --- internal helpers -------------------------------------------------------

.bm_write_results <- function(res, output, max_significance) {
  if (!dir.exists(output)) dir.create(output, recursive = TRUE)
  utils::write.table(res, file.path(output, "all_results.tsv"), sep = "\t",
                     quote = TRUE, row.names = FALSE)
  sig <- res[is.na(res$error) &
               ((!is.na(res$lfsr) & res$lfsr <= max_significance) |
                  (!is.na(res$lfsr_joint) & res$lfsr_joint <= max_significance)), ]
  utils::write.table(sig, file.path(output, "significant_results.tsv"),
                     sep = "\t", quote = TRUE, row.names = FALSE)
  invisible(NULL)
}

# Drops samples with missing values in any variable used by the model.
.bm_drop_incomplete <- function(metadata, parsed, say) {
  vars <- unique(c(
    all.vars(stats::as.formula(paste("~", paste(c("1", parsed$fixed),
                                                collapse = " + ")))),
    parsed$group, parsed$ordered, parsed$strata, parsed$random$group,
    stats::na.omit(parsed$random$slope)
  ))
  vars <- intersect(vars, colnames(metadata))
  ok <- stats::complete.cases(metadata[, vars, drop = FALSE])
  if (!all(ok)) {
    say(sprintf("%d sample(s) with missing metadata were dropped.", sum(!ok)))
  }
  metadata[ok, , drop = FALSE]
}

# Puts samples in rows of the feature table and keeps only samples present in
# both tables, in the same order. Like maaslin3, the orientation is detected
# from which dimension's names match the metadata row names.
.bm_align_samples <- function(input_data, input_metadata) {
  data <- as.data.frame(input_data, check.names = FALSE)
  metadata <- as.data.frame(input_metadata)
  meta_ids <- rownames(metadata)

  n_row <- length(intersect(rownames(data), meta_ids))
  n_col <- length(intersect(colnames(data), meta_ids))
  if (n_col > n_row) {
    data <- as.data.frame(t(data), check.names = FALSE)
  }
  common <- intersect(rownames(data), meta_ids)
  if (!length(common)) {
    stop("No sample names are shared between `input_data` and `input_metadata`.",
         call. = FALSE)
  }
  dropped <- length(union(rownames(data), meta_ids)) - length(common)
  if (dropped > 0) {
    message(sprintf("%d sample(s) not present in both tables were dropped.", dropped))
  }
  list(data = data[common, , drop = FALSE],
       metadata = metadata[common, , drop = FALSE])
}

# Applies maaslin3-style reference levels: "var,level" strings, given either
# as a vector or separated by ";".
.bm_apply_reference <- function(metadata, reference) {
  if (is.null(reference) || !length(reference)) return(metadata)
  specs <- trimws(unlist(strsplit(reference, ";", fixed = TRUE)))
  specs <- specs[nzchar(specs)]
  for (s in specs) {
    parts <- trimws(strsplit(s, ",", fixed = TRUE)[[1]])
    if (length(parts) != 2) {
      stop(sprintf("Invalid reference '%s': use 'variable,level'.", s), call. = FALSE)
    }
    var <- parts[1]
    lev <- parts[2]
    if (!var %in% colnames(metadata)) {
      stop(sprintf("Reference variable '%s' not found in metadata.", var), call. = FALSE)
    }
    x <- as.factor(metadata[[var]])
    if (!lev %in% levels(x)) {
      stop(sprintf("Level '%s' not found in variable '%s'.", lev, var), call. = FALSE)
    }
    metadata[[var]] <- stats::relevel(x, ref = lev)
  }
  metadata
}

# `verbosity`, in upper case: MaAsLin3's logging levels plus "QUIET".
.bm_check_verbosity <- function(verbosity) {
  levels <- c("FINEST", "DEBUG", "INFO", "WARN", "ERROR", "QUIET")
  v <- if (is.character(verbosity) && length(verbosity) == 1) toupper(verbosity) else NA
  if (is.na(v) || !v %in% levels) {
    stop(sprintf("`verbosity` must be one of %s.",
                 paste0("\"", levels, "\"", collapse = ", ")), call. = FALSE)
  }
  v
}
