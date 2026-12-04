#' Priors for bayome models
#'
#' Collects the priors used by bayome. Precisions of random effects and of
#' `ordered()` random walks get penalised-complexity (PC) priors, set so that
#' `P(sd > u) = alpha`. Fixed effects get Gaussian priors with mean 0.
#'
#' @param random PC prior for the standard deviations of the formula's
#'   random effects and of the effects pooled across features (exposure
#'   deviations in model types `"III"` and `"IV"`, adjustment effects in
#'   types `"II"` to `"V"`), as `c(u, alpha)`.
#' @param ordered PC prior for the standard deviation of the `rw1` effect
#'   that [bm_inla_formula()] uses for `ordered()` variables, as
#'   `c(u, alpha)`.
#' @param strata_log_prec Fixed log-precision for `strata()` effects and for
#'   the abundance intercept of each feature. A very small precision (large
#'   variance) makes each stratum, or each feature, its own free intercept,
#'   which mimics conditioning on the strata. The abundance intercepts must
#'   stay free: on the log2 scale of relative abundances they lie far from 0
#'   (often between -15 and -3).
#' @param intercept_sd_prevalence Prior standard deviation, on the log-odds
#'   scale, of the prevalence intercept of each feature, `N(0,
#'   intercept_sd_prevalence^2)`. The default, 5, is weakly informative, in
#'   the spirit of Gelman et al. (2008): it covers prevalences from about
#'   0.00005 to 0.99995 within two sds and barely affects features with both
#'   presences and absences. It keeps the intercept finite when a feature
#'   with almost no absences (or presences) is quasi-separated, for example
#'   when its few zeros fall in a sample with an extreme covariate value
#'   (such as a failed library with very low sequencing depth): with a flat
#'   intercept prior the posterior is then far from Gaussian and INLA's
#'   approximation fails. With standardised covariates the intercept is the
#'   log-odds of presence at the mean of the covariates; with
#'   `standardize = FALSE` it is the log-odds at covariates equal to 0,
#'   which can be far from 0, so a larger value may be needed. `Inf` gives
#'   the free intercept of earlier versions (`strata_log_prec`).
#' @param fixed_sd_prevalence Prior standard deviation, on the log-odds
#'   scale, of the common effects in the prevalence part and of each
#'   feature's prevalence deviation from them (`u^P`, never pooled). The
#'   default, 2.5, is weakly informative for standardised covariates and
#'   keeps estimates finite under complete separation (for example a feature
#'   present in every case).
#' @param fixed_sd_abundance Prior standard deviation of the common effects
#'   (log2 abundance scale) in the abundance part.
#' @param adjustment_sd Prior standard deviation of the per-feature effects
#'   that are not pooled, in both parts: a shortcut that sets
#'   `adjustment_sd_prevalence` and `adjustment_sd_abundance` together. The
#'   default, 2.5, is weakly informative for standardised covariates.
#' @param adjustment_sd_prevalence Prior standard deviation, on the log-odds
#'   scale, of the per-feature adjustment effects of the prevalence part in
#'   model types `"0"` and `"I"` (not pooled). Default: `adjustment_sd`. Keep
#'   it moderate (about 2.5, as Gelman et al. 2008): with a flat prior, a
#'   feature with almost no absences can be quasi-separated by an adjustment
#'   covariate with an extreme value in one sample.
#' @param adjustment_sd_abundance Prior standard deviation, on the log2
#'   scale, of the per-feature effects of the abundance part that are not
#'   pooled: adjustment effects in model types `"0"` and `"I"`, and
#'   deviations of the exposure effect (`e_jk`) in types `"0"`, `"I"`,
#'   `"II"` and `"V"`. Default: `adjustment_sd`. A larger value (for example
#'   10) removes the shrinkage of large effects in features with few
#'   non-zero samples, without loosening the prevalence part.
#' @param residual Prior of the residual variances of the abundance part,
#'   one per feature, `sigma2_j ~ scaled-Inv-chi2(d0, s0^2)`, used by the
#'   `"vb"` updates of model types `"I"` to `"V"` (type `"0"` gives each
#'   feature its own variance):
#'   * `NULL` (default): `d0` and `s0^2` are estimated from all features by
#'     the method of moments, as in limma (empirical Bayes). The variances
#'     are shrunk towards a common value as much as the features resemble
#'     each other.
#'   * `c(d0, s0_2)`: fixed prior with `d0` degrees of freedom and scale
#'     `s0_2`, on the scale of the transformed abundance (log2 by default:
#'     `s0_2 = 1` is a residual sd of one two-fold change). `d0` is the
#'     weight of the prior in observations: small values (1 to 3) leave each
#'     feature with almost its own variance; large values pull every
#'     variance towards `s0_2`.
#'
#' @return An object of class `bm_prior`: a list with `hyper` (the `hyper`
#'   lists passed to INLA's `f()`), `fixed` (prior precisions of the common
#'   effects of the `prevalence` and `abundance` parts and of the unpooled
#'   per-feature effects of each part, `adjustment_prevalence` and
#'   `adjustment_abundance`) and `residual` (`NULL` or `c(d0 = , s0_2 = )`).
#' @examples
#' bm_prior(random = c(0.5, 0.01))
#' bm_prior(residual = c(3, 1))
#' @author Joaquín Martínez-Minaya
#' @export
bm_prior <- function(random = c(1, 0.01), ordered = c(1, 0.01),
                     strata_log_prec = -10, intercept_sd_prevalence = 5,
                     fixed_sd_prevalence = 2.5, fixed_sd_abundance = 10,
                     adjustment_sd = 2.5,
                     adjustment_sd_prevalence = adjustment_sd,
                     adjustment_sd_abundance = adjustment_sd,
                     residual = NULL) {
  check_pc <- function(p, name) {
    if (!is.numeric(p) || length(p) != 2 || p[1] <= 0 || p[2] <= 0 || p[2] >= 1) {
      stop(sprintf("`%s` must be c(u, alpha) with u > 0 and 0 < alpha < 1.", name),
           call. = FALSE)
    }
  }
  check_pc(random, "random")
  check_pc(ordered, "ordered")
  sds <- list(fixed_sd_prevalence = fixed_sd_prevalence,
              fixed_sd_abundance = fixed_sd_abundance, adjustment_sd = adjustment_sd,
              adjustment_sd_prevalence = adjustment_sd_prevalence,
              adjustment_sd_abundance = adjustment_sd_abundance)
  # (the adjustment sds are precisions of INLA iid terms, so they must be
  # finite; the common effects accept Inf, a flat prior)
  bad <- !vapply(names(sds), function(nm) {
    s <- sds[[nm]]
    is.numeric(s) && length(s) == 1 && !is.na(s) && s > 0 &&
      (is.finite(s) || startsWith(nm, "fixed_"))
  }, logical(1))
  if (any(bad)) {
    stop(sprintf("Fixed-effect prior standard deviations must be positive numbers: %s.",
                 paste0("`", names(sds)[bad], "`", collapse = ", ")), call. = FALSE)
  }
  if (!is.numeric(intercept_sd_prevalence) || length(intercept_sd_prevalence) != 1 ||
      is.na(intercept_sd_prevalence) || intercept_sd_prevalence <= 0) {
    stop("`intercept_sd_prevalence` must be a positive number (Inf for a free intercept).",
         call. = FALSE)
  }
  intercept_log_prec <- if (is.finite(intercept_sd_prevalence)) {
    -2 * log(intercept_sd_prevalence)
  } else {
    strata_log_prec
  }
  if (!is.null(residual)) {
    if (!is.numeric(residual) || length(residual) != 2 ||
        any(!is.finite(residual)) || any(residual <= 0)) {
      stop("`residual` must be NULL or c(d0, s0_2) with d0 > 0 and s0_2 > 0.",
           call. = FALSE)
    }
    residual <- c(d0 = residual[[1]], s0_2 = residual[[2]])
  }

  structure(
    list(
      hyper = list(
        random = list(prec = list(prior = "pc.prec", param = random)),
        ordered = list(prec = list(prior = "pc.prec", param = ordered)),
        strata = list(prec = list(initial = strata_log_prec, fixed = TRUE)),
        intercept_prevalence = list(prec = list(initial = intercept_log_prec,
                                                fixed = TRUE))
      ),
      fixed = list(prevalence = 1 / fixed_sd_prevalence^2,
                   abundance = 1 / fixed_sd_abundance^2,
                   adjustment_prevalence = 1 / adjustment_sd_prevalence^2,
                   adjustment_abundance = 1 / adjustment_sd_abundance^2),
      residual = residual
    ),
    class = "bm_prior"
  )
}
