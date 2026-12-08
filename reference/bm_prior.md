# Priors for bayome models

Collects the priors used by bayome. Precisions of random effects and of
[`ordered()`](https://rdrr.io/r/base/factor.html) random walks get
penalised-complexity (PC) priors, set so that `P(sd > u) = alpha`. Fixed
effects get Gaussian priors with mean 0.

## Usage

``` r
bm_prior(
  random = c(1, 0.01),
  ordered = c(1, 0.01),
  strata_log_prec = -10,
  intercept_sd_prevalence = 5,
  fixed_sd_prevalence = 2.5,
  fixed_sd_abundance = 10,
  adjustment_sd = 2.5,
  adjustment_sd_prevalence = adjustment_sd,
  adjustment_sd_abundance = adjustment_sd,
  residual = NULL
)
```

## Arguments

- random:

  PC prior for the standard deviations of the formula's random effects
  and of the effects pooled across features (exposure deviations in
  model types `"III"` and `"IV"`, adjustment effects in types `"II"` to
  `"V"`), as `c(u, alpha)`.

- ordered:

  PC prior for the standard deviation of the `rw1` effect that
  [`bm_inla_formula()`](https://jmartinez-minaya.github.io/bayome/reference/bm_inla_formula.md)
  uses for [`ordered()`](https://rdrr.io/r/base/factor.html) variables,
  as `c(u, alpha)`.

- strata_log_prec:

  Fixed log-precision for `strata()` effects and for the abundance
  intercept of each feature. A very small precision (large variance)
  makes each stratum, or each feature, its own free intercept, which
  mimics conditioning on the strata. The abundance intercepts must stay
  free: on the log2 scale of relative abundances they lie far from 0
  (often between -15 and -3).

- intercept_sd_prevalence:

  Prior standard deviation, on the log-odds scale, of the prevalence
  intercept of each feature, `N(0, intercept_sd_prevalence^2)`. The
  default, 5, is weakly informative, in the spirit of Gelman et al.
  (2008): it covers prevalences from about 0.00005 to 0.99995 within two
  sds and barely affects features with both presences and absences. It
  keeps the intercept finite when a feature with almost no absences (or
  presences) is quasi-separated, for example when its few zeros fall in
  a sample with an extreme covariate value (such as a failed library
  with very low sequencing depth): with a flat intercept prior the
  posterior is then far from Gaussian and INLA's approximation fails.
  With standardised covariates the intercept is the log-odds of presence
  at the mean of the covariates; with `standardize = FALSE` it is the
  log-odds at covariates equal to 0, which can be far from 0, so a
  larger value may be needed. `Inf` gives the free intercept of earlier
  versions (`strata_log_prec`).

- fixed_sd_prevalence:

  Prior standard deviation, on the log-odds scale, of the common effects
  in the prevalence part and of each feature's prevalence deviation from
  them (`u^P`, never pooled). The default, 2.5, is weakly informative
  for standardised covariates and keeps estimates finite under complete
  separation (for example a feature present in every case).

- fixed_sd_abundance:

  Prior standard deviation of the common effects (log2 abundance scale)
  in the abundance part.

- adjustment_sd:

  Prior standard deviation of the per-feature effects that are not
  pooled, in both parts: a shortcut that sets `adjustment_sd_prevalence`
  and `adjustment_sd_abundance` together. The default, 2.5, is weakly
  informative for standardised covariates.

- adjustment_sd_prevalence:

  Prior standard deviation, on the log-odds scale, of the per-feature
  adjustment effects of the prevalence part in model types `"0"` and
  `"I"` (not pooled). Default: `adjustment_sd`. Keep it moderate (about
  2.5, as Gelman et al. 2008): with a flat prior, a feature with almost
  no absences can be quasi-separated by an adjustment covariate with an
  extreme value in one sample.

- adjustment_sd_abundance:

  Prior standard deviation, on the log2 scale, of the per-feature
  effects of the abundance part that are not pooled: adjustment effects
  in model types `"0"` and `"I"`, and deviations of the exposure effect
  (`e_jk`) in types `"0"`, `"I"`, `"II"` and `"V"`. Default:
  `adjustment_sd`. A larger value (for example 10) removes the shrinkage
  of large effects in features with few non-zero samples, without
  loosening the prevalence part.

- residual:

  Prior of the residual variances of the abundance part, one per
  feature, `sigma2_j ~ scaled-Inv-chi2(d0, s0^2)`, used by the `"vb"`
  updates of model types `"I"` to `"V"` (type `"0"` gives each feature
  its own variance):

  - `NULL` (default): `d0` and `s0^2` are estimated from all features by
    the method of moments, as in limma (empirical Bayes). The variances
    are shrunk towards a common value as much as the features resemble
    each other.

  - `c(d0, s0_2)`: fixed prior with `d0` degrees of freedom and scale
    `s0_2`, on the scale of the transformed abundance (log2 by default:
    `s0_2 = 1` is a residual sd of one two-fold change). `d0` is the
    weight of the prior in observations: small values (1 to 3) leave
    each feature with almost its own variance; large values pull every
    variance towards `s0_2`.

## Value

An object of class `bm_prior`: a list with `hyper` (the `hyper` lists
passed to INLA's `f()`), `fixed` (prior precisions of the common effects
of the `prevalence` and `abundance` parts and of the unpooled
per-feature effects of each part, `adjustment_prevalence` and
`adjustment_abundance`) and `residual` (`NULL` or `c(d0 = , s0_2 = )`).

## Author

Joaquín Martínez-Minaya

## Examples

``` r
bm_prior(random = c(0.5, 0.01))
#> $hyper
#> $hyper$random
#> $hyper$random$prec
#> $hyper$random$prec$prior
#> [1] "pc.prec"
#> 
#> $hyper$random$prec$param
#> [1] 0.50 0.01
#> 
#> 
#> 
#> $hyper$ordered
#> $hyper$ordered$prec
#> $hyper$ordered$prec$prior
#> [1] "pc.prec"
#> 
#> $hyper$ordered$prec$param
#> [1] 1.00 0.01
#> 
#> 
#> 
#> $hyper$strata
#> $hyper$strata$prec
#> $hyper$strata$prec$initial
#> [1] -10
#> 
#> $hyper$strata$prec$fixed
#> [1] TRUE
#> 
#> 
#> 
#> $hyper$intercept_prevalence
#> $hyper$intercept_prevalence$prec
#> $hyper$intercept_prevalence$prec$initial
#> [1] -3.218876
#> 
#> $hyper$intercept_prevalence$prec$fixed
#> [1] TRUE
#> 
#> 
#> 
#> 
#> $fixed
#> $fixed$prevalence
#> [1] 0.16
#> 
#> $fixed$abundance
#> [1] 0.01
#> 
#> $fixed$adjustment_prevalence
#> [1] 0.16
#> 
#> $fixed$adjustment_abundance
#> [1] 0.16
#> 
#> 
#> $residual
#> NULL
#> 
#> attr(,"class")
#> [1] "bm_prior"
bm_prior(residual = c(3, 1))
#> $hyper
#> $hyper$random
#> $hyper$random$prec
#> $hyper$random$prec$prior
#> [1] "pc.prec"
#> 
#> $hyper$random$prec$param
#> [1] 1.00 0.01
#> 
#> 
#> 
#> $hyper$ordered
#> $hyper$ordered$prec
#> $hyper$ordered$prec$prior
#> [1] "pc.prec"
#> 
#> $hyper$ordered$prec$param
#> [1] 1.00 0.01
#> 
#> 
#> 
#> $hyper$strata
#> $hyper$strata$prec
#> $hyper$strata$prec$initial
#> [1] -10
#> 
#> $hyper$strata$prec$fixed
#> [1] TRUE
#> 
#> 
#> 
#> $hyper$intercept_prevalence
#> $hyper$intercept_prevalence$prec
#> $hyper$intercept_prevalence$prec$initial
#> [1] -3.218876
#> 
#> $hyper$intercept_prevalence$prec$fixed
#> [1] TRUE
#> 
#> 
#> 
#> 
#> $fixed
#> $fixed$prevalence
#> [1] 0.16
#> 
#> $fixed$abundance
#> [1] 0.01
#> 
#> $fixed$adjustment_prevalence
#> [1] 0.16
#> 
#> $fixed$adjustment_abundance
#> [1] 0.16
#> 
#> 
#> $residual
#>   d0 s0_2 
#>    3    1 
#> 
#> attr(,"class")
#> [1] "bm_prior"
```
