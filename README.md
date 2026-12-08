# bayome <img src="man/figures/logo.png" align="right" height="139" alt="bayome logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/jmartinez-minaya/bayome/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jmartinez-minaya/bayome/actions/workflows/R-CMD-check.yaml)
[![test-coverage](https://github.com/jmartinez-minaya/bayome/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/jmartinez-minaya/bayome/actions/workflows/test-coverage.yaml)
[![lint](https://github.com/jmartinez-minaya/bayome/actions/workflows/lint.yaml/badge.svg)](https://github.com/jmartinez-minaya/bayome/actions/workflows/lint.yaml)
[![codecov](https://codecov.io/gh/jmartinez-minaya/bayome/graph/badge.svg)](https://app.codecov.io/gh/jmartinez-minaya/bayome)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**BAY**esian **O**ccurrence–abundance **M**icrobiome **E**stimation

bayome finds associations between microbial features (taxa, genes,
pathways) and sample metadata. For each feature it models the
**occurrence** (presence/absence) and the **abundance** together, links the
abundance effects to the occurrence effects, and **shares information
across features**, so that features with few observations still get stable
estimates and honest intervals. Every model is fitted with the integrated
nested Laplace approximation ([R-INLA](https://www.r-inla.org/)).

The arguments, formulas and output columns follow
[MaAsLin3](https://github.com/biobakery/maaslin3), so an existing MaAsLin3
analysis runs by changing only the function name.

Website and worked example: <https://jmartinez-minaya.github.io/bayome/>

> **Status:** early development (version 0.0.0.9000). The model types and
> the selection rule are evaluated on simulated data, not yet on real data.

## Installation

INLA is not on CRAN. Install it first:

```r
install.packages(
  "INLA",
  repos = c(getOption("repos"),
            INLA = "https://inla.r-inla-download.org/R/stable"),
  dep = TRUE
)
```

Then install bayome from GitHub:

```r
# install.packages("remotes")
remotes::install_github("jmartinez-minaya/bayome")
```

## Quick start

```r
library(bayome)

fit <- bayome(
  input_data     = taxa,      # samples x features (or features x samples)
  input_metadata = meta,      # samples in rows
  output         = "bayome_output",
  formula        = ~ diagnosis + age + (1 | subject),
  exposure       = "diagnosis", # variable of interest; age is an adjustment
  reference      = "diagnosis,nonIBD"
)

fit
head(fit$results)
```

`output` gets `all_results.tsv` and `significant_results.tsv`. Use
`output = NULL` to keep the results in R only.

Plots (ggplot2 objects):

```r
bm_plot_summary(fit)                              # top features of the exposure, all coefficients
bm_plot_effects(fit, "diagnosisCD")               # effects with credible intervals
bm_plot_link(fit, "diagnosisCD")                  # prevalence vs abundance effects
bm_plot_association(fit, "Faecalibacterium_prausnitzii", "diagnosis")  # the data
bm_plot_probability_map(fit, "diagnosisCD")       # P(effect > 0) in prevalence vs abundance
bm_plot_joint_posterior(fit, "diagnosisCD")       # joint posterior of both effects, per feature
bm_plot_lambda(fit)                               # posterior of the link lambda
bm_plot_decomposition(fit, "diagnosisCD")         # abundance effect = mu + lambda u + e
```

`bm_joint_probabilities(fit)` gives, for each feature, the posterior
probabilities of the four sign patterns of its prevalence and abundance
effects (both positive, both negative, or opposite).

The vignette ("Getting started with bayome") runs the whole workflow on a
small simulated study, where the true associations are known. The website
also has an example with the HMP2 inflammatory bowel disease data included
in the package.

## The model

For each feature *j* and sample *i*, with *Y*<sub>ij</sub> the normalised
abundance:

- **Prevalence** (all samples):
  logit P(*Y*<sub>ij</sub> > 0) = **x**<sub>i</sub>' **β**<sub>j</sub><sup>prev</sup> + random effects
- **Abundance** (samples where the feature is present):
  log<sub>2</sub> *Y*<sub>ij</sub> = **x**<sub>i</sub>' **β**<sub>j</sub><sup>abun</sup> + random effects + ε<sub>ij</sub>

All features and both parts are fitted together in **one** INLA model, with
a binomial and a Gaussian likelihood. Pre-processing: normalise (`TSS`,
`CLR` or `NONE`), filter, then transform (`LOG`, `PLOG` or `NONE`).
Continuous covariates are standardised by default.

The model distinguishes the **exposure** (`exposure = "diagnosis"`: the
variable of interest; by default the first variable of the formula) from
the **adjustment covariates** (all the others). For an exposure coefficient
*k* (for example `diagnosisCD`), the effect on feature *j* is split as:

- **Prevalence:** β<sub>jk</sub><sup>P</sup> = μ<sub>k</sub><sup>P</sup> + *u*<sub>jk</sub><sup>P</sup>,
  with *u*<sub>jk</sub><sup>P</sup> ~ N(0, 2.5²): each feature is estimated
  from its own presence data, without pooling.
- **Abundance:** β<sub>jk</sub><sup>A</sup> = μ<sub>k</sub><sup>A</sup> + **λ<sub>k</sub> · *u*<sub>jk</sub><sup>P</sup>** + *e*<sub>jk</sub>.

**λ<sub>k</sub>** is one number per exposure coefficient, estimated from all
features: how much abundance tends to follow prevalence in these data. A
feature with few non-zero samples then borrows its abundance effect from
its prevalence effect, and the abundance data also inform the prevalence
effects.

### Model types

`model_type` sets how much information is shared. Types `"0"` to `"IV"`
are nested, each adding one way of sharing information across features to
the previous one:

| Type | Residual variances | Adjustment effects | Exposure deviations *e* | λ link |
|---|---|---|---|---|
| `"0"` | one per feature | per feature | per feature | – |
| `"I"` | moderated (limma) | per feature | per feature | – |
| `"II"` | moderated | pooled, in each part | per feature | – |
| `"III"` | moderated | pooled, in each part | pooled | – |
| `"IV"` (default) | moderated | pooled, in each part | pooled | ✓ |
| `"V"` | moderated | pooled, in each part | per feature | ✓ |

- Type `"0"` is MaAsLin3's model (one model per feature) fitted the Bayesian
  way.
- Pooled adjustment effects shrink towards their common mean,
  γ<sub>jl</sub> = m<sub>l</sub> + *h*<sub>jl</sub> with
  *h*<sub>jl</sub> ~ N(0, 1/τ<sub>l</sub>), not towards zero. Pooled
  exposure deviations are *e*<sub>jk</sub> ~ N(0, 1/τ<sub>k</sub>).
- In type `"IV"`, features without a prevalence part (present in nearly
  every sample, so there is no link for them) get their own pooled
  precision, *e*<sub>jk</sub> ~ N(0, 1/τ0<sub>k</sub>). With one shared
  τ<sub>k</sub>, the features with the link pull it up and the others are
  all shrunk to the common effect.
- Types `"III"` and `"V"` are meant for ablation studies. In simulations,
  type `"IV"` ranked true associations best; type `"V"` behaved like type
  `"II"`, because λ only transfers information when *e* is pooled.

Which type to use:

| Goal or setting | Type |
|---|---|
| Find which features change, especially with few samples or many zeros | `"IV"` |
| Effect sizes (pooling the exposure shrinks the abundance effects towards their common value) | `"0"` to `"II"` |
| Many adjustment covariates for few non-zero samples per feature | `"II"` |
| Strong confounders with large effects on a few features | `"I"` (pooling the adjustment effects can under-adjust them) |

```r
fit <- bayome(counts, metadata, output = NULL, formula = ~ diagnosis + age,
              exposure = "diagnosis", model_type = "II")
```

Random effects of the formula (for example `(1 | subject)`) get one copy
per part, replicated per feature with a shared variance. Residual variances
are one per feature, estimated with `"vb"` (variational updates; from type
`"I"` on, with a common prior as in limma). The uncertainty of each residual
variance is carried into the abundance effects as a Student t with
`d0 + n_j` degrees of freedom, as in limma's moderated t (`residual_t =
TRUE`, the default): it widens the intervals of features with few non-zero
samples and is negligible for the others. The estimated λ values are
printed during the fit and stored in `fit$lambda`.

Priors are set with `bm_prior()`:

| Component | Default prior |
|---|---|
| Common effects μ, prevalence | Normal(0, 2.5²) on the log-odds scale |
| Common effects μ, abundance | Normal(0, 10²) on the log<sub>2</sub> scale |
| Prevalence deviation per feature *u*<sup>P</sup> | Normal(0, 2.5²), fixed (set with `bm_prior(fixed_sd_prevalence = )`) |
| Unpooled per-feature effects, prevalence (adjustment in types `"0"`–`"I"`) | Normal(0, 2.5²) on the log-odds scale, fixed (set with `bm_prior(adjustment_sd_prevalence = )`) |
| Unpooled per-feature effects, abundance (adjustment in types `"0"`–`"I"`, *e* in `"0"`–`"II"` and `"V"`) | Normal(0, 2.5²) on the log<sub>2</sub> scale, fixed (set with `bm_prior(adjustment_sd_abundance = )`; `adjustment_sd` sets both) |
| Prevalence intercept per feature | Normal(0, 5²) (set with `bm_prior(intercept_sd_prevalence = )`) |
| SDs of pooled effects and of random effects | PC prior, P(σ > 1) = 0.01 (set with `bm_prior(random = )`) |
| Prevalence–abundance link λ | Normal(0, 1) |
| Residual variances | Inv-χ²(d0, s0²), estimated from all features (or fixed with `bm_prior(residual = )`) |
| `strata()` | iid effect with fixed, very small precision |

### Compositional correction

With relative abundances (TSS), when some features truly increase, all the
others appear to decrease. MaAsLin3 therefore compares each abundance
coefficient with its **median across features** instead of with zero
(`median_comparison_abundance = TRUE`, the default).

bayome uses a robust reference of the same kind: for each coefficient, the
**mean of the central 50% of features**, those whose posterior means are
closest to the median (`median_comparison_central_share`). The share
matters when the coefficients are skewed across features: wider shares move
the reference towards the mean and change which features differ from it,
so it is worth checking a few values. The difference

δ<sub>j</sub> = β<sub>j</sub> − mean of β over the central features

is a linear combination of the latent field, so its posterior, including
the uncertainty of the reference and its covariance with feature *j*, is
computed exactly from INLA's Gaussian approximation, without sampling.
Results are reproducible, and very small `lfsr` values keep their
resolution (a draw-based median cannot go below 1 / number of draws).

`lfsr`, `lfsr_joint` and `prob_positive` refer to δ. `coef` keeps the raw
coefficient unless `subtract_median = TRUE`. `null_hypothesis` reports the
reference used.

## Formula notation

Formulas are written in lme4-style notation and translated into INLA
internally. `bm_inla_formula()` shows the result of the translation.

| You write | Meaning | INLA term |
|---|---|---|
| `diagnosis + age` | Fixed effects | unchanged |
| `group(site)` | Categorical variable | fixed factor; each level is tested against the reference |
| `ordered(stage)` | Ordered categorical; each level is compared with the previous one | `f(stage, model = "rw1")` (translated by `bm_inla_formula()`; `bayome()` gives an error: use the variable as a fixed effect) |
| `strata(pair)` | Matched designs (only one allowed) | `f(pair, model = "iid")` with fixed small precision |
| `(1 \| subject)` | Random intercept | `f(subject, model = "iid")` |
| `(age \|\| subject)` | Uncorrelated random intercept and slope | two `iid` terms |
| `(age \| subject)` | Correlated random intercept and slope | not supported: use `(age \|\| subject)` |

The arguments `fixed_effects`, `random_effects`, `group_effects`,
`ordered_effects` and `strata_effects` also work when `formula` is not given.

```r
meta <- data.frame(diagnosis = factor(c("CD", "UC", "nonIBD", "CD")),
                   age = c(20, 35, 50, 41),
                   subject = c("a", "a", "b", "b"))
bm_inla_formula(~ diagnosis + age + (1 | subject), meta)
#> <bm_inla_model>
#> INLA formula:
#>   y ~ 1 + diagnosis + age + f(.bm_re_subject, model = "iid", hyper = .bm_hyper$random)
```

## Output

One row per feature, covariate level and model part:

| Column | Meaning |
|---|---|
| `feature`, `metadata`, `value`, `name` | Feature and coefficient |
| `coef` | Posterior mean |
| `stderr` | Posterior standard deviation |
| `lower_95`, `upper_95` | 95% credible interval |
| `prob_positive` | Posterior probability that the effect is positive |
| `lfsr` | Local false sign rate: probability that the sign of `coef` is wrong |
| `lfsr_joint` | Association in at least one of the two parts: the smaller `lfsr` of the two |
| `null_hypothesis` | Reference the coefficient is compared with: the median across features under median comparison, otherwise 0 |
| `error` | Why a part was not fitted, or a warning about the estimate |
| `model` | `"prevalence"` or `"abundance"` |
| `N`, `N_not_zero` | Number of samples, and of samples where the feature is present |

There are no p-values or q-values.

### Selecting associations

An association is selected when its `lfsr` is at most `max_significance`
(default 0.05): the posterior probability of the sign of the effect,
relative to its reference, is at least 95% (Stephens, 2017). `lfsr_joint`
selects features associated in at least one part; declaring the sign of
the part with the smaller lfsr is wrong with posterior probability
`lfsr_joint`.

The lfsr controls **sign errors**. The mean `lfsr` of the selected
associations is their posterior expected proportion of wrong signs,
whatever the number of features, and in the hierarchical model types
partial pooling across features provides the adjustment for multiplicity
(Gelman, Hill and Yajima, 2012); mashr uses the same rule (Urbut et al.,
2019). It does not control false discoveries of exactly null effects: with
bayome's continuous (normal) priors the posterior puts no mass on "no
effect", and in simulations with exactly null features the proportion of
null features among those selected at lfsr ≤ 0.05 was well above 5%. To
make near-null effects count as errors, set a minimum effect with
`median_comparison_abundance_threshold` and
`median_comparison_prevalence_threshold`.

- Stephens M (2017). False discovery rates: a new deal. *Biostatistics*,
  18(2), 275–294.
- Gelman A, Hill J, Yajima M (2012). Why we (usually) don't have to worry
  about multiple comparisons. *Journal of Research on Educational
  Effectiveness*, 5(2), 189–211.
- Urbut SM, Wang G, Carbonetto P, Stephens M (2019). Flexible statistical
  methods for estimating and testing effects in genomic studies with
  multiple conditions. *Nature Genetics*, 51, 187–195.

### Comparing models

`bm_criteria()` gives DIC, WAIC and LCPO (minus the mean leave-one-out log
predictive density; smaller is better for all three) for each part, plus
INLA's log marginal likelihood, for a fit saved with `save_models = TRUE`;
`bm_compare()` puts several fits side by side. They are computed after the
fit and match INLA's own values.

```r
fit0 <- bayome(counts, meta, formula = ~ diagnosis + age, model_type = "0",
               save_models = TRUE)
fit4 <- bayome(counts, meta, formula = ~ diagnosis + age, save_models = TRUE)
bm_compare("0" = fit0, IV = fit4)
```

They measure how well each model predicts the data, not how well it finds
associations, and treat the residual variances as known.

## Main arguments

Data and model: `input_data`, `input_metadata`, `output`, `formula`,
`fixed_effects`, `random_effects`, `group_effects`, `ordered_effects`,
`strata_effects`, `reference`.

Filtering and pre-processing: `min_abundance`, `min_prevalence`,
`max_prevalence`, `zero_threshold`, `min_variance`, `normalization`,
`transform`, `standardize`.

Other: `max_significance`, `save_models`, `cores`, `verbosity`.

Bayesian settings:

- `model_type`: `"IV"` (default), `"0"`, `"I"`, `"II"`, `"III"` or `"V"`; see
  [Model types](#model-types).
- `exposure`: the variable(s) of interest (default: the first variable of the
  formula); the other covariates are adjustment covariates.
- `prior`: priors, from `bm_prior()`, including `intercept_sd_prevalence`
  (default 5), the prior sd of the prevalence intercepts.
- `min_nonzero_abundance` (default 3) and `min_prevalence_events` (default
  3): non-zero samples needed for the abundance part, and presences and
  absences needed for the prevalence part.
- `residual_t`: Student-t correction for the uncertainty of the residual
  variances (default `TRUE`).
- `int_strategy`: how INLA integrates over the hyperparameters (`"auto"`
  means empirical Bayes, `"eb"`).
- `inla_args`: extra arguments for `INLA::inla()`, for example
  `list(verbose = TRUE)` to see INLA's own output.

Median comparison: `median_comparison_abundance`,
`median_comparison_prevalence`, `median_comparison_abundance_threshold`,
`median_comparison_prevalence_threshold`, `subtract_median` and, specific to
bayome, `median_comparison_central_share`.

Other MaAsLin3 arguments, such as `evaluate_only`, plotting or `augment`, are
accepted but ignored, with a warning.

## Roadmap

- [x] Familiar interface and formula translation to INLA
- [x] Two-part hurdle model in a single INLA fit
- [x] Compositional correction: comparison with a robust reference (mean of
      the central features), exact without sampling
- [x] Information sharing across features, with per-feature residual
      variances estimated by `"vb"`
- [x] Joint prevalence–abundance model with an estimated link λ
- [x] Nested model types, evaluated against MaAsLin3 in simulations
- [x] Selection rule on the local false sign rate (lfsr ≤ 0.05)
- [x] Plots
- [x] Vignette with the HMP2 example data
- [ ] Evaluation on real data
- [ ] Heavier-tailed priors for the pooled effects (less shrinkage of large
      effects)

## Acknowledgements

This R package was developed during Joaquín Martínez-Minaya's Fulbright
fellowship at the [Golden Lab](https://hsph.harvard.edu/research/golden-group/)
(Harvard T.H. Chan School of Public Health, Harvard University).

The interface, the pre-processing steps, the two-part structure, the median
comparison and the output format follow
[MaAsLin3](https://github.com/biobakery/maaslin3) (Nickols, Nearing et al.,
Huttenhower lab), distributed under the MIT license. bayome is an
independent package, not part of MaAsLin3 or bioBakery. If you use bayome,
please also cite MaAsLin3:

> Nickols WA, Kuntz T, Shen J, Maharjan S, Mallick H, Franzosa EA, Thompson
> KN, Nearing JT, Huttenhower C. MaAsLin 3: refining and extending
> generalized multivariable linear models for meta-omic association
> discovery. *Nature Methods* 23, 554–564 (2026). doi:
> [10.1038/s41592-025-02923-9](https://doi.org/10.1038/s41592-025-02923-9)

## Author

Joaquín Martínez-Minaya

## License

MIT. See [LICENSE.md](LICENSE.md).
