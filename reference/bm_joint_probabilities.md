# Joint posterior of the prevalence and abundance effects

bayome fits both parts in one model, so for each feature the posterior
of its prevalence effect and its abundance effect is joint: with the
prevalence-abundance link (model types `"IV"` and `"V"`) the two are
correlated, through the shared prevalence deviation. These functions use
that joint posterior, not only the two marginals.

## Usage

``` r
bm_joint_probabilities(x, name = NULL)

bm_plot_joint_posterior(
  x,
  name,
  features = NULL,
  n_top = 6,
  levels = c(0.5, 0.8, 0.95),
  certain = 0.8
)
```

## Arguments

- x:

  A
  [`bayome()`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
  fit.

- name:

  An exposure coefficient (value of the `name` column, such as
  `"diagnosisCD"`). Default for `bm_joint_probabilities()`: all of them.

- features:

  Features to plot. Default: the `n_top` features with the most probable
  pattern (largest `p_pattern`).

- n_top:

  Number of features plotted when `features` is not given.

- levels:

  Probabilities of the credible ellipses.

- certain:

  Probability below which a feature's most probable pattern is shown as
  uncertain, in grey (default 0.8).

## Value

`bm_joint_probabilities()`: a data frame with `feature`, `name`,
`mean_prevalence`, `mean_abundance`, `sd_prevalence`, `sd_abundance`,
`cor`, the four pattern probabilities, `pattern` and `p_pattern`.
`bm_plot_joint_posterior()`: a `ggplot` object.

## Details

- `bm_joint_probabilities()`: for each feature with both parts, the
  posterior means, standard deviations and correlation of the two
  effects of an exposure coefficient, and the posterior probabilities of
  the four sign patterns: `p_pos_pos` =
  `P(prevalence effect > 0, abundance effect > 0 | data)`, `p_pos_neg`,
  `p_neg_pos` and `p_neg_neg`. `pattern` is the most probable one and
  `p_pattern` its probability.

- `bm_plot_joint_posterior()`: the joint posterior of a few features as
  ellipses (credible regions at `levels`) around the posterior means, on
  the four quadrants of the sign patterns (shaded: green both positive,
  blue both negative, orange opposite directions). Each feature is
  coloured by its most probable pattern and labelled with its
  probability, or shown in grey as uncertain when that probability is
  below `certain`.

The effects are relative to their references, as `prob_positive` in the
results: the abundance effect is compared with the mean of the central
features (and the prevalence effect too with
`median_comparison_prevalence = TRUE`); otherwise with zero. They are
summarised from INLA's Gaussian approximation of the latent field,
without the t correction of the residual variances, so the abundance
marginals can be slightly narrower than in the results table.

## Author

Joaquín Martínez-Minaya

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- bayome(counts, meta, formula = ~ score + age, exposure = "score")
bm_joint_probabilities(fit, "score")
bm_plot_joint_posterior(fit, "score")
} # }
```
