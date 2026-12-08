# Posterior of the prevalence-abundance link lambda

For each exposure coefficient, the posterior density of its link
`lambda_k` (solid, shaded), with its prior, `N(0, 1)` (dashed), and the
posterior probability `P(lambda > 0 | data)`. `lambda > 0`: features
whose presence changes with the exposure also change their abundance in
the same direction; `lambda < 0`: in the opposite direction; `lambda`
near 0: the two parts do not share information. Only for model types
with the link (`"IV"` and `"V"`). The posterior is INLA's marginal of
the hyperparameter, stored in the fit (`fit$lambda_posterior`), so
`save_models = TRUE` is not needed.

## Usage

``` r
bm_plot_lambda(x, name = NULL)
```

## Arguments

- x:

  A
  [`bayome()`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
  fit of model type `"IV"` or `"V"`.

- name:

  Exposure coefficients to plot (default: all), one panel each.

## Value

A `ggplot` object.

## Author

Joaquín Martínez-Minaya

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- bayome(counts, meta, formula = ~ score + age, exposure = "score")
bm_plot_lambda(fit)
} # }
```
