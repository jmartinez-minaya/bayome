# Decomposition of the abundance effects

In bayome the abundance effect of the exposure on feature `j` is
`beta^A_j = mu^A + lambda * u^P_j + e_j`. For a few features, this plot
shows the posterior mean of each term as stacked bars: the common effect
`mu^A` shared by all features (grey), the shared component
`lambda * u^P_j` that comes from the feature's prevalence effect through
the link (green; 0 without the link or for features without a prevalence
part), and the feature's specific component `e_j` (purple). The point is
the total effect, the solid line 0 and the dashed line the reference of
the central features, which the abundance effects are compared with. It
shows where each estimated effect comes from (information shared with
the prevalence part or specific to the feature's abundance); it is a
decomposition of the model, not a causal one.

## Usage

``` r
bm_plot_decomposition(x, name, features = NULL, n_top = 10)
```

## Arguments

- x:

  A
  [`bayome()`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
  fit.

- name:

  An exposure coefficient (value of the `name` column).

- features:

  Features to plot. Default: the `n_top` features with the smallest
  abundance `lfsr`.

- n_top:

  Number of features plotted when `features` is not given.

## Value

A `ggplot` object. The numbers are in `x$decomposition`.

## Author

Joaquín Martínez-Minaya

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- bayome(counts, meta, formula = ~ score + age, exposure = "score")
bm_plot_decomposition(fit, "score")
} # }
```
