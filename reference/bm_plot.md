# Plot bayome results

Plots built with ggplot2 from a
[`bayome()`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
fit or from its results table (for example read back from
`all_results.tsv`). The layout and colours follow the MaAsLin3 plots, so
that results of both look familiar; the intervals are 95% posterior
credible intervals.

## Usage

``` r
bm_plot_summary(
  x,
  n_top = 30,
  coef_names = NULL,
  heatmap_names = NULL,
  threshold = NULL
)

bm_plot_effects(x, name, n_top = 25, threshold = NULL)

bm_plot_link(x, name, threshold = NULL)

bm_plot_probability_map(x, name, prob = 0.8, n_labels = 0)

bm_plot_association(x, feature, variable, data = x$data, metadata = x$metadata)
```

## Arguments

- x:

  A `bayome` object, or a data frame with the bayome results columns.

- n_top:

  Number of features to show.

- coef_names:

  Coefficients (values of the `name` column, such as `"diagnosisCD"`)
  for the coefficient plot. Default: the coefficients of the `exposure`
  for a fit; for a results table, the two with the smallest mean log
  lfsr over all features. The top features are ranked on these
  coefficients.

- heatmap_names:

  Coefficients for the heatmap. Default: all the other coefficients.

- threshold:

  lfsr threshold for selected associations. Default: `max_significance`
  of the fit, or 0.05 for a results table.

- name:

  One coefficient (value of the `name` column).

- prob:

  Probability that defines the corners and the patterns of
  `bm_plot_probability_map()` (default 0.8): a feature is "both
  positive" when both probabilities are at least `prob`, "both negative"
  when both are at most `1 - prob`.

- n_labels:

  Number of features labelled in `bm_plot_probability_map()` (default
  0): those most certain of their direction in both parts.

- feature:

  Feature to plot.

- variable:

  Metadata variable to plot (a column of `metadata`).

- data:

  Abundance table used by the model: samples in rows, features in
  columns, absences as `NA`. Default: `x$data`, the processed table of
  the fit (log2 scale with the default `transform = "LOG"`).

- metadata:

  Sample metadata, rows matching `data`. Default: `x$metadata`
  (continuous variables are standardised there when
  `standardize = TRUE`).

## Value

A `ggplot` object; `bm_plot_summary()` and `bm_plot_association()`
return two plots combined with patchwork.

## Details

- `bm_plot_summary()`: summary of the top features. Left, a coefficient
  plot for the main coefficients (`coef_names`), with one panel per
  coefficient and model part (prevalence on the log-odds scale,
  abundance on the log2 scale): one point per feature (circles:
  prevalence; triangles: abundance), filled when the association is
  selected, with its 95% credible interval and the reference it is
  compared with (dashed: prevalence; solid: abundance). Right, a heatmap
  of the other coefficients (`heatmap_names`), marked `*` when
  `lfsr <= threshold` and `**` when `lfsr <= threshold / 10`.

- `bm_plot_effects()`: coefficient plot of one coefficient, prevalence
  and abundance in separate panels.

- `bm_plot_link()`: prevalence effect against abundance effect of one
  coefficient, one point per feature, with the estimated link `lambda`
  in the subtitle when available.

- `bm_plot_probability_map()`: for one coefficient, the posterior
  probability that each feature's effect is positive (above its
  reference, `prob_positive`) in the prevalence part (x) and in the
  abundance part (y), one point per feature with both parts. Features
  whose two directions both have probability at least `prob` fall in a
  shaded corner and are coloured by their pattern: both positive
  (green), both negative (blue) or opposite directions (orange); the
  others are uncertain (grey). Dashed lines at 0.05, 0.5 and 0.95.
  Unlike p-values, these are probabilities of the effects given the
  data. With the prevalence-abundance link (model types `"IV"` and
  `"V"`) the two parts inform each other, so concordant features are
  expected to gather in the concordant corners; check the pattern on a
  model without the link (types `"0"` to `"III"`).

- `bm_plot_association()`: the data behind one feature and one metadata
  variable. Prevalence: share of samples where the feature is present in
  each level (or, for a continuous variable, the variable in samples
  where the feature is present or absent). Abundance: the feature's
  abundance where present, by level or against the variable.

Features are ranked by `lfsr_joint` when available, otherwise by their
smallest `lfsr`. `bm_plot_summary()` ranks them on the coefficients of
its coefficient plot only (`coef_names`), so that it shows the same
features as `bm_plot_effects()` for the same coefficient and `n_top`;
the heatmap shows the other coefficients of those features. Rows with an
`error` are left out.

## Author

Joaquín Martínez-Minaya

## Examples

``` r
res <- data.frame(
  feature = rep(c("taxon_a", "taxon_b", "taxon_c"), each = 4),
  name = rep(c("diagnosisCD", "age"), each = 2, times = 3),
  model = rep(c("prevalence", "abundance"), 6),
  coef = c(1.2, -0.8, 0.1, 0.2, 0.1, 0.05, -0.3, 0.1, -2, -1.5, 0.4, 0.6),
  lfsr = c(0.01, 0.04, 0.5, 0.3, 0.45, 0.4, 0.35, 0.25, 0.001,
           0.002, 0.2, 0.03),
  error = NA_character_)
res$lower_95 <- res$coef - 0.7
res$upper_95 <- res$coef + 0.7
bm_plot_summary(res)

bm_plot_effects(res, "diagnosisCD")

bm_plot_link(res, "diagnosisCD")

res$prob_positive <- stats::pnorm(res$coef / 0.35)
bm_plot_probability_map(res, "diagnosisCD")
```
