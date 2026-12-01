# Changelog

## bayome (development version)

### Models

- All features and both parts (prevalence and abundance) are fitted in
  one INLA model. `model_type` chooses how much information is shared:
  types `"0"` to `"IV"` are nested (`"0"` is MaAsLin3’s model fitted the
  Bayesian way; `"IV"`, the default, adds moderated residual variances,
  pooled adjustment effects, pooled exposure effects and the
  prevalence-abundance link `lambda`). Types `"III"` and `"V"` are kept
  for ablation studies.
- Residual variances are estimated by variational updates (`"vb"`), with
  a Student-t correction for their uncertainty (`residual_t = TRUE`).
- Abundance effects are compared with their median over features
  (compositional correction), on joint posterior draws.
- Associations are selected by Benjamini-Hochberg on `2 * lfsr`,
  separately for each coefficient and model part.

### Interface

- Arguments, formulas and output columns follow MaAsLin3.
- Plots:
  [`bm_plot_summary()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md),
  [`bm_plot_effects()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md),
  [`bm_plot_link()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md)
  and
  [`bm_plot_association()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md).
- Vignette with the HMP2 example data.

### Removed

- `shrinkage = "hierarchical"` and `"none"`, with `link`,
  `hierarchical_reference` and `hierarchical_variance`; `joint_link`;
  `selection = "rope"` and `"lfsr"`, with `rope_delta` and
  `bm_qvalue()`; `evaluate_only`. They are superseded by `model_type`.
