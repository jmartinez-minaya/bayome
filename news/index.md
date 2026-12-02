# Changelog

## bayome 0.0.0.9000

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

- Abundance effects are compared with a robust reference, the mean of
  the central 20% of features (compositional correction, as MaAsLin3’s
  median comparison). It is computed exactly from INLA’s Gaussian
  approximation, without sampling, so results are reproducible and small
  `lfsr` values keep their resolution. This replaces the median over
  posterior draws and the `n_draws` argument.

- Associations are selected by Benjamini-Hochberg on `2 * lfsr`,
  separately for each coefficient and model part.

- In model types `"I"` to `"V"`, features with few non-zero samples keep
  their abundance part (`min_nonzero_abundance`, default 3): their
  effects borrow from the priors, the pooled effects and, with the link,
  their prevalence effect. Model type `"0"` still needs `p + 3` non-zero
  samples.

### Model comparison

- [`bm_criteria()`](https://jmartinez-minaya.github.io/bayome/reference/bm_criteria.md)
  computes DIC, WAIC and LCPO (leave-one-out, from the CPO) for each
  model part, and INLA’s log marginal likelihood, from a fit saved with
  `save_models = TRUE`. They are computed after the fit from the
  posterior of the linear predictor, so they add no fitting time, and
  match INLA’s own values.
- [`bm_compare()`](https://jmartinez-minaya.github.io/bayome/reference/bm_criteria.md)
  puts several fits (for example the model types) side by side, on the
  features that all of them have in each part.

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
