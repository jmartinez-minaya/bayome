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

- In type `"IV"`, the exposure deviations `e_jk` of features without a
  prevalence part (present in nearly every sample) get their own pooled
  precision `tau0_k` (INLA term `eA0_<coefficient>`). With one shared
  `tau_k`, the features with the link pulled it up, because `lambda u^P`
  explains most of their variation, and the features without one were
  all shrunk to the common effect `mu^A`: their effects relative to the
  reference became one number with a tiny standard error, repeated
  across hundreds of features (for example most of the type IV abundance
  hits in the micronutrient function data).

- Residual variances are estimated by variational updates (`"vb"`), with
  a Student-t correction for their uncertainty (`residual_t = TRUE`).

- Abundance effects are compared with a robust reference, the mean of
  the central features (compositional correction, as MaAsLin3’s median
  comparison). It is computed exactly from INLA’s Gaussian
  approximation, without sampling, so results are reproducible and small
  `lfsr` values keep their resolution. This replaces the median over
  posterior draws and the `n_draws` argument.

- The share of central features in the reference is an argument,
  `median_comparison_central_share`, with default 0.5 (it was fixed at
  0.2). With 20% the reference was noisier, and its uncertainty widened
  the intervals of precise features. The number of associations can
  depend strongly on the share when the coefficients are skewed across
  features, so it is worth checking a few values.

- Associations are selected by their local false sign rate:
  `lfsr <= max_significance`, with default 0.05 (Stephens, 2017), and
  `lfsr_joint` (the smaller lfsr of the two parts) for “associated in at
  least one part”. This replaces Benjamini-Hochberg on `2 * lfsr`: the
  columns `qval_individual` and `qval_joint` are gone, results are
  sorted by `lfsr`, and the printed summary, `significant_results.tsv`
  and the plots (filled points, heatmap stars, ranking of the top
  features) use the lfsr. The lfsr controls sign errors, not false
  discoveries of exactly null effects; see “Selection” in
  [`?bayome`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md).

- In model types `"I"` to `"V"`, features with few non-zero samples keep
  their abundance part (`min_nonzero_abundance`, default 3): their
  effects borrow from the priors, the pooled effects and, with the link,
  their prevalence effect. Model type `"0"` still needs `p + 3` non-zero
  samples.

- The prevalence intercept of each feature gets its own weakly
  informative prior, `N(0, 5^2)`
  (`bm_prior(intercept_sd_prevalence = )`), instead of the almost flat
  prior of `strata()` effects (`strata_log_prec`, still used for the
  abundance intercepts). A feature with almost no absences whose few
  zeros fall in a sample with an extreme covariate value (such as a
  failed library with very low depth) is quasi-separated: with a flat
  intercept its posterior was far from Gaussian and INLA’s fit failed.
  `intercept_sd_prevalence = Inf` restores the free intercept.

- The prior sd of the unpooled per-feature effects is set per part:
  `bm_prior(adjustment_sd_prevalence = , adjustment_sd_abundance = )`
  (log-odds and log2 scales). `adjustment_sd` still sets both. Raising
  it to remove the shrinkage of abundance effects (for example to 10) no
  longer flattens the prior of the adjustment effects in the logistic
  part, which let features with almost no absences become
  quasi-separated again.

- The prevalence part needs at least `min_prevalence_events` (default 3)
  presences and as many absences. Features with fewer keep their
  abundance part, without the link, and get an `error` in the prevalence
  rows. Before, one presence and one absence were enough;
  `min_prevalence_events = 1` restores that.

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
- `inla_args` passes extra arguments to every
  [`INLA::inla()`](https://rdrr.io/pkg/INLA/man/inla.html) call, for
  example `list(verbose = TRUE)` for INLA’s own output, or INLA’s
  approximation strategy in `control.inla`. Arguments that define the
  model, the priors, the threads or the integration strategy stay with
  bayome and give an error, as do names that
  [`INLA::inla()`](https://rdrr.io/pkg/INLA/man/inla.html) does not
  know.
- `verbosity` levels now differ: `"FINEST"` and `"DEBUG"` print every
  step, `"INFO"` only the main ones (without each `"vb"` iteration), and
  `"WARN"`, `"ERROR"` or `"quiet"` nothing. Case is ignored, and other
  values give an error instead of silently turning the messages off.
- Plots:
  [`bm_plot_summary()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md),
  [`bm_plot_effects()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md),
  [`bm_plot_link()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md),
  [`bm_plot_probability_map()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md)
  and
  [`bm_plot_association()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md).
  [`bm_plot_summary()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md)
  ranks the top features on the coefficients of its coefficient plot
  (`coef_names`) only, so that it shows the same features as
  [`bm_plot_effects()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md);
  the heatmap shows the other coefficients of those features. Before,
  covariates with many strong associations (such as sequencing depth)
  could fill the top with features unrelated to the exposure.
  [`bm_plot_probability_map()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot.md)
  places each feature by the posterior probability that its effect is
  positive in prevalence and in abundance, and colours it by pattern
  (both positive, both negative, opposite directions, uncertain).
- The fit keeps the joint posterior of the prevalence and abundance
  effects of the exposure (`fit$joint_posterior`).
  [`bm_joint_probabilities()`](https://jmartinez-minaya.github.io/bayome/reference/bm_joint_probabilities.md)
  gives, for each feature, the probabilities of the four sign patterns
  (for example P(prevalence effect \> 0, abundance effect \> 0 \|
  data)), and
  [`bm_plot_joint_posterior()`](https://jmartinez-minaya.github.io/bayome/reference/bm_joint_probabilities.md)
  draws the joint posterior as credible ellipses on the four shaded sign
  quadrants, labelling each feature with the probability of its most
  probable pattern (grey when it is below `certain`). With the link, the
  two effects are correlated.
- [`bm_plot_lambda()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot_lambda.md)
  draws the posterior of each link `lambda` against its prior, with
  P(lambda \> 0 \| data) (`fit$lambda_posterior`).
- [`bm_plot_decomposition()`](https://jmartinez-minaya.github.io/bayome/reference/bm_plot_decomposition.md)
  splits the abundance effect of the exposure of each feature into the
  common effect, the part shared with its prevalence effect
  (`lambda * u^P`) and its specific part (`fit$decomposition`).
- Vignette with the HMP2 example data.
- The Get started vignette is a step-by-step tutorial on a small
  simulated study (50 samples, 150 taxa, a continuous exposure and four
  adjustment covariates): model types 0, I, II and IV, their comparison
  with DIC, WAIC and LCPO and against the truth, and the questions and
  plots of type IV.

### Removed

- `shrinkage = "hierarchical"` and `"none"`, with `link`,
  `hierarchical_reference` and `hierarchical_variance`; `joint_link`;
  `selection = "rope"` and `"lfsr"`, with `rope_delta` and
  `bm_qvalue()`; `evaluate_only`. They are superseded by `model_type`.
