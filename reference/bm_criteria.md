# Model comparison criteria

`bm_criteria()` computes predictive criteria of a
[`bayome()`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
fit, for each model part; `bm_compare()` puts several fits side by side,
for example the model types fitted to the same data.

## Usage

``` r
bm_criteria(fit, by = c("part", "feature"))

bm_compare(...)
```

## Arguments

- fit:

  A
  [`bayome()`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
  fit made with `save_models = TRUE`.

- by:

  `"part"` (default): one row per model part, plus `"total"`;
  `"feature"`: one row per feature and part.

- ...:

  Fits to compare, preferably named (for example
  `bm_compare("0" = fit0, IV = fit4)`); unnamed fits are named by their
  model type.

## Value

`bm_criteria()`: a data frame with `part` (and `feature`), `n` (the
number of observations), `DIC`, `pD`, `WAIC`, `pWAIC`, `LCPO`,
`cpo_failures` and, for `by = "part"`, `mlik` (on the `"total"` row).
`bm_compare()`: one row per fit and part (and `"total"`), with `model`,
the number of `features`, the criteria and the differences from the best
model of each part (`dDIC`, `dWAIC`, `dLCPO`; 0 for the best). Model
types can differ in which features enter a part (type `"0"` needs more
non-zero samples for the abundance part), so each part is compared on
the features that all fits have; `mlik` is then `NA`, because it covers
each fit's own data.

## Details

The criteria are computed after the fit, from the posterior of the
linear predictor of every observation, `eta_i ~ N(m_i, s_i^2)` (INLA's
Gaussian approximation), so they cost nothing while fitting. Abundance
observations are Gaussian with the residual variance of the final `"vb"`
update, and the expectations have closed forms; prevalence observations
are Bernoulli, integrated with 30-point Gauss-Hermite quadrature.

- **DIC** `= Dbar + pD`, with `Dbar = -2 sum E[log p(y_i | eta_i)]` and
  `pD = Dbar + 2 sum log p(y_i | m_i)`. Smaller is better.

- **WAIC** `= -2 (lppd - pWAIC)`, with
  `lppd = sum log E[p(y_i | eta_i)]` and
  `pWAIC = sum Var[log p(y_i | eta_i)]`. Smaller is better.

- **LCPO** `= -mean(log CPO_i)`, the mean leave-one-out log predictive
  density with the sign changed, where
  `CPO_i = p(y_i | y_-i) = 1 / E[1 / p(y_i | eta_i)]`. Smaller is
  better. Being a mean per observation, it can also be compared between
  parts. A Gaussian `CPO_i` does not exist when the posterior of `eta_i`
  is wider than the residual sd (`s_i^2 >= sigma_j^2`); those
  observations are left out and counted in `cpo_failures`.

- **mlik**: INLA's log marginal likelihood of the whole model (both
  parts together). Larger is better; it depends on the priors.

Criteria are only comparable between fits of the same data (same
features, samples and filtering), and per part. They measure how well a
model predicts the data, which is not the same as how well it finds
associations: use them together with the checks of the model types. The
residual variances are fixed at their `"vb"` estimates, so their
uncertainty is not penalised; this favours model type `"0"`, whose
variances are not moderated.

## Author

Joaquín Martínez-Minaya

## Examples

``` r
if (FALSE) { # \dontrun{
fit0 <- bayome(counts, meta, formula = ~ group + age, model_type = "0",
               save_models = TRUE)
fit4 <- bayome(counts, meta, formula = ~ group + age, save_models = TRUE)
bm_criteria(fit4)
bm_compare("0" = fit0, IV = fit4)
} # }
```
