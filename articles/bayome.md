# Getting started with bayome

This vignette walks through a complete analysis with bayome on a small
simulated study: 40 samples and 100 taxa. Small studies are where
sharing information across taxa helps most, and the models fit in a few
seconds, so every step below runs as you read it. Because the data are
simulated, we also know which taxa truly change, and can check the
results at the end.

The workflow has six steps:

1.  state the question and look at the data;
2.  fit the default model;
3.  check the fit;
4.  read and plot the results;
5.  estimate effect sizes;
6.  report.

``` r

library(bayome)
```

## 1. The question and the data

The study compares 20 cases with 20 controls. The question is **which
taxa differ between cases and controls**, adjusting for age.

We simulate the data from a two-part (hurdle) model, as in real
microbiome studies: each taxon is present or absent in each sample, and
when present it has an abundance. Of the 100 taxa, the first 15 change
with the group, in presence and in abundance and in the same direction
(9 decrease, 6 increase); about 20% of the taxa have a small age effect.
Reads are drawn from the abundances with a sequencing depth of about
20,000.

``` r

simulate_study <- function(n = 40, J = 100, n_effect = 15, seed = 2026) {
  set.seed(seed)
  meta <- data.frame(
    group = factor(rep(c("control", "case"), each = n / 2),
                   levels = c("control", "case")),
    age = round(rnorm(n, 50, 12)),
    row.names = sprintf("S%02d", seq_len(n)))
  x <- as.numeric(meta$group == "case")
  age <- as.numeric(scale(meta$age))
  p0 <- rnorm(J, 0.3, 1.5)                 # baseline prevalence (logit)
  a0 <- rnorm(J, 4, 1.5)                   # baseline abundance (log)
  sigma <- runif(J, 0.5, 1)                # residual sd
  dir <- c(rep(-1, 9), rep(1, n_effect - 9))
  eff_p <- c(dir * runif(n_effect, 1, 2), rep(0, J - n_effect))
  eff_a <- c(dir * runif(n_effect, 0.8, 1.5), rep(0, J - n_effect))
  age_eff <- ifelse(runif(J) < 0.2, rnorm(J, 0, 0.4), 0)
  present <- sapply(1:J, function(j)
    rbinom(n, 1, plogis(p0[j] + eff_p[j] * x + age_eff[j] * age)))
  logab <- sapply(1:J, function(j)
    a0[j] + eff_a[j] * x + age_eff[j] * age + rnorm(n, 0, sigma[j]))
  w <- present * exp(logab)
  depth <- round(exp(rnorm(n, log(20000), 0.3)))
  counts <- t(sapply(1:n, function(i) stats::rmultinom(1, depth[i], w[i, ] / sum(w[i, ]))))
  dimnames(counts) <- list(rownames(meta), sprintf("taxon_%03d", 1:J))
  truth <- data.frame(feature = colnames(counts), prevalence = eff_p,
                      abundance = eff_a / log(2))   # log2 scale, as bayome
  list(counts = counts, meta = meta, truth = truth)
}

sim <- simulate_study()
counts <- sim$counts
meta <- sim$meta
counts[1:3, 1:5]
#>     taxon_001 taxon_002 taxon_003 taxon_004 taxon_005
#> S01         0         0         0         9      1583
#> S02         0       109         0        14      1299
#> S03         0        60         0        51         0
head(meta)
#>       group age
#> S01 control  56
#> S02 control  37
#> S03 control  52
#> S04 control  49
#> S05 control  42
#> S06 control  20
```

Before fitting anything, look at how much information each taxon has.
Many taxa are present in only a few samples: for them, a model per taxon
has little to work with.

``` r

n_present <- colSums(counts > 0)
summary(n_present)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    1.00   11.75   21.50   21.11   31.25   40.00
hist(n_present, breaks = 20, main = NULL,
     xlab = "Samples where the taxon is present (of 40)")
```

![](bayome_files/figure-html/explore-1.png)

## 2. Fit the default model

The call follows MaAsLin3. `exposure` names the variable of interest;
the other covariates (here `age`) are adjustment covariates. Continuous
covariates are standardised, abundances are normalised (TSS) and
log2-transformed, as in MaAsLin3.

``` r

fit <- bayome(counts, meta, output = NULL, formula = ~ group + age,
              exposure = "group", save_models = TRUE, verbosity = "quiet")
fit
#> <bayome>
#>   40 samples, 99 features, formula: ~group + age
#>   prevalence 7 associations with qval_individual <= 0.1
#>   abundance  5 associations with qval_individual <= 0.1
```

The default model, `model_type = "IV"`, fits all taxa and both parts in
one INLA model and shares information in four ways:

- the residual variances of the abundance part are moderated across
  taxa, as in limma;
- the age effects are pooled across taxa, around a common effect;
- the group effects on abundance are pooled across taxa;
- the abundance effect of each taxon is linked to its prevalence effect,
  `u_A = lambda * u_P + e`, with one `lambda` estimated from all taxa.

`lambda` says how much the abundance changes follow the prevalence
changes:

``` r

fit$lambda
#> groupcase 
#> 0.3461993
```

A positive `lambda` means that taxa that become less frequent in cases
also tend to become less abundant when present. A taxon with few
non-zero samples then borrows its abundance effect from its prevalence
effect.

## 3. Check the fit

**Taxa that could not be fitted.** A part is skipped when it has nothing
to learn from: a taxon present in every sample has no prevalence model,
and a taxon with too few non-zero samples has no abundance model. The
reason is in the `error` column:

``` r

res <- fit$results
table(res$error[res$name == "groupcase"], useNA = "ifany")
#> 
#> Feature present in all samples: prevalence model not fitted 
#>                                                           1 
#>            Too few non-zero samples for the abundance model 
#>                                                           1 
#>                                                        <NA> 
#>                                                         196
```

**Residual variances.** They are estimated by variational updates
alternating with INLA. Check that the updates converged (largest change
below 1%) and how much the variances were moderated (`d0`, in
observations):

``` r

vb <- attr(fit$fits$joint, "bm_vb")
vb[c("iterations", "last_change", "d0", "s02")]
#> $iterations
#> [1] 3
#> 
#> $last_change
#> [1] 0.003912148
#> 
#> $d0
#> [1] 26.57387
#> 
#> $s02
#> [1] 1.412062
```

**Hyperparameters.** The spread of the pooled effects (as precisions)
and `lambda`. A precision that is huge means that the effects were
pooled almost to their common value:

``` r

fit$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                   mean 0.025quant   0.975quant
#> Precision for eA_groupcase  38.2229960  4.3251341  193.1904610
#> Precision for gP_age       651.4919518 16.9801678 4351.7487201
#> Precision for gA_age        22.4495319 10.2956501   44.9594919
#> Beta for dPc_groupcase       0.3586234  0.2211119    0.5086591
```

## 4. Read and plot the results

There is one row per taxon, coefficient and model part. `coef` is the
posterior mean, `lower_95` and `upper_95` the 95% credible interval,
`lfsr` the probability that the sign of the effect is wrong, and
`qval_individual` the q-value (Benjamini–Hochberg on 2·lfsr, for each
coefficient and part). Abundance effects are compared with the reference
of the central taxa (compositional correction), reported in
`null_hypothesis`.

Associations with the group at `qval_individual <= 0.1`:

``` r

grp <- res[res$name == "groupcase" & is.na(res$error), ]
sel <- grp[grp$qval_individual <= 0.1, ]
table(sel$model)
#> 
#>  abundance prevalence 
#>          5          7
sel[order(sel$model, sel$qval_individual),
    c("feature", "model", "coef", "lower_95", "upper_95", "lfsr",
      "qval_individual", "N_not_zero")]
#>      feature      model      coef   lower_95   upper_95         lfsr
#> 2  taxon_009  abundance -1.671426 -2.3392256 -1.0036272 5.531974e-05
#> 3  taxon_012  abundance  1.067666  0.3833392  1.7519925 6.336783e-05
#> 4  taxon_015  abundance  1.099084  0.4250232  1.7731438 3.736120e-05
#> 11 taxon_004  abundance -1.286222 -1.9126151 -0.6598297 1.444854e-03
#> 12 taxon_006  abundance -1.337556 -2.0011652 -0.6739467 1.471569e-03
#> 1  taxon_015 prevalence  3.243200  1.7532112  4.7331881 9.942554e-06
#> 5  taxon_007 prevalence -2.416195 -3.7479257 -1.0844649 1.882600e-04
#> 6  taxon_009 prevalence -3.020446 -4.6768321 -1.3640602 1.757673e-04
#> 7  taxon_011 prevalence  2.507029  1.1641725  3.8498857 1.265365e-04
#> 8  taxon_012 prevalence  2.978968  1.2887082  4.6692287 2.758587e-04
#> 9  taxon_004 prevalence -2.278672 -3.5937458 -0.9635987 3.417725e-04
#> 10 taxon_005 prevalence -3.221818 -5.1421643 -1.3014708 5.039998e-04
#>    qval_individual N_not_zero
#> 2      0.004140032         28
#> 3      0.004140032         28
#> 4      0.004140032         22
#> 11     0.057685506         23
#> 12     0.057685506         30
#> 1      0.001948740         22
#> 5      0.009224739         21
#> 6      0.009224739         28
#> 7      0.009224739         20
#> 8      0.010813660         28
#> 9      0.011164568         23
#> 10     0.014111993         11
```

The selection is the answer to “which taxa change?”. The ranking by
`lfsr` answers “which first?”, which is what matters when only a few
taxa can be followed up:

``` r

head(grp[order(grp$lfsr), c("feature", "model", "coef", "lfsr")], 10)
#>      feature      model      coef         lfsr
#> 1  taxon_015 prevalence  3.243200 9.942554e-06
#> 4  taxon_015  abundance  1.099084 3.736120e-05
#> 2  taxon_009  abundance -1.671426 5.531974e-05
#> 3  taxon_012  abundance  1.067666 6.336783e-05
#> 7  taxon_011 prevalence  2.507029 1.265365e-04
#> 6  taxon_009 prevalence -3.020446 1.757673e-04
#> 5  taxon_007 prevalence -2.416195 1.882600e-04
#> 8  taxon_012 prevalence  2.978968 2.758587e-04
#> 9  taxon_004 prevalence -2.278672 3.417725e-04
#> 10 taxon_005 prevalence -3.221818 5.039998e-04
```

**Plots.** Every plot function takes the fit (or its results table) and
returns a ggplot object.

The summary shows the top taxa: the exposure on the left, with
intervals, filled when selected; the adjustment covariates in the
heatmap on the right.

``` r

bm_plot_summary(fit, n_top = 25)
```

![](bayome_files/figure-html/plot-summary-1.png)

The effects of one coefficient in both parts:

``` r

bm_plot_effects(fit, "groupcase", n_top = 20)
```

![](bayome_files/figure-html/plot-effects-1.png)

The data behind one association: the share of samples where the taxon is
present in each group, and its abundance where present.

``` r

top <- sel$feature[which.min(sel$qval_individual)]
bm_plot_association(fit, top, "group")
```

![](bayome_files/figure-html/plot-association-1.png)

## 5. Effect sizes

Pooling the group effects (types III and IV) shrinks the abundance
effects towards their common value: model type IV is the best at
*finding* the taxa that change, but its abundance effects are smaller
than the truth. For effect sizes, fit the model without that pooling as
well. Model type 0 is MaAsLin3’s model fitted the Bayesian way:

``` r

fit0 <- bayome(counts, meta, output = NULL, formula = ~ group + age,
               exposure = "group", model_type = "0", save_models = TRUE,
               verbosity = "quiet")
```

Comparing the two fits shows what sharing information changes:

``` r

grp0 <- fit0$results[fit0$results$name == "groupcase" & is.na(fit0$results$error), ]
both <- merge(grp, grp0, by = c("feature", "model"), suffixes = c("_IV", "_0"))
with(both, table(model, type_IV = qval_individual_IV <= 0.1,
                 type_0 = qval_individual_0 <= 0.1))
#> , , type_0 = FALSE
#> 
#>             type_IV
#> model        FALSE TRUE
#>   abundance     85    0
#>   prevalence    91    3
#> 
#> , , type_0 = TRUE
#> 
#>             type_IV
#> model        FALSE TRUE
#>   abundance      0    5
#>   prevalence     0    4
```

Taxa selected by type IV but not by type 0 are those whose evidence
relies on the information shared across taxa and between the two parts.

The prevalence-abundance plot of type 0 is a check of the assumption
behind `lambda`: in type 0 both parts are estimated separately, so when
most taxa fall in the concordant quadrants (both up or both down),
prevalence and abundance do change together in these data.

``` r

bm_plot_link(fit0, "groupcase")
```

![](bayome_files/figure-html/plot-link-1.png)

**Predictive criteria.**
[`bm_compare()`](https://jmartinez-minaya.github.io/bayome/reference/bm_criteria.md)
puts the fits side by side with DIC, WAIC and LCPO (minus the mean
leave-one-out log predictive density), for each part; smaller is better
for all three. They are computed from the saved fits
(`save_models = TRUE`), at no extra fitting cost. Type 0 needs more
non-zero samples for the abundance part, so each part is compared on the
taxa that both fits have:

``` r

cmp <- bm_compare("0" = fit0, IV = fit)
#> Criteria are compared on the features that all fits have in each part; mlik covers each fit's own data and is not comparable.
cmp[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>   model       part features       DIC      WAIC      LCPO      dDIC       dWAIC
#> 1     0 prevalence       98  4329.746  4353.018 0.5560104 95.858767 108.7207446
#> 2    IV prevalence       98  4233.887  4244.297 0.5413919  0.000000   0.0000000
#> 3     0  abundance       90  6744.864  6750.887 1.6324224  0.000000   0.4436823
#> 4    IV  abundance       90  6751.051  6750.443 1.6266221  6.187122   0.0000000
#> 5     0      total       NA 11074.610 11103.905 0.9286974 89.671646 109.1644269
#> 6    IV      total       NA 10984.938 10994.740 0.9171320  0.000000   0.0000000
#>         dLCPO
#> 1 0.014618545
#> 2 0.000000000
#> 3 0.005800274
#> 4 0.000000000
#> 5 0.011565388
#> 6 0.000000000
```

`dDIC`, `dWAIC` and `dLCPO` are the differences from the best model of
each part. Here type IV predicts both parts better, which agrees with
the simulation: prevalence and abundance do change together. These
criteria measure prediction, not how well a model finds associations,
and the residual variances are fixed at their estimates; read them
together with the checks above.

## 6. Checking against the truth

The data are simulated, so we can see how well each model did.

``` r

truth <- sim$truth
check <- function(r, label) {
  r <- merge(r, truth, by = "feature")
  r$true <- ifelse(r$model == "prevalence", r$prevalence, r$abundance)
  r$sel <- r$qval_individual <= 0.1
  out <- do.call(rbind, lapply(split(r, r$model), function(d) data.frame(
    model_type = label, part = d$model[1],
    true_found = sum(d$sel & d$true != 0), of = sum(d$true != 0),
    false_found = sum(d$sel & d$true == 0))))
  rownames(out) <- NULL
  out
}
rbind(check(grp, "IV"), check(grp0, "0"))
#>   model_type       part true_found of false_found
#> 1         IV  abundance          5 15           0
#> 2         IV prevalence          7 15           0
#> 3          0  abundance          5 14           0
#> 4          0 prevalence          4 15           0
```

And the effect sizes in abundance, compared with the reference of the
central taxa:

``` r

ab <- merge(both[both$model == "abundance", ], truth, by = "feature")
lim <- range(c(ab$abundance, ab$coef_0 - ab$null_hypothesis_0))
plot(ab$abundance, ab$coef_0 - ab$null_hypothesis_0, pch = 19, col = "grey40",
     xlim = lim, ylim = lim, xlab = "True abundance effect (log2)",
     ylab = "Estimated effect")
points(ab$abundance, ab$coef_IV - ab$null_hypothesis_IV, pch = 17,
       col = "#8B008B")
abline(0, 1, lty = 2)
legend("topleft", c("type 0", "type IV"), pch = c(19, 17),
       col = c("grey40", "#8B008B"), bty = "n")
```

![](bayome_files/figure-html/truth-size-1.png)

Type IV pulls the abundance effects towards zero, type 0 does not: use
type IV to find the taxa and type 0 to say how much they change.

## Reporting

A short checklist for a paper:

- the model type and why (`"IV"` to find associations; `"0"` for effect
  sizes), the exposure and the adjustment covariates;
- the estimated `lambda`;
- the number of taxa fitted in each part, and why the others were not;
- the selection rule: Benjamini–Hochberg on 2·lfsr at q ≤ 0.1, per
  coefficient and part;
- for each selected taxon: the part, the direction, the effect with its
  95% credible interval (from type 0 for abundance) and the `lfsr`;
- the priors, if changed with
  [`bm_prior()`](https://jmartinez-minaya.github.io/bayome/reference/bm_prior.md).

See
[`?bayome`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
for all the model types and the [HMP2
example](https://jmartinez-minaya.github.io/bayome/articles/articles/hmp2.md)
for a larger, real data set.
