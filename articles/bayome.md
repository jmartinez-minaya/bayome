# Getting started with bayome

This tutorial walks through a complete analysis with bayome, from
simulated data to answers. The study is small, as many microbiome
studies are: 50 samples and 150 taxa. Because the data are simulated, we
know which taxa truly change, and can check what each model finds.

The steps are:

1.  simulate the data;
2.  model type 0: nothing shared (MaAsLin3’s model);
3.  model type I: + moderated residual variances;
4.  model type II: + pooled adjustment effects;
5.  model type IV: + pooled exposure effects and the link `lambda`;
6.  compare the models;
7.  use the model: answer questions, plots.

``` r

library(bayome)
```

## 1. Simulate the data

The study has a continuous exposure (an inflammation score, for example)
and four adjustment covariates: age, sex, body mass index (BMI) and
recent antibiotic use. Each taxon is present or absent in each sample
(prevalence) and, when present, has an abundance.

- The taxa come in three classes of 50, as in real data: rare (present
  in about 8–23% of the samples), medium (27–60%) and common (65–92%).
- 20 taxa change with the score (7 rare, 7 medium, 6 common), in
  presence *and* abundance and in the same direction: 14 decrease and 6
  increase, as in a dysbiosis (taxa disappear from many samples and,
  where they remain, are less abundant). Effects are per standard
  deviation of the score, because bayome standardises continuous
  covariates.
- The adjustment covariates also affect some taxa: age and sex a little,
  BMI moderately, antibiotics more strongly and mostly downwards. An
  affected taxon changes in the same direction in both parts, with a
  different size in each. BMI is mildly correlated with the score (r ≈
  0.3).
- Rare taxa also tend to be less abundant when present (baseline
  prevalence and abundance correlated, r ≈ 0.5). Sequencing is deep
  (about 50,000 reads), so most taxa that are present are detected.

``` r

set.seed(1)
n <- 50                  # samples
J <- 150                 # taxa

x <- as.numeric(scale(rnorm(n)))                 # the exposure, standardised
meta <- data.frame(
  score = round(50 + 10 * x, 2),                 # as it would be recorded
  age = round(rnorm(n, 50, 12)),
  sex = factor(sample(c("female", "male"), n, TRUE), levels = c("female", "male")),
  bmi = round(26 + 4 * (0.3 * x + sqrt(1 - 0.3^2) * rnorm(n)), 1),
  antibiotics = factor(ifelse(runif(n) < 0.2, "yes", "no"), levels = c("no", "yes")),
  row.names = sprintf("S%02d", 1:n))
x <- as.numeric(scale(meta$score))               # exactly what bayome will use
# the adjustment covariates as bayome will use them: continuous ones
# standardised, factors as 0/1
Z <- cbind(age = as.numeric(scale(meta$age)),
           sex = as.numeric(meta$sex == "male"),
           bmi = as.numeric(scale(meta$bmi)),
           antibiotics = as.numeric(meta$antibiotics == "yes"))

# baseline of each taxon
class <- rep(c("rare", "medium", "common"), each = 50)
p0 <- c(runif(50, -2.5, -1.2),         # prevalence (logit): rare,
        runif(50, -1, 0.4),            #                     medium,
        runif(50, 0.6, 2.5))           #                     common
# abundance (natural log scale), correlated with the prevalence (r ~ 0.5)
a0 <- 5 + 0.5 * as.numeric(scale(p0)) + sqrt(1 - 0.5^2) * rnorm(J)
sigma <- runif(J, 0.4, 0.8)            # residual sd of the abundance

# score effects, per sd of the score: 20 taxa, 14 down and 6 up
affected <- c(sample(which(class == "rare"), 7),
              sample(which(class == "medium"), 7),
              sample(which(class == "common"), 6))
direction <- sample(rep(c(-1, 1), c(14, 6)))
eff_prev <- eff_abun <- numeric(J)
eff_prev[affected] <- direction * runif(20, 0.8, 1.4)    # log-odds
eff_abun[affected] <- direction * runif(20, 0.5, 1.0)    # log

# adjustment effects (J x 4 in each part): the share of taxa affected and a
# common effect u per taxon, scaled differently in each part
eff_adj_prev <- eff_adj_abun <- matrix(0, J, 4, dimnames = list(NULL, colnames(Z)))
adj_spec <- list(age = c(share = 0.2, mean = 0, sd = 0.3),
                 sex = c(share = 0.15, mean = 0, sd = 0.3),
                 bmi = c(share = 0.2, mean = 0, sd = 0.4),
                 antibiotics = c(share = 0.3, mean = -0.8, sd = 0.5))
for (v in names(adj_spec)) {
  sp <- adj_spec[[v]]
  hit <- runif(J) < sp[["share"]]
  u <- rnorm(J, sp[["mean"]], sp[["sd"]])
  eff_adj_prev[hit, v] <- u[hit] * runif(sum(hit), 0.7, 1.3)    # log-odds
  eff_adj_abun[hit, v] <- u[hit] * runif(sum(hit), 0.4, 0.9)    # log
}
adj_prev <- Z %*% t(eff_adj_prev)      # n x J: effect of the covariates, prevalence
adj_abun <- Z %*% t(eff_adj_abun)      #                                  abundance

# presence, abundance where present, and reads
present <- sapply(1:J, function(j) rbinom(n, 1, plogis(p0[j] + eff_prev[j] * x + adj_prev[, j])))
log_abun <- sapply(1:J, function(j) a0[j] + eff_abun[j] * x + adj_abun[, j] +
                     rnorm(n, 0, sigma[j]))
weights <- present * exp(log_abun)
depth <- round(exp(rnorm(n, log(50000), 0.2)))
counts <- t(sapply(1:n, function(i) rmultinom(1, depth[i], weights[i, ] / sum(weights[i, ]))))
dimnames(counts) <- list(rownames(meta), sprintf("taxon_%03d", 1:J))

# the truth, on the scales bayome reports (abundance in log2)
truth <- data.frame(feature = colnames(counts), class = class,
                    prevalence = eff_prev, abundance = eff_abun / log(2))
```

A first look: how much information does each taxon have? Many taxa are
present in only a few samples.

``` r

counts[1:5, 1:6]
#>     taxon_001 taxon_002 taxon_003 taxon_004 taxon_005 taxon_006
#> S01         0         0         0        19         0       173
#> S02         0         0        91         0       456         0
#> S03         0         0         0         0         0       284
#> S04         0         0         0         0         0         0
#> S05         0         0         0        15         0         0
head(meta)
#>     score age    sex  bmi antibiotics
#> S01 41.26  55   male 27.7          no
#> S02 51.00  43   male 25.8         yes
#> S03 38.74  54 female 24.5          no
#> S04 67.98  36   male 25.6          no
#> S05 52.76  67   male 25.1          no
#> S06 38.92  74   male 24.9          no
n_present <- colSums(counts > 0)
tapply(n_present, class, summary)
#> $common
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   24.00   37.00   40.50   39.68   43.00   47.00 
#> 
#> $medium
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    9.00   16.00   20.00   20.26   24.75   32.00 
#> 
#> $rare
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    2.00    5.00    8.00    8.26   10.75   21.00
hist(n_present, breaks = 30, main = NULL,
     xlab = sprintf("Samples where the taxon is present (of %d)", n))
```

![](bayome_files/figure-html/explore-1.png)

The model formula, used by every model below, has the exposure first,
then the adjustment covariates. The call follows MaAsLin3: `exposure`
names the variable of interest; continuous covariates are standardised,
abundances are normalised (TSS) and log2-transformed.

``` r

model_formula <- ~ score + age + sex + bmi + antibiotics
```

## 2. Model type 0: nothing shared

One model per taxon, as in MaAsLin3, fitted the Bayesian way: all taxa
are in one INLA call, but they share nothing. Each taxon estimates its
own effects and its own residual variance. `save_models = TRUE` keeps
the INLA fit, needed later to compare the models.

``` r

fit0 <- bayome(counts, meta, output = NULL, formula = model_formula,
               exposure = "score", model_type = "0",
               save_models = TRUE, verbosity = "quiet")
fit0
#> <bayome>
#>   50 samples, 150 features, formula: ~score + age + sex + bmi + antibiotics
#>   abundance  24 associations with qval_individual <= 0.1
#>   prevalence 8 associations with qval_individual <= 0.1
```

There is one row per taxon, coefficient and model part (prevalence or
abundance). `coef` is the posterior mean, `lower_95` and `upper_95` the
95% credible interval, `lfsr` the probability that the sign of the
effect is wrong, and `qval_individual` the q-value (Benjamini–Hochberg
on 2·lfsr, for each coefficient and part). The score effects with the
smallest `lfsr`:

``` r

res0 <- fit0$results[fit0$results$name == "score", ]
head(res0[order(res0$lfsr), c("feature", "model", "coef", "lower_95", "upper_95",
                              "lfsr", "qval_individual", "N_not_zero")], 10)
#>      feature     model       coef   lower_95   upper_95         lfsr
#> 1  taxon_150 abundance -1.0638339 -1.2635059 -0.8641618 3.018496e-15
#> 4  taxon_121 abundance -0.7477004 -1.0836695 -0.4117313 7.290900e-07
#> 3  taxon_060 abundance -1.1880074 -1.4890677 -0.8869471 7.610377e-07
#> 5  taxon_123 abundance -0.6569291 -0.9793928 -0.3344655 3.629829e-06
#> 7  taxon_079 abundance  1.8965258  1.3540368  2.4390148 7.025615e-06
#> 6  taxon_056 abundance -1.0362256 -1.4378446 -0.6346066 7.859480e-06
#> 8  taxon_118 abundance -0.8362512 -1.2694034 -0.4030991 9.950744e-06
#> 9  taxon_119 abundance  1.3639185  0.8962728  1.8315643 1.593117e-05
#> 11 taxon_092 abundance -1.0593167 -1.5861230 -0.5325104 2.800419e-05
#> 12 taxon_099 abundance -0.7488048 -1.1628412 -0.3347683 5.030028e-05
#>    qval_individual N_not_zero
#> 1     7.365131e-13         46
#> 4     6.189773e-05         43
#> 3     6.189773e-05         16
#> 5     2.214196e-04         35
#> 7     3.196188e-04         20
#> 6     3.196188e-04         19
#> 8     3.468545e-04         42
#> 9     4.859007e-04         37
#> 11    7.592247e-04         27
#> 12    1.227327e-03         26
```

Which taxa could not be fitted, and why? A taxon present in every sample
has no prevalence model. For the abundance part, type 0 estimates the
residual variance of each taxon from that taxon alone, so it needs
enough non-zero samples: with six columns in the design (intercept,
score, age, sex, bmi, antibiotics), at least nine.

``` r

table(ifelse(is.na(res0$error), "Fitted", res0$error), res0$model)
#>                                                   
#>                                                    abundance prevalence
#>   Fitted                                                 122        150
#>   Too few non-zero samples for the abundance model        28          0
```

## 3. Model type I: + moderated residual variances

The residual variances of the abundance part are shrunk towards a common
value, as in limma. The effects are still estimated taxon by taxon, but
taxa with as few as three non-zero samples now have an abundance model.

``` r

fit1 <- bayome(counts, meta, output = NULL, formula = model_formula,
               exposure = "score", model_type = "I",
               save_models = TRUE, verbosity = "quiet")
bm_plot_summary(fit1)
```

![](bayome_files/figure-html/fit1-1.png)

The summary plot shows the top taxa for the exposure: the exposure on
the left, with intervals, filled when selected; the adjustment
covariates in the heatmap on the right.

## 4. Model type II: + pooled adjustment effects

The effects of each adjustment covariate (age, sex, bmi, antibiotics)
share a common prior around a common effect, in each part: taxa with
little data borrow from the others. The score effects are still taxon by
taxon.

``` r

fit2 <- bayome(counts, meta, output = NULL, formula = model_formula,
               exposure = "score", model_type = "II",
               save_models = TRUE, verbosity = "quiet")
fit2
#> <bayome>
#>   50 samples, 150 features, formula: ~score + age + sex + bmi + antibiotics
#>   abundance  23 associations with qval_individual <= 0.1
#>   prevalence 7 associations with qval_individual <= 0.1
```

The new hyperparameters are the spread of each adjustment effect in each
part, as precisions: a large precision means that the effects were
pulled close to their common value.

``` r

fit2$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                        mean 0.025quant  0.975quant
#> Precision for gP_age              52.400415  13.912681  162.281046
#> Precision for gA_age              93.248982  37.345429  212.809105
#> Precision for gP_sexmale          18.735404   4.200298   66.525673
#> Precision for gA_sexmale        1045.644020  36.483422 6786.276155
#> Precision for gP_bmi              11.586201   6.172156   20.643737
#> Precision for gA_bmi              31.370234  18.606830   50.196888
#> Precision for gP_antibioticsyes    8.783746   2.254103   27.581419
#> Precision for gA_antibioticsyes    5.225453   3.137832    8.275781
```

## 5. Model type IV: + pooled exposure effects and the link `lambda`

This is the default model. On top of type II, the score effects are
pooled across taxa, and the abundance effect of each taxon is linked to
its prevalence effect:

``` math
\beta^A_j = \mu^A + \lambda\, u^P_j + e_j,
```

where $`u^P_j`$ is the deviation of the prevalence effect of taxon $`j`$
from the common prevalence effect, and one $`\lambda`$ is estimated from
all taxa. A taxon with few non-zero samples then borrows its abundance
effect from its prevalence effect.

``` r

fit4 <- bayome(counts, meta, output = NULL, formula = model_formula,
               exposure = "score", model_type = "IV",
               save_models = TRUE, verbosity = "quiet")
fit4
#> <bayome>
#>   50 samples, 150 features, formula: ~score + age + sex + bmi + antibiotics
#>   abundance  20 associations with qval_individual <= 0.1
#>   prevalence 17 associations with qval_individual <= 0.1
```

`lambda > 0`: taxa that become less frequent also become less abundant
when present.

``` r

fit4$lambda
#>     score 
#> 0.4517741
```

All hyperparameters: `lambda`, the spread of the score effects and of
the adjustment effects.

``` r

fit4$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                        mean 0.025quant   0.975quant
#> Precision for eA_score            70.454272 21.2930115 2.021528e+02
#> Precision for gP_age              50.806665 14.1135989 1.556747e+02
#> Precision for gA_age              98.091218 37.1057374 2.281279e+02
#> Precision for gP_sexmale          21.290103  4.3666552 8.021549e+01
#> Precision for gA_sexmale        4328.139086 28.3184309 2.778336e+04
#> Precision for gP_bmi              11.411224  6.0947567 2.031720e+01
#> Precision for gA_bmi              29.384436 17.5724328 4.625411e+01
#> Precision for gP_antibioticsyes   10.090645  2.4327439 3.425492e+01
#> Precision for gA_antibioticsyes    5.248814  3.1573737 8.249100e+00
#> Beta for dPc_score                 0.456975  0.3737395 5.455057e-01
```

## 6. Compare the models

### Predictive criteria

[`bm_compare()`](https://jmartinez-minaya.github.io/bayome/reference/bm_criteria.md)
puts the fits side by side with DIC, WAIC and LCPO (minus the mean
leave-one-out log predictive density), for each part; smaller is better
for all three. They are computed from the saved fits, at no extra
fitting cost. Each part is compared on the taxa that all models fitted;
`dDIC`, `dWAIC` and `dLCPO` are the differences from the best model of
each part.

``` r

cmp <- bm_compare("0" = fit0, I = fit1, II = fit2, IV = fit4)
#> Criteria are compared on the features that all fits have in each part; mlik covers each fit's own data and is not comparable.
cmp[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>    model       part features       DIC      WAIC      LCPO     dDIC      dWAIC
#> 1      0 prevalence      150  8316.258  8460.816 0.5683042 359.9018  480.37950
#> 2      I prevalence      150  8316.258  8460.816 0.5683042 359.9018  480.37950
#> 3     II prevalence      150  7997.062  8019.626 0.5350207  40.7062   39.18945
#> 4     IV prevalence      150  7956.356  7980.436 0.5322590   0.0000    0.00000
#> 5      0  abundance      122  8636.362  8636.864 1.3546489 181.2758  182.93774
#> 6      I  abundance      122  9091.527  9096.038 1.4217952 636.4413  642.11180
#> 7     II  abundance      122  8576.818  8577.982 1.3219479 121.7320  124.05545
#> 8     IV  abundance      122  8455.086  8453.927 1.3002029   0.0000    0.00000
#> 9      0      total       NA 16952.620 17097.680 0.8063933 541.1777  663.31724
#> 10     I      total       NA 17407.785 17556.854 0.8267239 996.3431 1122.49131
#> 11    II      total       NA 16573.880 16597.608 0.7732862 162.4382  163.24490
#> 12    IV      total       NA 16411.442 16434.363 0.7647767   0.0000    0.00000
#>          dLCPO
#> 1  0.036045224
#> 2  0.036045223
#> 3  0.002761741
#> 4  0.000000000
#> 5  0.054445970
#> 6  0.121592330
#> 7  0.021745043
#> 8  0.000000000
#> 9  0.041616594
#> 10 0.061947141
#> 11 0.008509497
#> 12 0.000000000
```

Type 0 fits fewer taxa in the abundance part, so the comparison above
uses only those. Without type 0, types I, II and IV are compared on all
the taxa they fit:

``` r

cmp2 <- bm_compare(I = fit1, II = fit2, IV = fit4)
cmp2[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>   model       part features       DIC      WAIC      LCPO      dDIC      dWAIC
#> 1     I prevalence      150  8316.258  8460.816 0.5683042  359.9018  480.37950
#> 2    II prevalence      150  7997.062  8019.626 0.5350207   40.7062   39.18945
#> 3    IV prevalence      150  7956.356  7980.436 0.5322590    0.0000    0.00000
#> 4     I  abundance      149  9580.413  9546.452 1.4458889  689.9446  653.44623
#> 5    II  abundance      149  9021.517  9022.718 1.3326995  131.0484  129.71218
#> 6    IV  abundance      149  8890.468  8893.006 1.3081586    0.0000    0.00000
#> 7     I      total       NA 17896.671 18007.268 0.8424891 1049.8464 1133.82573
#> 8    II      total       NA 17018.579 17042.344 0.7842405  171.7546  168.90162
#> 9    IV      total       NA 16846.825 16873.442 0.7746743    0.0000    0.00000
#>         dLCPO
#> 1 0.036045223
#> 2 0.002761741
#> 3 0.000000000
#> 4 0.137730320
#> 5 0.024540921
#> 6 0.000000000
#> 7 0.067814825
#> 8 0.009566237
#> 9 0.000000000
```

### What each model found

With simulated data we can also count, for each model and part, how many
of the true associations are found at `qval_individual <= 0.1`, how many
of the selected ones are false, and how many true associations are among
the top `k` of the `lfsr` ranking (`k` = the number of true ones).

``` r

fits <- list("0" = fit0, I = fit1, II = fit2, IV = fit4)
found <- do.call(rbind, lapply(names(fits), function(ty) {
  r <- fits[[ty]]$results
  r <- merge(r[r$name == "score" & is.na(r$error), ], truth, by = "feature")
  r$true_effect <- ifelse(r$model == "prevalence", r$prevalence, r$abundance)
  do.call(rbind, lapply(split(r, r$model), function(d) {
    real <- d$true_effect != 0
    sel <- d$qval_individual <= 0.1
    k <- sum(real)
    data.frame(type = ty, part = d$model[1], true = k,
               found = sum(sel), true_found = sum(sel & real),
               false_found = sum(sel & !real),
               best_ranked = sum(real[order(d$lfsr)][1:k]))
  }))
}))
found <- found[order(found$part, found$type), ]
rownames(found) <- NULL
found
#>   type       part true found true_found false_found best_ranked
#> 1    0  abundance   17    15         15           0          15
#> 2    I  abundance   20    15         15           0          15
#> 3   II  abundance   20    18         17           1          17
#> 4   IV  abundance   20    16         16           0          17
#> 5    0 prevalence   20     7          7           0          15
#> 6    I prevalence   20     7          7           0          15
#> 7   II prevalence   20     7          7           0          15
#> 8   IV prevalence   20    17         17           0          17
```

The true associations found, by prevalence class of the taxon (found /
true associations in the taxa that the model could fit):

``` r

by_class <- do.call(rbind, lapply(names(fits), function(ty) {
  r <- fits[[ty]]$results
  r <- merge(r[r$name == "score" & is.na(r$error), ], truth, by = "feature")
  r <- r[ifelse(r$model == "prevalence", r$prevalence, r$abundance) != 0, ]
  data.frame(type = ty, part = r$model, class = r$class,
             found = r$qval_individual <= 0.1)
}))
by_class$class <- factor(by_class$class, c("rare", "medium", "common"))
noquote(with(by_class, tapply(found, list(paste(part, type), class),
                              function(x) sprintf("%d/%d", sum(x), length(x)))))
#>               rare medium common
#> abundance 0   3/4  6/7    6/6   
#> abundance I   3/7  6/7    6/6   
#> abundance II  5/7  6/7    6/6   
#> abundance IV  4/7  6/7    6/6   
#> prevalence 0  1/7  4/7    2/6   
#> prevalence I  1/7  4/7    2/6   
#> prevalence II 1/7  4/7    2/6   
#> prevalence IV 5/7  6/7    6/6
```

Type IV is the best model by DIC, WAIC and LCPO, and it is the one that
uses all the information in the data: the moderated variances, the
pooled adjustment and exposure effects and the link between the two
parts. Sharing pays off most in the prevalence part, where each sample
only says whether the taxon is there: through the link, the prevalence
effects borrow from the abundance data, and type IV finds many more of
the true associations, in rare, medium and common taxa. We use it from
here on.

## 7. Use the model

Suppose this were a real study. These are the score effects of the taxa
fitted by type IV:

``` r

ok4 <- fit4$results[fit4$results$name == "score" & is.na(fit4$results$error), ]
```

**Q1. Which taxa are associated with the score?**

``` r

sig <- ok4[ok4$qval_individual <= 0.1, ]
sig[order(sig$model, sig$lfsr), c("feature", "model", "coef", "lower_95", "upper_95",
                                  "lfsr", "qval_individual")]
#>      feature      model       coef   lower_95     upper_95         lfsr
#> 1  taxon_150  abundance -1.0417519 -1.2550169 -0.828486886 1.415853e-18
#> 3  taxon_060  abundance -1.0824144 -1.4518350 -0.712993687 2.790293e-11
#> 4  taxon_056  abundance -0.9272727 -1.2728261 -0.581719292 3.035261e-10
#> 6  taxon_121  abundance -0.6648192 -0.9407200 -0.388918362 3.363624e-09
#> 7  taxon_079  abundance  1.4935807  1.0750946  1.912066845 8.067935e-09
#> 8  taxon_092  abundance -0.7624940 -1.0958467 -0.429141283 9.318895e-09
#> 9  taxon_123  abundance -0.6032536 -0.8798075 -0.326699659 2.255063e-08
#> 10 taxon_118  abundance -0.6763506 -0.9947269 -0.357974232 3.301193e-08
#> 12 taxon_099  abundance -0.5791697 -0.8648515 -0.293487841 8.887892e-08
#> 14 taxon_031  abundance -0.6629318 -0.9989723 -0.326891395 2.316684e-07
#> 17 taxon_146  abundance -0.5665629 -0.8926932 -0.240432458 1.236353e-06
#> 21 taxon_003  abundance -0.5935733 -0.9571135 -0.230033100 5.138112e-06
#> 25 taxon_119  abundance  0.9395751  0.6287015  1.250448667 1.277843e-05
#> 27 taxon_089  abundance -0.4061332 -0.7270248 -0.085241540 4.735140e-05
#> 31 taxon_013  abundance -0.3441867 -0.6955927  0.007219308 5.395160e-04
#> 33 taxon_040  abundance -0.3553918 -0.7369411  0.026157511 1.004341e-03
#> 2  taxon_150 prevalence -2.7036205 -3.4486834 -1.958557495 5.712495e-13
#> 5  taxon_060 prevalence -2.7595068 -3.6603605 -1.858653146 9.638358e-10
#> 11 taxon_056 prevalence -2.3366432 -3.1622918 -1.510994619 1.454434e-08
#> 13 taxon_079 prevalence  2.5093397  1.5696756  3.449003802 8.293383e-08
#> 16 taxon_092 prevalence -1.9411507 -2.7089234 -1.173378013 3.609936e-07
#> 18 taxon_146 prevalence -1.8473620 -2.5987495 -1.095974519 7.222321e-07
#> 19 taxon_123 prevalence -1.7250420 -2.4332538 -1.016830274 9.029020e-07
#> 20 taxon_121 prevalence -1.8086578 -2.5708993 -1.046416251 1.654605e-06
#> 22 taxon_031 prevalence -1.6605365 -2.4122813 -0.908791709 7.476357e-06
#> 24 taxon_118 prevalence -1.7571440 -2.5566039 -0.957684018 8.243137e-06
#> 23 taxon_099 prevalence -1.4688737 -2.1393199 -0.798427420 8.771571e-06
#> 26 taxon_003 prevalence -1.6460055 -2.4353747 -0.856636402 2.185414e-05
#> 28 taxon_119 prevalence  1.1472147  0.5091048  1.785324652 2.127935e-04
#> 30 taxon_089 prevalence -1.1406040 -1.7932351 -0.487972764 3.069132e-04
#> 32 taxon_013 prevalence -1.1329037 -1.8328221 -0.432985245 7.558145e-04
#> 35 taxon_040 prevalence -0.9842919 -1.6747946 -0.293789164 2.604049e-03
#> 36 taxon_036 prevalence  1.0809722  0.2991383  1.862806028 3.365501e-03
#>    qval_individual
#> 1     4.219241e-16
#> 3     4.157537e-09
#> 4     3.015026e-08
#> 6     2.505900e-07
#> 7     4.628384e-07
#> 8     4.628384e-07
#> 9     9.600125e-07
#> 10    1.229694e-06
#> 12    2.942880e-06
#> 14    6.903718e-06
#> 17    3.349392e-05
#> 21    1.275965e-04
#> 25    2.929209e-04
#> 27    1.007908e-03
#> 31    1.071838e-02
#> 33    1.870585e-02
#> 2     1.713748e-10
#> 5     1.445754e-07
#> 11    1.454434e-06
#> 13    6.220037e-06
#> 16    2.165961e-05
#> 18    3.611160e-05
#> 19    3.869580e-05
#> 20    6.204767e-05
#> 22    2.392247e-04
#> 24    2.392247e-04
#> 23    2.392247e-04
#> 26    5.463534e-04
#> 28    4.910620e-03
#> 30    6.576711e-03
#> 32    1.511629e-02
#> 35    4.882593e-02
#> 36    5.939119e-02
```

**Q2. In which direction?** `prob_positive` is the posterior probability
that the effect is above the reference.

``` r

table(direction = ifelse(sig$prob_positive > 0.5, "up with the score",
                         "down with the score"),
      part = sig$model)
#>                      part
#> direction             abundance prevalence
#>   down with the score        14         14
#>   up with the score           2          3
```

**Q3. Which taxa change in presence *and* abundance?**

``` r

intersect(sig$feature[sig$model == "prevalence"], sig$feature[sig$model == "abundance"])
#>  [1] "taxon_150" "taxon_060" "taxon_056" "taxon_079" "taxon_092" "taxon_146"
#>  [7] "taxon_123" "taxon_121" "taxon_031" "taxon_099" "taxon_118" "taxon_003"
#> [13] "taxon_119" "taxon_089" "taxon_013" "taxon_040"
```

**Q4. Which taxa change in at least one part?** The joint q-value
combines both parts.

``` r

unique(ok4$feature[ok4$qval_joint <= 0.1])
#>  [1] "taxon_150" "taxon_060" "taxon_056" "taxon_121" "taxon_079" "taxon_092"
#>  [7] "taxon_123" "taxon_118" "taxon_099" "taxon_031" "taxon_146" "taxon_003"
#> [13] "taxon_119" "taxon_089" "taxon_013" "taxon_040"
```

**Q5. How much do they change?** Per standard deviation of the score (10
points here). Abundance effects are on the log2 scale, compared with the
reference of the central taxa (`null_hypothesis`, compositional
correction): the fold change is `2^(coef - null_hypothesis)`. Prevalence
effects are on the log-odds scale: the odds ratio is `exp(coef)`.

``` r

size <- sig
is_abun <- size$model == "abundance"
to_ratio <- function(v) ifelse(is_abun, 2^(v - size$null_hypothesis), exp(v))
size$ratio <- round(to_ratio(size$coef), 2)
size$ratio_lower <- round(to_ratio(size$lower_95), 2)
size$ratio_upper <- round(to_ratio(size$upper_95), 2)
size$ratio_type <- ifelse(is_abun, "fold change", "odds ratio")
size[order(size$model, size$ratio),
     c("feature", "model", "ratio_type", "ratio", "ratio_lower", "ratio_upper")]
#>      feature      model  ratio_type ratio ratio_lower ratio_upper
#> 3  taxon_060  abundance fold change  0.40        0.31        0.51
#> 1  taxon_150  abundance fold change  0.41        0.35        0.47
#> 4  taxon_056  abundance fold change  0.44        0.35        0.56
#> 8  taxon_092  abundance fold change  0.50        0.39        0.62
#> 6  taxon_121  abundance fold change  0.53        0.44        0.64
#> 10 taxon_118  abundance fold change  0.53        0.42        0.66
#> 14 taxon_031  abundance fold change  0.53        0.42        0.67
#> 9  taxon_123  abundance fold change  0.55        0.46        0.67
#> 12 taxon_099  abundance fold change  0.56        0.46        0.69
#> 21 taxon_003  abundance fold change  0.56        0.43        0.72
#> 17 taxon_146  abundance fold change  0.57        0.45        0.71
#> 27 taxon_089  abundance fold change  0.63        0.51        0.79
#> 31 taxon_013  abundance fold change  0.66        0.52        0.84
#> 33 taxon_040  abundance fold change  0.66        0.50        0.86
#> 25 taxon_119  abundance fold change  1.61        1.30        2.00
#> 7  taxon_079  abundance fold change  2.37        1.77        3.16
#> 5  taxon_060 prevalence  odds ratio  0.06        0.03        0.16
#> 2  taxon_150 prevalence  odds ratio  0.07        0.03        0.14
#> 11 taxon_056 prevalence  odds ratio  0.10        0.04        0.22
#> 16 taxon_092 prevalence  odds ratio  0.14        0.07        0.31
#> 18 taxon_146 prevalence  odds ratio  0.16        0.07        0.33
#> 20 taxon_121 prevalence  odds ratio  0.16        0.08        0.35
#> 24 taxon_118 prevalence  odds ratio  0.17        0.08        0.38
#> 19 taxon_123 prevalence  odds ratio  0.18        0.09        0.36
#> 22 taxon_031 prevalence  odds ratio  0.19        0.09        0.40
#> 26 taxon_003 prevalence  odds ratio  0.19        0.09        0.42
#> 23 taxon_099 prevalence  odds ratio  0.23        0.12        0.45
#> 30 taxon_089 prevalence  odds ratio  0.32        0.17        0.61
#> 32 taxon_013 prevalence  odds ratio  0.32        0.16        0.65
#> 35 taxon_040 prevalence  odds ratio  0.37        0.19        0.75
#> 36 taxon_036 prevalence  odds ratio  2.95        1.35        6.44
#> 28 taxon_119 prevalence  odds ratio  3.15        1.66        5.96
#> 13 taxon_079 prevalence  odds ratio 12.30        4.81       31.47
```

**Q6. Which taxa should we validate first?** The ranking by `lfsr`,
smallest first, whether selected or not.

``` r

head(ok4[order(ok4$lfsr), c("feature", "model", "coef", "lfsr", "qval_individual")], 10)
#>      feature      model       coef         lfsr qval_individual
#> 1  taxon_150  abundance -1.0417519 1.415853e-18    4.219241e-16
#> 2  taxon_150 prevalence -2.7036205 5.712495e-13    1.713748e-10
#> 3  taxon_060  abundance -1.0824144 2.790293e-11    4.157537e-09
#> 4  taxon_056  abundance -0.9272727 3.035261e-10    3.015026e-08
#> 5  taxon_060 prevalence -2.7595068 9.638358e-10    1.445754e-07
#> 6  taxon_121  abundance -0.6648192 3.363624e-09    2.505900e-07
#> 7  taxon_079  abundance  1.4935807 8.067935e-09    4.628384e-07
#> 8  taxon_092  abundance -0.7624940 9.318895e-09    4.628384e-07
#> 11 taxon_056 prevalence -2.3366432 1.454434e-08    1.454434e-06
#> 9  taxon_123  abundance -0.6032536 2.255063e-08    9.600125e-07
```

**Q7. How likely is a large change?** The posterior probability that the
abundance changes more than two-fold per standard deviation of the score
(\|log2 effect\| \> 1), with the normal approximation of the posterior.

``` r

ab4 <- ok4[ok4$model == "abundance", ]
delta <- ab4$coef - ab4$null_hypothesis
ab4$p_two_fold <- round(pnorm(-1, delta, ab4$stderr) + 1 - pnorm(1, delta, ab4$stderr), 3)
head(ab4[order(-ab4$p_two_fold), c("feature", "coef", "stderr", "p_two_fold")], 10)
#>      feature       coef    stderr p_two_fold
#> 1  taxon_150 -1.0417519 0.1084996      0.996
#> 3  taxon_060 -1.0824144 0.1878871      0.962
#> 7  taxon_079  1.4935807 0.2131492      0.873
#> 4  taxon_056 -0.9272727 0.1756581      0.845
#> 8  taxon_092 -0.7624940 0.1694983      0.531
#> 10 taxon_118 -0.6763506 0.1619489      0.326
#> 14 taxon_031 -0.6629318 0.1706920      0.307
#> 6  taxon_121 -0.6648192 0.1403488      0.274
#> 21 taxon_003 -0.5935733 0.1848330      0.200
#> 9  taxon_123 -0.6032536 0.1406275      0.150
```

**Q8. Do prevalence and abundance change together?** The posterior of
`lambda` against its prior N(0, 1) answers it for all taxa at once, with
P(`lambda` \> 0 \| data):

``` r

bm_plot_lambda(fit4)
```

![](bayome_files/figure-html/q8-lambda-1.png)

Type II estimates the two parts of each taxon apart, so it gives an
independent check: when most taxa fall in the concordant quadrants (both
up or both down), prevalence and abundance do change together in these
data.

``` r

bm_plot_link(fit2, "score")
```

![](bayome_files/figure-html/q8-link-1.png)

The probability map places each taxon by the posterior probability that
its effect is positive in prevalence (x) and in abundance (y), coloured
by pattern:

``` r

bm_plot_probability_map(fit4, "score")
```

![](bayome_files/figure-html/q8-map-1.png)

The joint posterior of both effects of each taxon gives the probability
of each sign pattern, for example P(prevalence effect \> 0, abundance
effect \> 0 \| data):

``` r

jp4 <- bm_joint_probabilities(fit4, "score")
head(jp4[order(-jp4$p_pattern),
         c("feature", "mean_prevalence", "mean_abundance", "cor", "pattern", "p_pattern")], 10)
#>       feature mean_prevalence mean_abundance       cor       pattern p_pattern
#> 149 taxon_150       -2.703620     -1.2925138 0.5662062 Both negative 1.0000000
#> 59  taxon_060       -2.759507     -1.3331762 0.7538239 Both negative 1.0000000
#> 55  taxon_056       -2.336643     -1.1780346 0.7200037 Both negative 1.0000000
#> 78  taxon_079        2.509340      1.2428189 0.7881608 Both positive 0.9999999
#> 91  taxon_092       -1.941151     -1.0132559 0.6951281 Both negative 0.9999996
#> 122 taxon_123       -1.725042     -0.8540155 0.6260075 Both negative 0.9999991
#> 145 taxon_146       -1.847362     -0.8173247 0.6842384 Both negative 0.9999989
#> 120 taxon_121       -1.808658     -0.9155810 0.6455687 Both negative 0.9999983
#> 30  taxon_031       -1.660537     -0.9136937 0.6903496 Both negative 0.9999925
#> 117 taxon_118       -1.757144     -0.9271125 0.6944730 Both negative 0.9999918
```

Three contrasting taxa: `taxon_079` (clearly up), `taxon_060` (clearly
down) and `taxon_024`, a rare taxon with three non-zero samples whose
posterior spans the four quadrants. The ellipses are tilted because the
link correlates the two effects.

``` r

three <- c("taxon_079", "taxon_060", "taxon_024")
bm_plot_joint_posterior(fit4, "score", features = three)
```

![](bayome_files/figure-html/q8-joint-plot-1.png)

**Q9. Where does each abundance effect come from?** Each abundance
effect splits into the common effect, the part shared with the
prevalence effect of the taxon through `lambda` (`lambda * u^P`) and the
part that comes from its own abundance data.

``` r

bm_plot_decomposition(fit4, "score")
```

![](bayome_files/figure-html/q9-1.png)

``` r

head(fit4$decomposition[order(abs(fit4$decomposition$shared), decreasing = TRUE), ], 10)
#>       feature  name    common     shared    specific      total reference
#> 59  taxon_060 score 0.1899946 -1.2105897 -0.06181923 -1.0824144 0.2507619
#> 149 taxon_150 score 0.1899946 -1.1853417 -0.04640480 -1.0417519 0.2507619
#> 78  taxon_079 score 0.1899946  1.1697386  0.13384755  1.4935807 0.2507619
#> 55  taxon_056 score 0.1899946 -1.0195509 -0.09771640 -0.9272727 0.2507619
#> 91  taxon_092 score 0.1899946 -0.8408776 -0.11161094 -0.7624940 0.2507619
#> 145 taxon_146 score 0.1899946 -0.7985063  0.04194884 -0.5665629 0.2507619
#> 120 taxon_121 score 0.1899946 -0.7810207 -0.07379297 -0.6648192 0.2507619
#> 117 taxon_118 score 0.1899946 -0.7577482 -0.10859699 -0.6763506 0.2507619
#> 122 taxon_123 score 0.1899946 -0.7432453 -0.05000286 -0.6032536 0.2507619
#> 30  taxon_031 score 0.1899946 -0.7141034 -0.13882297 -0.6629318 0.2507619
```

### More plots

Every plot function takes the fit (or its results table) and returns a
ggplot object. The overview: the exposure with intervals on the left,
the adjustment covariates as a heatmap on the right.

``` r

bm_plot_summary(fit4, n_top = 25)
```

![](bayome_files/figure-html/plot-summary-1.png)

One coefficient in both parts:

``` r

bm_plot_effects(fit4, "score", n_top = 20)
```

![](bayome_files/figure-html/plot-effects-1.png)

The data behind the strongest association: the score in samples where
the taxon is present or absent, and its abundance against the score.

``` r

top <- sig$feature[which.min(sig$lfsr)]
bm_plot_association(fit4, top, "score")
```

![](bayome_files/figure-html/plot-association-1.png)

The same taxon in every model: how sharing information moves the
estimate.

``` r

do.call(rbind, lapply(names(fits), function(ty) {
  r <- fits[[ty]]$results
  r <- r[r$feature == top & r$name == "score",
         c("model", "coef", "lower_95", "upper_95", "lfsr")]
  cbind(type = ty, r)
}))
#>    type      model      coef  lower_95    upper_95         lfsr
#> 1     0  abundance -1.063834 -1.263506 -0.86416185 3.018496e-15
#> 58    0 prevalence -1.924357 -3.663486 -0.18522689 1.505232e-02
#> 11    I  abundance -1.062338 -1.320737 -0.80394028 3.761719e-14
#> 56    I prevalence -1.924357 -3.663486 -0.18522691 1.505232e-02
#> 12   II  abundance -1.065667 -1.296437 -0.83489638 3.659144e-19
#> 51   II prevalence -1.775759 -3.451648 -0.09986955 1.891176e-02
#> 13   IV  abundance -1.041752 -1.255017 -0.82848689 1.415853e-18
#> 2    IV prevalence -2.703620 -3.448683 -1.95855749 5.712495e-13
```

## Reporting

A short checklist for a paper:

- the model type, the exposure and the adjustment covariates;
- the criteria used to choose the model (DIC, WAIC, LCPO);
- the estimated `lambda`, with P(`lambda` \> 0 \| data);
- the number of taxa fitted in each part, and why the others were not;
- the selection rule: Benjamini–Hochberg on 2·lfsr at q ≤ 0.1, per
  coefficient and part;
- for each selected taxon: the part, the direction, the effect with its
  95% credible interval and the `lfsr`;
- the priors, if changed with
  [`bm_prior()`](https://jmartinez-minaya.github.io/bayome/reference/bm_prior.md).

See
[`?bayome`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
for all the model types and the [HMP2
example](https://jmartinez-minaya.github.io/bayome/articles/articles/hmp2.md)
for a larger, real data set.
