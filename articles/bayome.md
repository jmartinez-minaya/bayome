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
#> 4  taxon_121 abundance -0.7477004 -1.0836695 -0.4117313 7.290898e-07
#> 3  taxon_060 abundance -1.1880074 -1.4890677 -0.8869471 7.610376e-07
#> 5  taxon_123 abundance -0.6569291 -0.9793928 -0.3344655 3.629829e-06
#> 7  taxon_079 abundance  1.8965258  1.3540368  2.4390148 7.025615e-06
#> 6  taxon_056 abundance -1.0362256 -1.4378446 -0.6346066 7.859479e-06
#> 8  taxon_118 abundance -0.8362512 -1.2694034 -0.4030991 9.950746e-06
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
#> 8     3.468546e-04         42
#> 9     4.859007e-04         37
#> 11    7.592246e-04         27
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

The summary plot shows the top taxa: the exposure on the left, with
intervals, filled when selected; the adjustment covariates in the
heatmap on the right.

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
#>                                        mean 0.025quant 0.975quant
#> Precision for gP_age              52.472535  13.944972  162.56137
#> Precision for gA_age              93.236410  37.349750  212.74196
#> Precision for gP_sexmale          18.655593   4.192583   66.06674
#> Precision for gA_sexmale        1038.431686  36.509257 6733.04960
#> Precision for gP_bmi              11.586295   6.171788   20.64432
#> Precision for gA_bmi              31.370442  18.605916   50.19856
#> Precision for gP_antibioticsyes    8.812720   2.258759   27.72985
#> Precision for gA_antibioticsyes    5.225479   3.137860    8.27620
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
#> 0.4518665
```

All hyperparameters: `lambda`, the spread of the score effects and of
the adjustment effects.

``` r

fit4$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                       mean 0.025quant   0.975quant
#> Precision for eA_score           70.126982 20.6801318  201.3471323
#> Precision for gP_age             48.931084 13.5269227  146.7539953
#> Precision for gA_age            107.407493 36.4911834  283.3944263
#> Precision for gP_sexmale         21.767158  4.3964942   82.7742820
#> Precision for gA_sexmale        728.218958 38.9773230 4532.9111348
#> Precision for gP_bmi             11.411786  6.0569886   20.2340180
#> Precision for gA_bmi             29.638763 17.6784779   46.4799466
#> Precision for gP_antibioticsyes   9.452081  2.3836807   30.5654789
#> Precision for gA_antibioticsyes   5.267626  3.1505823    8.2848635
#> Beta for dPc_score                0.457207  0.3741406    0.5457089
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
#>    model       part features       DIC      WAIC      LCPO      dDIC      dWAIC
#> 1      0 prevalence      150  8316.258  8460.816 0.5683042 359.88754  480.41711
#> 2      I prevalence      150  8316.258  8460.816 0.5683042 359.88754  480.41711
#> 3     II prevalence      150  7997.062  8019.625 0.5350207  40.69151   39.22645
#> 4     IV prevalence      150  7956.371  7980.399 0.5322551   0.00000    0.00000
#> 5      0  abundance      122  8636.362  8636.864 1.3546489 180.05902  182.54484
#> 6      I  abundance      122  9091.527  9096.038 1.4217952 635.22442  641.71890
#> 7     II  abundance      122  8576.819  8577.984 1.3219482 120.51660  123.66407
#> 8     IV  abundance      122  8456.303  8454.320 1.3002398   0.00000    0.00000
#> 9      0      total       NA 16952.620 17097.680 0.8063933 539.94656  662.96194
#> 10     I      total       NA 17407.785 17556.854 0.8267239 995.11196 1122.13601
#> 11    II      total       NA 16573.881 16597.609 0.7732863 161.20811  162.89052
#> 12    IV      total       NA 16412.673 16434.718 0.7647852   0.00000    0.00000
#>          dLCPO
#> 1  0.036049064
#> 2  0.036049064
#> 3  0.002765534
#> 4  0.000000000
#> 5  0.054409098
#> 6  0.121555458
#> 7  0.021708467
#> 8  0.000000000
#> 9  0.041608107
#> 10 0.061938654
#> 11 0.008501067
#> 12 0.000000000
```

Type 0 fits fewer taxa in the abundance part, so the comparison above
uses only those. Without type 0, types I, II and IV are compared on all
the taxa they fit:

``` r

cmp2 <- bm_compare(I = fit1, II = fit2, IV = fit4)
cmp2[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>   model       part features       DIC      WAIC      LCPO       dDIC      dWAIC
#> 1     I prevalence      150  8316.258  8460.816 0.5683042  359.88754  480.41711
#> 2    II prevalence      150  7997.062  8019.625 0.5350207   40.69151   39.22645
#> 3    IV prevalence      150  7956.371  7980.399 0.5322551    0.00000    0.00000
#> 4     I  abundance      149  9580.413  9546.452 1.4458889  688.59348  653.06553
#> 5    II  abundance      149  9021.518  9022.720 1.3326998  129.69876  129.33305
#> 6    IV  abundance      149  8891.820  8893.387 1.3081813    0.00000    0.00000
#> 7     I      total       NA 17896.671 18007.268 0.8424891 1048.48102 1133.48264
#> 8    II      total       NA 17018.580 17042.345 0.7842406  170.39027  168.55949
#> 9    IV      total       NA 16848.190 16873.785 0.7746787    0.00000    0.00000
#>         dLCPO
#> 1 0.036049064
#> 2 0.002765534
#> 3 0.000000000
#> 4 0.137707649
#> 5 0.024518560
#> 6 0.000000000
#> 7 0.067810382
#> 8 0.009561859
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
#> 1  taxon_150  abundance -1.0417259 -1.2550801 -0.828371720 1.424599e-18
#> 3  taxon_060  abundance -1.0815760 -1.4516994 -0.711452669 2.813378e-11
#> 4  taxon_056  abundance -0.9266255 -1.2724749 -0.580776123 2.984263e-10
#> 6  taxon_121  abundance -0.6644220 -0.9406551 -0.388188902 3.256675e-09
#> 7  taxon_079  abundance  1.4916758  1.0727706  1.910581031 8.519835e-09
#> 8  taxon_092  abundance -0.7614803 -1.0950066 -0.427953999 9.401874e-09
#> 9  taxon_123  abundance -0.6031654 -0.8798385 -0.326492375 2.168042e-08
#> 10 taxon_118  abundance -0.6753948 -0.9942838 -0.356505726 3.411945e-08
#> 12 taxon_099  abundance -0.5782932 -0.8640048 -0.292581590 8.777584e-08
#> 14 taxon_031  abundance -0.6619116 -0.9980384 -0.325784939 2.326156e-07
#> 17 taxon_146  abundance -0.5666717 -0.8930614 -0.240281957 1.231368e-06
#> 21 taxon_003  abundance -0.5926695 -0.9562217 -0.229117237 5.184301e-06
#> 25 taxon_119  abundance  0.9378339  0.6270930  1.248574774 1.312417e-05
#> 27 taxon_089  abundance -0.4053790 -0.7260970 -0.084661015 4.752485e-05
#> 31 taxon_013  abundance -0.3440090 -0.6951684  0.007150437 5.358107e-04
#> 33 taxon_040  abundance -0.3529878 -0.7341212  0.028145533 1.032818e-03
#> 2  taxon_150 prevalence -2.7043426 -3.4470032 -1.961681934 4.767388e-13
#> 5  taxon_060 prevalence -2.7589132 -3.6597479 -1.858078496 9.707789e-10
#> 11 taxon_056 prevalence -2.3372075 -3.1624982 -1.511916762 1.423614e-08
#> 13 taxon_079 prevalence  2.5080748  1.5683395  3.447810057 8.430691e-08
#> 16 taxon_092 prevalence -1.9414485 -2.7088792 -1.174017806 3.555218e-07
#> 18 taxon_146 prevalence -1.8465288 -2.5975470 -1.095510588 7.215266e-07
#> 19 taxon_123 prevalence -1.7256843 -2.4330159 -1.018352807 8.688993e-07
#> 20 taxon_121 prevalence -1.8092996 -2.5704533 -1.048145915 1.589283e-06
#> 22 taxon_031 prevalence -1.6613809 -2.4129438 -0.909817966 7.366811e-06
#> 24 taxon_118 prevalence -1.7575194 -2.5565298 -0.958509015 8.119412e-06
#> 23 taxon_099 prevalence -1.4699722 -2.1398693 -0.800075085 8.509186e-06
#> 26 taxon_003 prevalence -1.6457254 -2.4347602 -0.856690649 2.175678e-05
#> 28 taxon_119 prevalence  1.1476406  0.5097174  1.785563867 2.109222e-04
#> 30 taxon_089 prevalence -1.1414227 -1.7939196 -0.488925795 3.033574e-04
#> 32 taxon_013 prevalence -1.1332158 -1.8329060 -0.433525726 7.508590e-04
#> 35 taxon_040 prevalence -0.9831927 -1.6735975 -0.292787809 2.626072e-03
#> 36 taxon_036 prevalence  1.0808601  0.2990660  1.862654242 3.366954e-03
#>    qval_individual
#> 1     4.245306e-16
#> 3     4.191933e-09
#> 4     2.964368e-08
#> 6     2.426223e-07
#> 7     4.669597e-07
#> 8     4.669597e-07
#> 9     9.229664e-07
#> 10    1.270949e-06
#> 12    2.906355e-06
#> 14    6.931944e-06
#> 17    3.335887e-05
#> 21    1.287435e-04
#> 25    3.008464e-04
#> 27    1.011600e-03
#> 31    1.064477e-02
#> 33    1.923624e-02
#> 2     1.430216e-10
#> 5     1.456168e-07
#> 11    1.423614e-06
#> 13    6.323018e-06
#> 16    2.133131e-05
#> 18    3.607633e-05
#> 19    3.723854e-05
#> 20    5.959813e-05
#> 22    2.320687e-04
#> 24    2.320687e-04
#> 23    2.320687e-04
#> 26    5.439196e-04
#> 28    4.867435e-03
#> 30    6.500516e-03
#> 32    1.501718e-02
#> 35    4.923884e-02
#> 36    5.941683e-02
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
#> 33 taxon_040  abundance fold change  0.66        0.51        0.86
#> 25 taxon_119  abundance fold change  1.61        1.30        2.00
#> 7  taxon_079  abundance fold change  2.36        1.77        3.16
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
#> 13 taxon_079 prevalence  odds ratio 12.28        4.80       31.43
```

**Q6. Which taxa should we validate first?** The ranking by `lfsr`,
smallest first, whether selected or not.

``` r

head(ok4[order(ok4$lfsr), c("feature", "model", "coef", "lfsr", "qval_individual")], 10)
#>      feature      model       coef         lfsr qval_individual
#> 1  taxon_150  abundance -1.0417259 1.424599e-18    4.245306e-16
#> 2  taxon_150 prevalence -2.7043426 4.767388e-13    1.430216e-10
#> 3  taxon_060  abundance -1.0815760 2.813378e-11    4.191933e-09
#> 4  taxon_056  abundance -0.9266255 2.984263e-10    2.964368e-08
#> 5  taxon_060 prevalence -2.7589132 9.707789e-10    1.456168e-07
#> 6  taxon_121  abundance -0.6644220 3.256675e-09    2.426223e-07
#> 7  taxon_079  abundance  1.4916758 8.519835e-09    4.669597e-07
#> 8  taxon_092  abundance -0.7614803 9.401874e-09    4.669597e-07
#> 11 taxon_056 prevalence -2.3372075 1.423614e-08    1.423614e-06
#> 9  taxon_123  abundance -0.6031654 2.168042e-08    9.229664e-07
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
#> 1  taxon_150 -1.0417259 0.1085455      0.996
#> 3  taxon_060 -1.0815760 0.1882591      0.961
#> 7  taxon_079  1.4916758 0.2133702      0.871
#> 4  taxon_056 -0.9266255 0.1758211      0.843
#> 8  taxon_092 -0.7614803 0.1695964      0.529
#> 10 taxon_118 -0.6753948 0.1622106      0.324
#> 14 taxon_031 -0.6619116 0.1707484      0.304
#> 6  taxon_121 -0.6644220 0.1405186      0.273
#> 21 taxon_003 -0.5926695 0.1848498      0.198
#> 9  taxon_123 -0.6031654 0.1406890      0.150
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
#> 149 taxon_150       -2.704343     -1.2924528 0.5687263 Both negative 1.0000000
#> 59  taxon_060       -2.758913     -1.3323029 0.7566535 Both negative 1.0000000
#> 55  taxon_056       -2.337207     -1.1773524 0.7227761 Both negative 1.0000000
#> 78  taxon_079        2.508075      1.2409489 0.7904950 Both positive 0.9999999
#> 91  taxon_092       -1.941449     -1.0122072 0.6979703 Both negative 0.9999996
#> 122 taxon_123       -1.725684     -0.8538923 0.6289235 Both negative 0.9999991
#> 145 taxon_146       -1.846529     -0.8173986 0.6872107 Both negative 0.9999989
#> 120 taxon_121       -1.809300     -0.9151489 0.6485552 Both negative 0.9999984
#> 30  taxon_031       -1.661381     -0.9126386 0.6932258 Both negative 0.9999926
#> 117 taxon_118       -1.757519     -0.9261217 0.6975045 Both negative 0.9999919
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
#> 59  taxon_060 score 0.1900751 -1.2105769 -0.06107416 -1.0815760 0.2507269
#> 149 taxon_150 score 0.1900751 -1.1859183 -0.04588267 -1.0417259 0.2507269
#> 78  taxon_079 score 0.1900751  1.1693984  0.13220235  1.4916758 0.2507269
#> 55  taxon_056 score 0.1900751 -1.0200223 -0.09667828 -0.9266255 0.2507269
#> 91  taxon_092 score 0.1900751 -0.8411921 -0.11036329 -0.7614803 0.2507269
#> 145 taxon_146 score 0.1900751 -0.7983010  0.04155422 -0.5666717 0.2507269
#> 120 taxon_121 score 0.1900751 -0.7814784 -0.07301866 -0.6644220 0.2507269
#> 117 taxon_118 score 0.1900751 -0.7580807 -0.10738915 -0.6753948 0.2507269
#> 122 taxon_123 score 0.1900751 -0.7436955 -0.04954504 -0.6031654 0.2507269
#> 30  taxon_031 score 0.1900751 -0.7146389 -0.13734778 -0.6619116 0.2507269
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
#> 58    0 prevalence -1.924357 -3.663486 -0.18522693 1.505232e-02
#> 11    I  abundance -1.062338 -1.320737 -0.80394028 3.761720e-14
#> 56    I prevalence -1.924357 -3.663486 -0.18522691 1.505232e-02
#> 12   II  abundance -1.065667 -1.296437 -0.83489614 3.658867e-19
#> 51   II prevalence -1.775759 -3.451647 -0.09987087 1.891169e-02
#> 13   IV  abundance -1.041726 -1.255080 -0.82837172 1.424599e-18
#> 2    IV prevalence -2.704343 -3.447003 -1.96168193 4.767388e-13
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
