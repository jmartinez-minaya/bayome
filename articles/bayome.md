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
#> 7  taxon_079 abundance  1.8965258  1.3540368  2.4390149 7.025615e-06
#> 6  taxon_056 abundance -1.0362256 -1.4378446 -0.6346066 7.859480e-06
#> 8  taxon_118 abundance -0.8362512 -1.2694034 -0.4030991 9.950747e-06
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
#> 9     4.859008e-04         37
#> 11    7.592248e-04         27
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
#> Precision for gP_age              52.186138  13.873495  161.199624
#> Precision for gA_age              93.218417  37.359285  212.630603
#> Precision for gP_sexmale          18.406631   4.161651   64.672085
#> Precision for gA_sexmale        1044.866806  36.451496 6780.952770
#> Precision for gP_bmi              11.585981   6.171762   20.642640
#> Precision for gA_bmi              31.368927  18.606694   50.195864
#> Precision for gP_antibioticsyes    8.717426   2.233282   27.284848
#> Precision for gA_antibioticsyes    5.225306   3.137607    8.275662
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
#> 0.4518225
```

All hyperparameters: `lambda`, the spread of the score effects and of
the adjustment effects.

``` r

fit4$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                        mean 0.025quant  0.975quant
#> Precision for eA_score           71.9984235 21.1153890  209.937915
#> Precision for gP_age             50.1089814 13.9159393  152.066572
#> Precision for gA_age            106.4603023 36.6414939  274.788622
#> Precision for gP_sexmale         21.4451560  4.3967589   81.110997
#> Precision for gA_sexmale        688.7973307 39.4485922 4242.631101
#> Precision for gP_bmi             11.4158626  6.0717120   20.281229
#> Precision for gA_bmi             29.6236026 17.6742560   46.514557
#> Precision for gP_antibioticsyes   9.6892256  2.4077111   31.935312
#> Precision for gA_antibioticsyes   5.2772477  3.1519360    8.297808
#> Beta for dPc_score                0.4572803  0.3742654    0.545847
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
#> 1      0 prevalence      150  8316.258  8460.816 0.5683042 359.90695  480.41039
#> 2      I prevalence      150  8316.258  8460.816 0.5683042 359.90695  480.41039
#> 3     II prevalence      150  7997.063  8019.626 0.5350207  40.71151   39.22021
#> 4     IV prevalence      150  7956.351  7980.405 0.5322562   0.00000    0.00000
#> 5      0  abundance      122  8636.362  8636.864 1.3546489 180.19278  182.70682
#> 6      I  abundance      122  9091.527  9096.038 1.4217952 635.35818  641.88088
#> 7     II  abundance      122  8576.820  8577.983 1.3219483 120.65080  123.82592
#> 8     IV  abundance      122  8456.169  8454.158 1.3002076   0.00000    0.00000
#> 9      0      total       NA 16952.620 17097.680 0.8063933 540.09973  663.11721
#> 10     I      total       NA 17407.785 17556.854 0.8267239 995.26513 1122.29127
#> 11    II      total       NA 16573.882 16597.609 0.7732863 161.36231  163.04613
#> 12    IV      total       NA 16412.520 16434.563 0.7647762   0.00000    0.00000
#>          dLCPO
#> 1  0.036047985
#> 2  0.036047985
#> 3  0.002764485
#> 4  0.000000000
#> 5  0.054441259
#> 6  0.121587618
#> 7  0.021740668
#> 8  0.000000000
#> 9  0.041617093
#> 10 0.061947640
#> 11 0.008510086
#> 12 0.000000000
```

Type 0 fits fewer taxa in the abundance part, so the comparison above
uses only those. Without type 0, types I, II and IV are compared on all
the taxa they fit:

``` r

cmp2 <- bm_compare(I = fit1, II = fit2, IV = fit4)
cmp2[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>   model       part features       DIC      WAIC      LCPO       dDIC      dWAIC
#> 1     I prevalence      150  8316.258  8460.816 0.5683042  359.90695  480.41039
#> 2    II prevalence      150  7997.063  8019.626 0.5350207   40.71151   39.22021
#> 3    IV prevalence      150  7956.351  7980.405 0.5322562    0.00000    0.00000
#> 4     I  abundance      149  9580.413  9546.452 1.4458889  688.72743  653.22533
#> 5    II  abundance      149  9021.518  9022.719 1.3326998  129.83279  129.49199
#> 6    IV  abundance      149  8891.686  8893.227 1.3081486    0.00000    0.00000
#> 7     I      total       NA 17896.671 18007.268 0.8424891 1048.63439 1133.63572
#> 8    II      total       NA 17018.581 17042.345 0.7842406  170.54430  168.71220
#> 9    IV      total       NA 16848.037 16873.632 0.7746692    0.00000    0.00000
#>         dLCPO
#> 1 0.036047985
#> 2 0.002764485
#> 3 0.000000000
#> 4 0.137740319
#> 5 0.024551172
#> 6 0.000000000
#> 7 0.067819848
#> 8 0.009571327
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
#> 1  taxon_150  abundance -1.0417203 -1.2550280 -0.828412570 1.429831e-18
#> 3  taxon_060  abundance -1.0816555 -1.4516754 -0.711635537 2.776059e-11
#> 4  taxon_056  abundance -0.9266200 -1.2724009 -0.580839048 2.961029e-10
#> 6  taxon_121  abundance -0.6643663 -0.9406485 -0.388084142 3.253522e-09
#> 7  taxon_079  abundance  1.4916220  1.0727562  1.910487697 8.490844e-09
#> 8  taxon_092  abundance -0.7612550 -1.0948112 -0.427698770 9.462247e-09
#> 9  taxon_123  abundance -0.6030921 -0.8797588 -0.326425402 2.164005e-08
#> 10 taxon_118  abundance -0.6752663 -0.9942314 -0.356301138 3.433535e-08
#> 12 taxon_099  abundance -0.5782608 -0.8639808 -0.292540821 8.768640e-08
#> 14 taxon_031  abundance -0.6616866 -0.9978647 -0.325508442 2.343399e-07
#> 17 taxon_146  abundance -0.5667955 -0.8932156 -0.240375353 1.228411e-06
#> 21 taxon_003  abundance -0.5926499 -0.9562153 -0.229084444 5.187719e-06
#> 25 taxon_119  abundance  0.9375395  0.6267630  1.248315942 1.322171e-05
#> 27 taxon_089  abundance -0.4051258 -0.7258785 -0.084372970 4.786515e-05
#> 31 taxon_013  abundance -0.3439403 -0.6950856  0.007204992 5.362963e-04
#> 33 taxon_040  abundance -0.3529148 -0.7339533  0.028123647 1.031702e-03
#> 2  taxon_150 prevalence -2.7047032 -3.4470332 -1.962373153 4.626265e-13
#> 5  taxon_060 prevalence -2.7594856 -3.6601302 -1.858840986 9.558648e-10
#> 11 taxon_056 prevalence -2.3376772 -3.1628563 -1.512497989 1.408497e-08
#> 13 taxon_079 prevalence  2.5086248  1.5688933  3.448356236 8.377574e-08
#> 16 taxon_092 prevalence -1.9415346 -2.7089724 -1.174096880 3.552029e-07
#> 18 taxon_146 prevalence -1.8468109 -2.5978558 -1.095765920 7.194885e-07
#> 19 taxon_123 prevalence -1.7258260 -2.4330662 -1.018585804 8.645425e-07
#> 20 taxon_121 prevalence -1.8095773 -2.5706425 -1.048512219 1.579605e-06
#> 22 taxon_031 prevalence -1.6615015 -2.4131044 -0.909898564 7.364007e-06
#> 24 taxon_118 prevalence -1.7577517 -2.5567759 -0.958727600 8.101228e-06
#> 23 taxon_099 prevalence -1.4703696 -2.1402737 -0.800465551 8.466350e-06
#> 26 taxon_003 prevalence -1.6460403 -2.4351574 -0.856923198 2.172347e-05
#> 28 taxon_119 prevalence  1.1477754  0.5098115  1.785739274 2.107715e-04
#> 30 taxon_089 prevalence -1.1413933 -1.7939374 -0.488849279 3.037331e-04
#> 32 taxon_013 prevalence -1.1334714 -1.8332315 -0.433711207 7.498301e-04
#> 35 taxon_040 prevalence -0.9834509 -1.6738907 -0.293011059 2.621275e-03
#> 36 taxon_036 prevalence  1.0810225  0.2991647  1.862880342 3.365061e-03
#>    qval_individual
#> 1     4.260896e-16
#> 3     4.136328e-09
#> 4     2.941289e-08
#> 6     2.423874e-07
#> 7     4.699583e-07
#> 8     4.699583e-07
#> 9     9.212479e-07
#> 10    1.278992e-06
#> 12    2.903394e-06
#> 14    6.983329e-06
#> 17    3.327877e-05
#> 21    1.288283e-04
#> 25    3.030822e-04
#> 27    1.018844e-03
#> 31    1.065442e-02
#> 33    1.921545e-02
#> 2     1.387879e-10
#> 5     1.433797e-07
#> 11    1.408497e-06
#> 13    6.283180e-06
#> 16    2.131217e-05
#> 18    3.597442e-05
#> 19    3.705182e-05
#> 20    5.923519e-05
#> 22    2.309004e-04
#> 24    2.309004e-04
#> 23    2.309004e-04
#> 26    5.430866e-04
#> 28    4.863958e-03
#> 30    6.508567e-03
#> 32    1.499660e-02
#> 35    4.914891e-02
#> 36    5.938343e-02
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
#> 13 taxon_079 prevalence  odds ratio 12.29        4.80       31.45
```

**Q6. Which taxa should we validate first?** The ranking by `lfsr`,
smallest first, whether selected or not.

``` r

head(ok4[order(ok4$lfsr), c("feature", "model", "coef", "lfsr", "qval_individual")], 10)
#>      feature      model       coef         lfsr qval_individual
#> 1  taxon_150  abundance -1.0417203 1.429831e-18    4.260896e-16
#> 2  taxon_150 prevalence -2.7047032 4.626265e-13    1.387879e-10
#> 3  taxon_060  abundance -1.0816555 2.776059e-11    4.136328e-09
#> 4  taxon_056  abundance -0.9266200 2.961029e-10    2.941289e-08
#> 5  taxon_060 prevalence -2.7594856 9.558648e-10    1.433797e-07
#> 6  taxon_121  abundance -0.6643663 3.253522e-09    2.423874e-07
#> 7  taxon_079  abundance  1.4916220 8.490844e-09    4.699583e-07
#> 8  taxon_092  abundance -0.7612550 9.462247e-09    4.699583e-07
#> 11 taxon_056 prevalence -2.3376772 1.408497e-08    1.408497e-06
#> 9  taxon_123  abundance -0.6030921 2.164005e-08    9.212479e-07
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
#> 1  taxon_150 -1.0417203 0.1085216      0.996
#> 3  taxon_060 -1.0816555 0.1882062      0.961
#> 7  taxon_079  1.4916220 0.2133502      0.871
#> 4  taxon_056 -0.9266200 0.1757862      0.843
#> 8  taxon_092 -0.7612550 0.1696123      0.528
#> 10 taxon_118 -0.6752663 0.1622488      0.324
#> 14 taxon_031 -0.6616866 0.1707752      0.304
#> 6  taxon_121 -0.6643663 0.1405432      0.273
#> 21 taxon_003 -0.5926499 0.1848567      0.198
#> 9  taxon_123 -0.6030921 0.1406852      0.149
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
#> 149 taxon_150       -2.704703     -1.2924239 0.5689790 Both negative 1.0000000
#> 59  taxon_060       -2.759486     -1.3323591 0.7568647 Both negative 1.0000000
#> 55  taxon_056       -2.337677     -1.1773236 0.7230458 Both negative 1.0000000
#> 78  taxon_079        2.508625      1.2409184 0.7907568 Both positive 0.9999999
#> 91  taxon_092       -1.941535     -1.0119586 0.6983662 Both negative 0.9999996
#> 122 taxon_123       -1.725826     -0.8537957 0.6292973 Both negative 0.9999991
#> 145 taxon_146       -1.846811     -0.8174991 0.6876232 Both negative 0.9999989
#> 120 taxon_121       -1.809577     -0.9150699 0.6489763 Both negative 0.9999984
#> 30  taxon_031       -1.661502     -0.9123902 0.6936499 Both negative 0.9999926
#> 117 taxon_118       -1.757752     -0.9259699 0.6979344 Both negative 0.9999919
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
#> 59  taxon_060 score 0.1900658 -1.2107114 -0.06100990 -1.0816555 0.2507036
#> 149 taxon_150 score 0.1900658 -1.1859594 -0.04582668 -1.0417203 0.2507036
#> 78  taxon_079 score 0.1900658  1.1695393  0.13201687  1.4916220 0.2507036
#> 55  taxon_056 score 0.1900658 -1.0201289 -0.09655692 -0.9266200 0.2507036
#> 91  taxon_092 score 0.1900658 -0.8411428 -0.11017802 -0.7612550 0.2507036
#> 145 taxon_146 score 0.1900658 -0.7983444  0.04148311 -0.5667955 0.2507036
#> 120 taxon_121 score 0.1900658 -0.7815215 -0.07291065 -0.6643663 0.2507036
#> 117 taxon_118 score 0.1900658 -0.7581055 -0.10722656 -0.6752663 0.2507036
#> 122 taxon_123 score 0.1900658 -0.7436807 -0.04947720 -0.6030921 0.2507036
#> 30  taxon_031 score 0.1900658 -0.7146175 -0.13713484 -0.6616866 0.2507036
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
#> 11    I  abundance -1.062338 -1.320737 -0.80394028 3.761719e-14
#> 56    I prevalence -1.924357 -3.663486 -0.18522690 1.505232e-02
#> 12   II  abundance -1.065667 -1.296437 -0.83489613 3.658455e-19
#> 51   II prevalence -1.775759 -3.451648 -0.09986913 1.891178e-02
#> 13   IV  abundance -1.041720 -1.255028 -0.82841257 1.429831e-18
#> 2    IV prevalence -2.704703 -3.447033 -1.96237315 4.626265e-13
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
