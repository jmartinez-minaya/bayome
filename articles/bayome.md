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
#>   abundance  84 associations with lfsr <= 0.05
#>   prevalence 108 associations with lfsr <= 0.05
```

There is one row per taxon, coefficient and model part (prevalence or
abundance). `coef` is the posterior mean, `lower_95` and `upper_95` the
95% credible interval, `lfsr` the probability that the sign of the
effect is wrong. An association is selected when its `lfsr` is at most
0.05 (the default `max_significance`). The score effects with the
smallest `lfsr`:

``` r

res0 <- fit0$results[fit0$results$name == "score", ]
head(res0[order(res0$lfsr), c("feature", "model", "coef", "lower_95", "upper_95",
                              "lfsr", "N_not_zero")], 10)
#>      feature      model       coef   lower_95   upper_95         lfsr
#> 1  taxon_150  abundance -1.0638339 -1.2635059 -0.8641618 8.138234e-16
#> 3  taxon_060  abundance -1.1880074 -1.4890677 -0.8869471 6.339738e-07
#> 4  taxon_121  abundance -0.7477004 -1.0836695 -0.4117313 6.432916e-07
#> 6  taxon_123  abundance -0.6569291 -0.9793928 -0.3344655 3.231237e-06
#> 7  taxon_079  abundance  1.8965258  1.3540368  2.4390149 5.946663e-06
#> 8  taxon_056  abundance -1.0362256 -1.4378447 -0.6346066 7.392610e-06
#> 9  taxon_118  abundance -0.8362512 -1.2694034 -0.4030991 9.865362e-06
#> 10 taxon_119  abundance  1.3639185  0.8962728  1.8315643 1.192569e-05
#> 14 taxon_092  abundance -1.0593167 -1.5861230 -0.5325104 2.827789e-05
#> 15 taxon_056 prevalence -2.4518669 -3.6626212 -1.2411125 3.607661e-05
#>    N_not_zero
#> 1          46
#> 3          16
#> 4          43
#> 6          35
#> 7          20
#> 8          19
#> 9          42
#> 10         37
#> 14         27
#> 15         19
```

Which taxa could not be fitted, and why? A taxon present in every sample
has no prevalence model. For the abundance part, type 0 estimates the
residual variance of each taxon from that taxon alone, so it needs
enough non-zero samples: with six columns in the design (intercept,
score, age, sex, bmi, antibiotics), at least nine.

``` r

table(ifelse(is.na(res0$error), "Fitted", res0$error), res0$model)
#>                                                                             
#>                                                                              abundance
#>   Fewer than 3 presences or absences (2 and 48): prevalence model not fitted         0
#>   Fitted                                                                           122
#>   Too few non-zero samples for the abundance model                                  28
#>                                                                             
#>                                                                              prevalence
#>   Fewer than 3 presences or absences (2 and 48): prevalence model not fitted          1
#>   Fitted                                                                            149
#>   Too few non-zero samples for the abundance model                                    0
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
#>   abundance  52 associations with lfsr <= 0.05
#>   prevalence 38 associations with lfsr <= 0.05
```

The new hyperparameters are the spread of each adjustment effect in each
part, as precisions: a large precision means that the effects were
pulled close to their common value.

``` r

fit2$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                        mean 0.025quant 0.975quant
#> Precision for gP_age              55.369959  14.364385  174.92124
#> Precision for gA_age              93.076192  37.457623  211.88041
#> Precision for gP_sexmale          20.766104   4.353129   76.89885
#> Precision for gA_sexmale        1132.279340  36.169153 7422.09951
#> Precision for gP_bmi              11.752795   6.244340   20.98338
#> Precision for gA_bmi              31.367596  18.607055   50.22927
#> Precision for gP_antibioticsyes    9.343061   2.312256   30.24158
#> Precision for gA_antibioticsyes    5.224315   3.140703    8.25972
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
#>   abundance  42 associations with lfsr <= 0.05
#>   prevalence 35 associations with lfsr <= 0.05
```

`lambda > 0`: taxa that become less frequent also become less abundant
when present.

``` r

fit4$lambda
#>     score 
#> 0.4573668
```

All hyperparameters: `lambda`, the spread of the score effects and of
the adjustment effects.

``` r

fit4$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                        mean 0.025quant   0.975quant
#> Precision for eA_score           61.8236664 14.0620668  180.2524066
#> Precision for gP_age             51.8556163 13.7010257  159.9687779
#> Precision for gA_age            100.8758033 37.7159978  239.5501444
#> Precision for gP_sexmale         24.6736446  4.5808331   98.7881157
#> Precision for gA_sexmale        967.3982544 26.4765253 6405.9083344
#> Precision for gP_bmi             11.5850054  6.1853673   20.6557824
#> Precision for gA_bmi             29.5140792 17.6465443   46.7291710
#> Precision for gP_antibioticsyes   8.7675174  2.1204013   27.3681571
#> Precision for gA_antibioticsyes   5.2518579  3.1574990    8.2673521
#> Beta for dPc_score                0.4604333  0.3738623    0.5501483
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
#> 1      0 prevalence      149  8290.924  8427.113 0.5692490 355.99150  471.33543
#> 2      I prevalence      149  8290.924  8427.113 0.5692490 355.99149  471.33542
#> 3     II prevalence      149  7975.472  7994.656 0.5369222  40.54029   38.87854
#> 4     IV prevalence      149  7934.932  7955.777 0.5341651   0.00000    0.00000
#> 5      0  abundance      122  8636.362  8636.864 1.3546489 181.94198  183.77492
#> 6      I  abundance      122  9091.527  9096.038 1.4217952 637.10738  642.94899
#> 7     II  abundance      122  8576.774  8577.928 1.3219400 122.35380  124.83810
#> 8     IV  abundance      122  8454.420  8453.089 1.3000615   0.00000    0.00000
#> 9      0      total       NA 16927.285 17063.977 0.8081625 537.93348  655.11035
#> 10     I      total       NA 17382.451 17523.151 0.8285880 993.09888 1114.28441
#> 11    II      total       NA 16552.246 16572.583 0.7757195 162.89409  163.71665
#> 12    IV      total       NA 16389.352 16408.867 0.7671458   0.00000    0.00000
#>          dLCPO
#> 1  0.035083917
#> 2  0.035083916
#> 3  0.002757102
#> 4  0.000000000
#> 5  0.054587384
#> 6  0.121733744
#> 7  0.021878530
#> 8  0.000000000
#> 9  0.041016745
#> 10 0.061442232
#> 11 0.008573716
#> 12 0.000000000
```

Type 0 fits fewer taxa in the abundance part, so the comparison above
uses only those. Without type 0, types I, II and IV are compared on all
the taxa they fit:

``` r

cmp2 <- bm_compare(I = fit1, II = fit2, IV = fit4)
cmp2[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>   model       part features       DIC      WAIC      LCPO       dDIC      dWAIC
#> 1     I prevalence      149  8290.924  8427.113 0.5692490  355.99149  471.33542
#> 2    II prevalence      149  7975.472  7994.656 0.5369222   40.54029   38.87854
#> 3    IV prevalence      149  7934.932  7955.777 0.5341651    0.00000    0.00000
#> 4     I  abundance      149  9580.413  9546.452 1.4458889  690.52289  654.17590
#> 5    II  abundance      149  9021.465  9022.651 1.3326901  131.57457  130.37471
#> 6    IV  abundance      149  8889.890  8892.276 1.3080355    0.00000    0.00000
#> 7     I      total       NA 17871.337 17973.565 0.8443999 1046.51438 1125.51132
#> 8    II      total       NA 16996.937 17017.307 0.7866898  172.11486  169.25326
#> 9    IV      total       NA 16824.822 16848.053 0.7770598    0.00000    0.00000
#>         dLCPO
#> 1 0.035083916
#> 2 0.002757102
#> 3 0.000000000
#> 4 0.137853424
#> 5 0.024654646
#> 6 0.000000000
#> 7 0.067340178
#> 8 0.009630083
#> 9 0.000000000
```

### What each model found

With simulated data we can also count, for each model and part, how many
of the true associations are found at `lfsr <= 0.05`, how many of the
selected ones are false, and how many true associations are among the
top `k` of the `lfsr` ranking (`k` = the number of true ones).

``` r

fits <- list("0" = fit0, I = fit1, II = fit2, IV = fit4)
found <- do.call(rbind, lapply(names(fits), function(ty) {
  r <- fits[[ty]]$results
  r <- merge(r[r$name == "score" & is.na(r$error), ], truth, by = "feature")
  r$true_effect <- ifelse(r$model == "prevalence", r$prevalence, r$abundance)
  do.call(rbind, lapply(split(r, r$model), function(d) {
    real <- d$true_effect != 0
    sel <- d$lfsr <= 0.05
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
#> 1    0  abundance   17    22         15           7          15
#> 2    I  abundance   20    24         15           9          15
#> 3   II  abundance   20    29         18          11          17
#> 4   IV  abundance   20    19         17           2          17
#> 5    0 prevalence   20    29         16          13          16
#> 6    I prevalence   20    29         16          13          16
#> 7   II prevalence   20    26         17           9          15
#> 8   IV prevalence   20    22         17           5          17
```

The true associations found, by prevalence class of the taxon (found /
true associations in the taxa that the model could fit):

``` r

by_class <- do.call(rbind, lapply(names(fits), function(ty) {
  r <- fits[[ty]]$results
  r <- merge(r[r$name == "score" & is.na(r$error), ], truth, by = "feature")
  r <- r[ifelse(r$model == "prevalence", r$prevalence, r$abundance) != 0, ]
  data.frame(type = ty, part = r$model, class = r$class,
             found = r$lfsr <= 0.05)
}))
by_class$class <- factor(by_class$class, c("rare", "medium", "common"))
noquote(with(by_class, tapply(found, list(paste(part, type), class),
                              function(x) sprintf("%d/%d", sum(x), length(x)))))
#>               rare medium common
#> abundance 0   3/4  6/7    6/6   
#> abundance I   3/7  6/7    6/6   
#> abundance II  6/7  6/7    6/6   
#> abundance IV  5/7  6/7    6/6   
#> prevalence 0  5/7  6/7    5/6   
#> prevalence I  5/7  6/7    5/6   
#> prevalence II 5/7  6/7    6/6   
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

sig <- ok4[ok4$lfsr <= 0.05, ]
sig[order(sig$model, sig$lfsr), c("feature", "model", "coef", "lower_95", "upper_95",
                                  "lfsr")]
#>      feature      model          coef    lower_95     upper_95         lfsr
#> 1  taxon_150  abundance -1.0386973254 -1.25168083 -0.825713824 8.170557e-19
#> 3  taxon_060  abundance -1.1049700994 -1.47401728 -0.735922919 1.093799e-11
#> 4  taxon_056  abundance -0.9510529839 -1.29630279 -0.605803175 1.193124e-10
#> 6  taxon_121  abundance -0.6638626098 -0.93944460 -0.388280620 2.625487e-09
#> 7  taxon_092  abundance -0.7866542863 -1.11970406 -0.453604509 3.996717e-09
#> 9  taxon_079  abundance  1.4994538898  1.08060554  1.918302235 4.677675e-09
#> 11 taxon_123  abundance -0.5922062660 -0.86886054 -0.315551990 2.650032e-08
#> 12 taxon_118  abundance -0.6619466237 -0.98026254 -0.343630711 4.559549e-08
#> 14 taxon_099  abundance -0.5812169757 -0.86703100 -0.295402949 7.355280e-08
#> 16 taxon_031  abundance -0.6655789928 -1.00163322 -0.329524765 2.004006e-07
#> 18 taxon_146  abundance -0.5698438528 -0.89601435 -0.243673351 1.103501e-06
#> 21 taxon_003  abundance -0.5955634798 -0.95909611 -0.232030851 4.906585e-06
#> 24 taxon_119  abundance  0.9401218647  0.62917616  1.251067566 8.592015e-06
#> 28 taxon_089  abundance -0.4081660064 -0.72900322 -0.087328797 4.610330e-05
#> 33 taxon_040  abundance -0.3869327091 -0.76788174 -0.005983677 6.122146e-04
#> 34 taxon_013  abundance -0.3255042348 -0.67645610  0.025447630 7.873184e-04
#> 42 taxon_036  abundance  0.8119329779  0.39462895  1.229237006 3.696857e-03
#> 56 taxon_122  abundance  0.0004802098 -0.24595498  0.246915398 2.759649e-02
#> 61 taxon_141  abundance  0.4613055109  0.23451053  0.688100495 3.059988e-02
#> 2  taxon_150 prevalence -2.6562482587 -3.38156464 -1.930931881 3.542996e-13
#> 5  taxon_060 prevalence -2.8022016286 -3.68934326 -1.915059995 2.990887e-10
#> 8  taxon_056 prevalence -2.3928005876 -3.20767489 -1.577926283 4.325758e-09
#> 13 taxon_079 prevalence  2.5057325213  1.57537000  3.436095041 6.503622e-08
#> 15 taxon_092 prevalence -2.0039195245 -2.76344330 -1.244395746 1.163299e-07
#> 17 taxon_146 prevalence -1.8318656232 -2.57426687 -1.089464373 6.617699e-07
#> 19 taxon_121 prevalence -1.7886139569 -2.53582722 -1.041400692 1.355444e-06
#> 20 taxon_123 prevalence -1.6642267905 -2.36223549 -0.966218092 1.483849e-06
#> 22 taxon_031 prevalence -1.6596650088 -2.40421506 -0.915114953 6.242971e-06
#> 23 taxon_099 prevalence -1.4699153936 -2.13383794 -0.805992846 7.145781e-06
#> 25 taxon_118 prevalence -1.6942031694 -2.48051065 -0.907895690 1.205354e-05
#> 27 taxon_003 prevalence -1.6380985003 -2.41959218 -0.856604817 1.992871e-05
#> 30 taxon_119 prevalence  1.1511261144  0.51651396  1.785738273 1.888542e-04
#> 31 taxon_089 prevalence -1.1425549414 -1.79147668 -0.493633200 2.793563e-04
#> 35 taxon_013 prevalence -1.0697958070 -1.76315636 -0.376435258 1.247051e-03
#> 36 taxon_040 prevalence -1.0617406018 -1.75043395 -0.373047255 1.257107e-03
#> 38 taxon_036 prevalence  1.1665517244  0.38851299  1.944590457 1.648117e-03
#> 55 taxon_075 prevalence -0.5891187433 -1.18634023  0.008102748 2.659517e-02
#> 57 taxon_084 prevalence  0.5262830754 -0.01365197  1.066218118 2.804039e-02
#> 62 taxon_125 prevalence  0.4928150268 -0.02898770  1.014617753 3.207887e-02
#> 72 taxon_137 prevalence  0.4601503299 -0.07136623  0.991666895 4.486710e-02
#> 76 taxon_009 prevalence -0.6106874848 -1.32970759  0.108332622 4.799010e-02
```

**Q2. In which direction?** `prob_positive` is the posterior probability
that the effect is above the reference.

``` r

table(direction = ifelse(sig$prob_positive > 0.5, "up with the score",
                         "down with the score"),
      part = sig$model)
#>                      part
#> direction             abundance prevalence
#>   down with the score        15         16
#>   up with the score           4          6
```

**Q3. Which taxa change in presence *and* abundance?**

``` r

intersect(sig$feature[sig$model == "prevalence"], sig$feature[sig$model == "abundance"])
#>  [1] "taxon_150" "taxon_060" "taxon_056" "taxon_079" "taxon_092" "taxon_146"
#>  [7] "taxon_121" "taxon_123" "taxon_031" "taxon_099" "taxon_118" "taxon_003"
#> [13] "taxon_119" "taxon_089" "taxon_013" "taxon_040" "taxon_036"
```

**Q4. Which taxa change in at least one part?** `lfsr_joint`, the
smaller `lfsr` of the two parts, combines both.

``` r

unique(ok4$feature[ok4$lfsr_joint <= 0.05])
#>  [1] "taxon_150" "taxon_060" "taxon_056" "taxon_121" "taxon_092" "taxon_079"
#>  [7] "taxon_123" "taxon_118" "taxon_099" "taxon_031" "taxon_146" "taxon_003"
#> [13] "taxon_119" "taxon_089" "taxon_040" "taxon_013" "taxon_036" "taxon_075"
#> [19] "taxon_122" "taxon_084" "taxon_141" "taxon_125" "taxon_137" "taxon_009"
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
#> 3  taxon_060  abundance fold change  0.39        0.30        0.51
#> 1  taxon_150  abundance fold change  0.41        0.35        0.48
#> 4  taxon_056  abundance fold change  0.44        0.34        0.56
#> 7  taxon_092  abundance fold change  0.49        0.39        0.62
#> 6  taxon_121  abundance fold change  0.53        0.44        0.65
#> 12 taxon_118  abundance fold change  0.53        0.43        0.67
#> 16 taxon_031  abundance fold change  0.53        0.42        0.67
#> 11 taxon_123  abundance fold change  0.56        0.46        0.68
#> 14 taxon_099  abundance fold change  0.56        0.46        0.69
#> 21 taxon_003  abundance fold change  0.56        0.43        0.72
#> 18 taxon_146  abundance fold change  0.57        0.45        0.71
#> 28 taxon_089  abundance fold change  0.64        0.51        0.80
#> 33 taxon_040  abundance fold change  0.65        0.50        0.84
#> 34 taxon_013  abundance fold change  0.67        0.53        0.86
#> 56 taxon_122  abundance fold change  0.85        0.71        1.00
#> 61 taxon_141  abundance fold change  1.16        0.99        1.36
#> 42 taxon_036  abundance fold change  1.48        1.11        1.98
#> 24 taxon_119  abundance fold change  1.62        1.31        2.01
#> 9  taxon_079  abundance fold change  2.39        1.79        3.19
#> 5  taxon_060 prevalence  odds ratio  0.06        0.02        0.15
#> 2  taxon_150 prevalence  odds ratio  0.07        0.03        0.15
#> 8  taxon_056 prevalence  odds ratio  0.09        0.04        0.21
#> 15 taxon_092 prevalence  odds ratio  0.13        0.06        0.29
#> 17 taxon_146 prevalence  odds ratio  0.16        0.08        0.34
#> 19 taxon_121 prevalence  odds ratio  0.17        0.08        0.35
#> 25 taxon_118 prevalence  odds ratio  0.18        0.08        0.40
#> 20 taxon_123 prevalence  odds ratio  0.19        0.09        0.38
#> 22 taxon_031 prevalence  odds ratio  0.19        0.09        0.40
#> 27 taxon_003 prevalence  odds ratio  0.19        0.09        0.42
#> 23 taxon_099 prevalence  odds ratio  0.23        0.12        0.45
#> 31 taxon_089 prevalence  odds ratio  0.32        0.17        0.61
#> 35 taxon_013 prevalence  odds ratio  0.34        0.17        0.69
#> 36 taxon_040 prevalence  odds ratio  0.35        0.17        0.69
#> 76 taxon_009 prevalence  odds ratio  0.54        0.26        1.11
#> 55 taxon_075 prevalence  odds ratio  0.55        0.31        1.01
#> 72 taxon_137 prevalence  odds ratio  1.58        0.93        2.70
#> 62 taxon_125 prevalence  odds ratio  1.64        0.97        2.76
#> 57 taxon_084 prevalence  odds ratio  1.69        0.99        2.90
#> 30 taxon_119 prevalence  odds ratio  3.16        1.68        5.96
#> 38 taxon_036 prevalence  odds ratio  3.21        1.47        6.99
#> 13 taxon_079 prevalence  odds ratio 12.25        4.83       31.07
```

**Q6. Which taxa should we validate first?** The ranking by `lfsr`,
smallest first, whether selected or not.

``` r

head(ok4[order(ok4$lfsr), c("feature", "model", "coef", "lfsr", "lfsr_joint")], 10)
#>      feature      model       coef         lfsr   lfsr_joint
#> 1  taxon_150  abundance -1.0386973 8.170557e-19 8.170557e-19
#> 2  taxon_150 prevalence -2.6562483 3.542996e-13 8.170557e-19
#> 3  taxon_060  abundance -1.1049701 1.093799e-11 1.093799e-11
#> 4  taxon_056  abundance -0.9510530 1.193124e-10 1.193124e-10
#> 5  taxon_060 prevalence -2.8022016 2.990887e-10 1.093799e-11
#> 6  taxon_121  abundance -0.6638626 2.625487e-09 2.625487e-09
#> 7  taxon_092  abundance -0.7866543 3.996717e-09 3.996717e-09
#> 8  taxon_056 prevalence -2.3928006 4.325758e-09 1.193124e-10
#> 9  taxon_079  abundance  1.4994539 4.677675e-09 4.677675e-09
#> 11 taxon_123  abundance -0.5922063 2.650032e-08 2.650032e-08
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
#> 1  taxon_150 -1.0386973 0.1083568      0.995
#> 3  taxon_060 -1.1049701 0.1877120      0.968
#> 9  taxon_079  1.4994539 0.2133452      0.885
#> 4  taxon_056 -0.9510530 0.1755177      0.866
#> 7  taxon_092 -0.7866543 0.1693549      0.570
#> 16 taxon_031 -0.6655790 0.1707159      0.296
#> 12 taxon_118 -0.6619466 0.1619189      0.279
#> 6  taxon_121 -0.6638626 0.1401873      0.254
#> 21 taxon_003 -0.5955635 0.1848452      0.191
#> 18 taxon_146 -0.5698439 0.1658146      0.130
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
#> 149 taxon_150       -2.656248     -1.2818340 0.5824666 Both negative 1.0000000
#> 59  taxon_060       -2.802202     -1.3481068 0.7653396 Both negative 1.0000000
#> 55  taxon_056       -2.392801     -1.1941896 0.7331760 Both negative 1.0000000
#> 78  taxon_079        2.505733      1.2563172 0.7992751 Both positive 0.9999999
#> 91  taxon_092       -2.003920     -1.0297909 0.7095004 Both negative 0.9999999
#> 145 taxon_146       -1.831866     -0.8129805 0.6989498 Both negative 0.9999990
#> 120 taxon_121       -1.788614     -0.9069993 0.6600858 Both negative 0.9999986
#> 122 taxon_123       -1.664227     -0.8353429 0.6424238 Both negative 0.9999985
#> 30  taxon_031       -1.659665     -0.9087156 0.7053178 Both negative 0.9999937
#> 98  taxon_099       -1.469915     -0.8243536 0.6365188 Both negative 0.9999929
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
#> 59  taxon_060 score 0.1911706 -1.2467865 -0.04935424 -1.1049701 0.2431367
#> 78  taxon_079 score 0.1911706  1.1808865  0.12739681  1.4994539 0.2431367
#> 149 taxon_150 score 0.1911706 -1.1800322 -0.04983569 -1.0386973 0.2431367
#> 55  taxon_056 score 0.1911706 -1.0595400 -0.08268355 -0.9510530 0.2431367
#> 91  taxon_092 score 0.1911706 -0.8816788 -0.09614613 -0.7866543 0.2431367
#> 145 taxon_146 score 0.1911706 -0.8029869  0.04197249 -0.5698439 0.2431367
#> 120 taxon_121 score 0.1911706 -0.7832051 -0.07182809 -0.6638626 0.2431367
#> 117 taxon_118 score 0.1911706 -0.7400248 -0.11309244 -0.6619466 0.2431367
#> 122 taxon_123 score 0.1911706 -0.7263146 -0.05706231 -0.5922063 0.2431367
#> 30  taxon_031 score 0.1911706 -0.7242282 -0.13252141 -0.6655790 0.2431367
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
#>    type      model      coef  lower_95   upper_95         lfsr
#> 1     0  abundance -1.063834 -1.263506 -0.8641618 8.138234e-16
#> 95    0 prevalence -1.850768 -3.522716 -0.1788195 1.501905e-02
#> 11    I  abundance -1.062338 -1.320737 -0.8039403 3.512813e-20
#> 98    I prevalence -1.850768 -3.522716 -0.1788195 1.501905e-02
#> 12   II  abundance -1.065668 -1.296430 -0.8349047 1.526440e-19
#> 53   II prevalence -1.696041 -3.300925 -0.0911572 1.916587e-02
#> 13   IV  abundance -1.038697 -1.251681 -0.8257138 8.170557e-19
#> 2    IV prevalence -2.656248 -3.381565 -1.9309319 3.542996e-13
```

## Reporting

A short checklist for a paper:

- the model type, the exposure and the adjustment covariates;
- the criteria used to choose the model (DIC, WAIC, LCPO);
- the estimated `lambda`, with P(`lambda` \> 0 \| data);
- the number of taxa fitted in each part, and why the others were not;
- the selection rule: lfsr ≤ 0.05 (sign errors; Stephens, 2017), for
  each coefficient and part;
- for each selected taxon: the part, the direction, the effect with its
  95% credible interval and the `lfsr`;
- the priors, if changed with
  [`bm_prior()`](https://jmartinez-minaya.github.io/bayome/reference/bm_prior.md).

See
[`?bayome`](https://jmartinez-minaya.github.io/bayome/reference/bayome.md)
for all the model types and the [HMP2
example](https://jmartinez-minaya.github.io/bayome/articles/articles/hmp2.md)
for a larger, real data set.
