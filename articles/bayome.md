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
#>   prevalence 10 associations with qval_individual <= 0.1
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
#>      feature      model       coef   lower_95   upper_95         lfsr
#> 1  taxon_150  abundance -1.0638339 -1.2635059 -0.8641618 3.018496e-15
#> 4  taxon_121  abundance -0.7477004 -1.0836695 -0.4117313 7.290897e-07
#> 3  taxon_060  abundance -1.1880074 -1.4890677 -0.8869471 7.610376e-07
#> 5  taxon_123  abundance -0.6569291 -0.9793928 -0.3344655 3.629829e-06
#> 7  taxon_079  abundance  1.8965258  1.3540368  2.4390148 7.025615e-06
#> 6  taxon_056  abundance -1.0362256 -1.4378446 -0.6346066 7.859480e-06
#> 8  taxon_118  abundance -0.8362512 -1.2694034 -0.4030991 9.950748e-06
#> 9  taxon_119  abundance  1.3639185  0.8962728  1.8315643 1.593117e-05
#> 11 taxon_092  abundance -1.0593167 -1.5861230 -0.5325104 2.800419e-05
#> 19 taxon_056 prevalence -2.4518669 -3.6626212 -1.2411125 3.607660e-05
#>    qval_individual N_not_zero
#> 1     7.365131e-13         46
#> 4     6.189773e-05         43
#> 3     6.189773e-05         16
#> 5     2.214196e-04         35
#> 7     3.196188e-04         20
#> 6     3.196188e-04         19
#> 8     3.468546e-04         42
#> 9     4.859007e-04         37
#> 11    7.592247e-04         27
#> 19    1.075083e-02         19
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
#>   abundance  23 associations with qval_individual <= 0.1
#>   prevalence 6 associations with qval_individual <= 0.1
```

The new hyperparameters are the spread of each adjustment effect in each
part, as precisions: a large precision means that the effects were
pulled close to their common value.

``` r

fit2$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                        mean 0.025quant  0.975quant
#> Precision for gP_age              55.427515  14.389147  175.154099
#> Precision for gA_age              93.051919  37.465464  211.732976
#> Precision for gP_sexmale          20.793805   4.357708   77.047990
#> Precision for gA_sexmale        1131.389888  36.172613 7415.561475
#> Precision for gP_bmi              11.752783   6.244804   20.983480
#> Precision for gA_bmi              31.367072  18.603907   50.233225
#> Precision for gP_antibioticsyes    9.373693   2.318334   30.395949
#> Precision for gA_antibioticsyes    5.224173   3.140369    8.259989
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
#>   abundance  21 associations with qval_individual <= 0.1
#>   prevalence 17 associations with qval_individual <= 0.1
```

`lambda > 0`: taxa that become less frequent also become less abundant
when present.

``` r

fit4$lambda
#>     score 
#> 0.4566264
```

All hyperparameters: `lambda`, the spread of the score effects and of
the adjustment effects.

``` r

fit4$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                         mean 0.025quant   0.975quant
#> Precision for eA_score            72.4092460 18.9857553  218.7390216
#> Precision for gP_age              53.5449336 14.3030305  167.6538916
#> Precision for gA_age             100.2008003 38.6610931  234.2795930
#> Precision for gP_sexmale          24.4241576  4.5208221   97.4230975
#> Precision for gA_sexmale        1274.7899588 31.5381151 8578.3161079
#> Precision for gP_bmi              11.5910627  6.1612361   20.6951397
#> Precision for gA_bmi              29.5805567 17.6421887   46.8222852
#> Precision for gP_antibioticsyes    9.6572249  2.3533771   31.5124791
#> Precision for gA_antibioticsyes    5.3026010  3.1721244    8.4183487
#> Beta for dPc_score                 0.4618879  0.3774239    0.5517091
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
#> 1      0 prevalence      149  8290.924  8427.113 0.5692490 355.84846  471.16815
#> 2      I prevalence      149  8290.924  8427.113 0.5692490 355.84845  471.16814
#> 3     II prevalence      149  7975.472  7994.656 0.5369222  40.39728   38.71144
#> 4     IV prevalence      149  7935.075  7955.944 0.5341766   0.00000    0.00000
#> 5      0  abundance      122  8636.362  8636.864 1.3546489 181.01143  182.86591
#> 6      I  abundance      122  9091.527  9096.038 1.4217952 636.17684  642.03997
#> 7     II  abundance      122  8576.769  8577.922 1.3219392 121.41893  123.92380
#> 8     IV  abundance      122  8455.350  8453.998 1.3001969   0.00000    0.00000
#> 9      0      total       NA 16927.285 17063.977 0.8081625 536.85989  654.03405
#> 10     I      total       NA 17382.451 17523.151 0.8285880 992.02529 1113.20811
#> 11    II      total       NA 16552.242 16572.578 0.7757193 161.81621  162.63524
#> 12    IV      total       NA 16390.425 16409.943 0.7671950   0.00000    0.00000
#>          dLCPO
#> 1  0.035072447
#> 2  0.035072447
#> 3  0.002745648
#> 4  0.000000000
#> 5  0.054451958
#> 6  0.121598318
#> 7  0.021742291
#> 8  0.000000000
#> 9  0.040967569
#> 10 0.061393056
#> 11 0.008524303
#> 12 0.000000000
```

Type 0 fits fewer taxa in the abundance part, so the comparison above
uses only those. Without type 0, types I, II and IV are compared on all
the taxa they fit:

``` r

cmp2 <- bm_compare(I = fit1, II = fit2, IV = fit4)
cmp2[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>   model       part features       DIC      WAIC      LCPO       dDIC      dWAIC
#> 1     I prevalence      149  8290.924  8427.113 0.5692490  355.84845  471.16814
#> 2    II prevalence      149  7975.472  7994.656 0.5369222   40.39728   38.71144
#> 3    IV prevalence      149  7935.075  7955.944 0.5341766    0.00000    0.00000
#> 4     I  abundance      149  9580.413  9546.452 1.4458889  689.53772  653.19332
#> 5    II  abundance      149  9021.460  9022.646 1.3326893  130.58507  129.38671
#> 6    IV  abundance      149  8890.875  8893.259 1.3081747    0.00000    0.00000
#> 7     I      total       NA 17871.337 17973.565 0.8443999 1045.38617 1124.36146
#> 8    II      total       NA 16996.933 17017.301 0.7866896  170.98235  168.09814
#> 9    IV      total       NA 16825.950 16849.203 0.7771113    0.00000    0.00000
#>         dLCPO
#> 1 0.035072447
#> 2 0.002745648
#> 3 0.000000000
#> 4 0.137714171
#> 5 0.024514584
#> 6 0.000000000
#> 7 0.067288600
#> 8 0.009578263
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
#> 4   IV  abundance   20    17         17           0          17
#> 5    0 prevalence   20     7          7           0          16
#> 6    I prevalence   20     7          7           0          16
#> 7   II prevalence   20     6          6           0          15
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
#> abundance IV  5/7  6/7    6/6   
#> prevalence 0  2/7  4/7    1/6   
#> prevalence I  2/7  4/7    1/6   
#> prevalence II 1/7  4/7    1/6   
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
#>      feature      model       coef   lower_95    upper_95         lfsr
#> 1  taxon_150  abundance -1.0385344 -1.2516545 -0.82541431 1.605492e-18
#> 3  taxon_060  abundance -1.1042410 -1.4735745 -0.73490740 1.246096e-11
#> 4  taxon_056  abundance -0.9503508 -1.2957777 -0.60492379 1.334928e-10
#> 6  taxon_121  abundance -0.6636339 -0.9391543 -0.38811353 2.873681e-09
#> 7  taxon_092  abundance -0.7862494 -1.1191945 -0.45330432 4.201013e-09
#> 8  taxon_079  abundance  1.4978580  1.0788493  1.91686677 7.129475e-09
#> 10 taxon_123  abundance -0.5919239 -0.8686151 -0.31523276 2.853766e-08
#> 11 taxon_118  abundance -0.6617210 -0.9798614 -0.34358061 4.661341e-08
#> 12 taxon_099  abundance -0.5809430 -0.8666922 -0.29519385 7.750518e-08
#> 14 taxon_031  abundance -0.6649105 -1.0010463 -0.32877476 2.071499e-07
#> 17 taxon_146  abundance -0.5693320 -0.8954625 -0.24320155 1.109459e-06
#> 21 taxon_003  abundance -0.5950366 -0.9585607 -0.23151255 4.826091e-06
#> 24 taxon_119  abundance  0.9400370  0.6292206  1.25085332 1.229739e-05
#> 27 taxon_089  abundance -0.4081391 -0.7288548 -0.08742342 4.426564e-05
#> 31 taxon_040  abundance -0.3862579 -0.7672161 -0.00529964 5.840991e-04
#> 32 taxon_013  abundance -0.3252634 -0.6761969  0.02567011 7.476579e-04
#> 38 taxon_036  abundance  0.8113916  0.3942064  1.22857675 4.288407e-03
#> 2  taxon_150 prevalence -2.6591221 -3.3866576 -1.93158670 3.928851e-13
#> 5  taxon_060 prevalence -2.8040864 -3.6932770 -1.91489585 3.188894e-10
#> 9  taxon_056 prevalence -2.3937181 -3.2101443 -1.57729194 4.555210e-09
#> 13 taxon_079 prevalence  2.5047417  1.5729951  3.43648832 6.865246e-08
#> 15 taxon_092 prevalence -2.0046097 -2.7650616 -1.24415783 1.191852e-07
#> 18 taxon_146 prevalence -1.8336119 -2.5771138 -1.09011000 6.703274e-07
#> 19 taxon_121 prevalence -1.7896500 -2.5383565 -1.04094353 1.400167e-06
#> 20 taxon_123 prevalence -1.6651099 -2.3643884 -0.96583128 1.527910e-06
#> 22 taxon_031 prevalence -1.6590927 -2.4045907 -0.91359465 6.447915e-06
#> 23 taxon_099 prevalence -1.4697342 -2.1344460 -0.80502247 7.332961e-06
#> 25 taxon_118 prevalence -1.6946252 -2.4820863 -0.90716404 1.233135e-05
#> 26 taxon_003 prevalence -1.6384110 -2.4207816 -0.85604034 2.026105e-05
#> 28 taxon_119 prevalence  1.1505341  0.5156088  1.78545927 1.914426e-04
#> 30 taxon_089 prevalence -1.1426228 -1.7919743 -0.49327138 2.815157e-04
#> 33 taxon_013 prevalence -1.0698479 -1.7637159 -0.37597978 1.255589e-03
#> 34 taxon_040 prevalence -1.0606705 -1.7494660 -0.37187495 1.271690e-03
#> 36 taxon_036 prevalence  1.1665648  0.3882845  1.94484502 1.652798e-03
#>    qval_individual
#> 1     4.784366e-16
#> 3     1.856683e-09
#> 4     1.326029e-08
#> 6     2.140892e-07
#> 7     2.503804e-07
#> 8     3.540972e-07
#> 10    1.214889e-06
#> 11    1.736350e-06
#> 12    2.566283e-06
#> 14    6.173067e-06
#> 17    3.005625e-05
#> 21    1.198479e-04
#> 24    2.818939e-04
#> 27    9.422257e-04
#> 31    1.160410e-02
#> 32    1.392513e-02
#> 38    7.517325e-02
#> 2     1.170798e-10
#> 5     4.751452e-08
#> 9     4.524842e-07
#> 13    5.114608e-06
#> 15    7.103440e-06
#> 18    3.329293e-05
#> 19    5.691466e-05
#> 20    5.691466e-05
#> 22    2.134976e-04
#> 23    2.185222e-04
#> 25    3.340675e-04
#> 26    5.031495e-04
#> 28    4.388453e-03
#> 30    5.992262e-03
#> 33    2.368522e-02
#> 34    2.368522e-02
#> 36    2.897257e-02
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
#>   up with the score           3          3
```

**Q3. Which taxa change in presence *and* abundance?**

``` r

intersect(sig$feature[sig$model == "prevalence"], sig$feature[sig$model == "abundance"])
#>  [1] "taxon_150" "taxon_060" "taxon_056" "taxon_079" "taxon_092" "taxon_146"
#>  [7] "taxon_121" "taxon_123" "taxon_031" "taxon_099" "taxon_118" "taxon_003"
#> [13] "taxon_119" "taxon_089" "taxon_013" "taxon_040" "taxon_036"
```

**Q4. Which taxa change in at least one part?** The joint q-value
combines both parts.

``` r

unique(ok4$feature[ok4$qval_joint <= 0.1])
#>  [1] "taxon_150" "taxon_060" "taxon_056" "taxon_121" "taxon_092" "taxon_079"
#>  [7] "taxon_123" "taxon_118" "taxon_099" "taxon_031" "taxon_146" "taxon_003"
#> [13] "taxon_119" "taxon_089" "taxon_040" "taxon_013" "taxon_036"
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
#> 1  taxon_150  abundance fold change  0.41        0.35        0.47
#> 4  taxon_056  abundance fold change  0.43        0.34        0.55
#> 7  taxon_092  abundance fold change  0.49        0.39        0.61
#> 6  taxon_121  abundance fold change  0.53        0.44        0.64
#> 11 taxon_118  abundance fold change  0.53        0.43        0.66
#> 14 taxon_031  abundance fold change  0.53        0.42        0.67
#> 10 taxon_123  abundance fold change  0.56        0.46        0.68
#> 12 taxon_099  abundance fold change  0.56        0.46        0.69
#> 21 taxon_003  abundance fold change  0.56        0.43        0.72
#> 17 taxon_146  abundance fold change  0.57        0.45        0.71
#> 27 taxon_089  abundance fold change  0.63        0.51        0.79
#> 31 taxon_040  abundance fold change  0.64        0.49        0.84
#> 32 taxon_013  abundance fold change  0.67        0.53        0.86
#> 38 taxon_036  abundance fold change  1.48        1.10        1.97
#> 24 taxon_119  abundance fold change  1.61        1.30        2.00
#> 8  taxon_079  abundance fold change  2.37        1.78        3.17
#> 5  taxon_060 prevalence  odds ratio  0.06        0.02        0.15
#> 2  taxon_150 prevalence  odds ratio  0.07        0.03        0.14
#> 9  taxon_056 prevalence  odds ratio  0.09        0.04        0.21
#> 15 taxon_092 prevalence  odds ratio  0.13        0.06        0.29
#> 18 taxon_146 prevalence  odds ratio  0.16        0.08        0.34
#> 19 taxon_121 prevalence  odds ratio  0.17        0.08        0.35
#> 25 taxon_118 prevalence  odds ratio  0.18        0.08        0.40
#> 20 taxon_123 prevalence  odds ratio  0.19        0.09        0.38
#> 22 taxon_031 prevalence  odds ratio  0.19        0.09        0.40
#> 26 taxon_003 prevalence  odds ratio  0.19        0.09        0.42
#> 23 taxon_099 prevalence  odds ratio  0.23        0.12        0.45
#> 30 taxon_089 prevalence  odds ratio  0.32        0.17        0.61
#> 33 taxon_013 prevalence  odds ratio  0.34        0.17        0.69
#> 34 taxon_040 prevalence  odds ratio  0.35        0.17        0.69
#> 28 taxon_119 prevalence  odds ratio  3.16        1.67        5.96
#> 36 taxon_036 prevalence  odds ratio  3.21        1.47        6.99
#> 13 taxon_079 prevalence  odds ratio 12.24        4.82       31.08
```

**Q6. Which taxa should we validate first?** The ranking by `lfsr`,
smallest first, whether selected or not.

``` r

head(ok4[order(ok4$lfsr), c("feature", "model", "coef", "lfsr", "qval_individual")], 10)
#>      feature      model       coef         lfsr qval_individual
#> 1  taxon_150  abundance -1.0385344 1.605492e-18    4.784366e-16
#> 2  taxon_150 prevalence -2.6591221 3.928851e-13    1.170798e-10
#> 3  taxon_060  abundance -1.1042410 1.246096e-11    1.856683e-09
#> 4  taxon_056  abundance -0.9503508 1.334928e-10    1.326029e-08
#> 5  taxon_060 prevalence -2.8040864 3.188894e-10    4.751452e-08
#> 6  taxon_121  abundance -0.6636339 2.873681e-09    2.140892e-07
#> 7  taxon_092  abundance -0.7862494 4.201013e-09    2.503804e-07
#> 9  taxon_056 prevalence -2.3937181 4.555210e-09    4.524842e-07
#> 8  taxon_079  abundance  1.4978580 7.129475e-09    3.540972e-07
#> 10 taxon_123  abundance -0.5919239 2.853766e-08    1.214889e-06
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
#> 1  taxon_150 -1.0385344 0.1084267      0.996
#> 3  taxon_060 -1.1042410 0.1878587      0.971
#> 8  taxon_079  1.4978580 0.2134269      0.877
#> 4  taxon_056 -0.9503508 0.1756084      0.874
#> 7  taxon_092 -0.7862494 0.1693004      0.586
#> 14 taxon_031 -0.6649105 0.1707578      0.310
#> 11 taxon_118 -0.6617210 0.1618303      0.294
#> 6  taxon_121 -0.6636339 0.1401565      0.270
#> 21 taxon_003 -0.5950366 0.1848405      0.202
#> 17 taxon_146 -0.5693320 0.1657933      0.139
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
#> 149 taxon_150       -2.659122     -1.2891540 0.5713175 Both negative 1.0000000
#> 59  taxon_060       -2.804086     -1.3548605 0.7598768 Both negative 1.0000000
#> 55  taxon_056       -2.393718     -1.2009703 0.7270358 Both negative 1.0000000
#> 78  taxon_079        2.504742      1.2472385 0.7946091 Both positive 0.9999999
#> 91  taxon_092       -2.004610     -1.0368690 0.7027537 Both negative 0.9999999
#> 145 taxon_146       -1.833612     -0.8199515 0.6921315 Both negative 0.9999990
#> 120 taxon_121       -1.789650     -0.9142535 0.6516438 Both negative 0.9999986
#> 122 taxon_123       -1.665110     -0.8425435 0.6342009 Both negative 0.9999985
#> 30  taxon_031       -1.659093     -0.9155301 0.6987725 Both negative 0.9999935
#> 98  taxon_099       -1.469734     -0.8315626 0.6284491 Both negative 0.9999927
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
#> 59  taxon_060 score 0.1911449 -1.2455939 -0.04979201 -1.1042410 0.2506195
#> 149 taxon_150 score 0.1911449 -1.1793993 -0.05027997 -1.0385344 0.2506195
#> 78  taxon_079 score 0.1911449  1.1785571  0.12815606  1.4978580 0.2506195
#> 55  taxon_056 score 0.1911449 -1.0582089 -0.08328677 -0.9503508 0.2506195
#> 91  taxon_092 score 0.1911449 -0.8805318 -0.09686256 -0.7862494 0.2506195
#> 145 taxon_146 score 0.1911449 -0.8024496  0.04197267 -0.5693320 0.2506195
#> 120 taxon_121 score 0.1911449 -0.7823755 -0.07240334 -0.6636339 0.2506195
#> 117 taxon_118 score 0.1911449 -0.7389847 -0.11388127 -0.6617210 0.2506195
#> 122 taxon_123 score 0.1911449 -0.7255072 -0.05756168 -0.5919239 0.2506195
#> 30  taxon_031 score 0.1911449 -0.7227596 -0.13329583 -0.6649105 0.2506195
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
#> 60    0 prevalence -1.850768 -3.522716 -0.17881945 1.501906e-02
#> 11    I  abundance -1.062338 -1.320737 -0.80394028 3.761720e-14
#> 57    I prevalence -1.850768 -3.522716 -0.17881947 1.501905e-02
#> 12   II  abundance -1.065668 -1.296430 -0.83490547 3.651422e-19
#> 53   II prevalence -1.696042 -3.300926 -0.09115745 1.916585e-02
#> 13   IV  abundance -1.038534 -1.251655 -0.82541431 1.605492e-18
#> 2    IV prevalence -2.659122 -3.386658 -1.93158670 3.928851e-13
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
