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
#> 4  taxon_121  abundance -0.7477004 -1.0836695 -0.4117313 7.290898e-07
#> 3  taxon_060  abundance -1.1880074 -1.4890677 -0.8869471 7.610377e-07
#> 5  taxon_123  abundance -0.6569291 -0.9793928 -0.3344655 3.629829e-06
#> 7  taxon_079  abundance  1.8965258  1.3540368  2.4390149 7.025615e-06
#> 6  taxon_056  abundance -1.0362256 -1.4378446 -0.6346066 7.859479e-06
#> 8  taxon_118  abundance -0.8362512 -1.2694034 -0.4030991 9.950749e-06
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
#> 8     3.468547e-04         42
#> 9     4.859007e-04         37
#> 11    7.592248e-04         27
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
#> Precision for gP_age              55.436963  14.393361  175.190348
#> Precision for gA_age              93.061182  37.458946  211.800218
#> Precision for gP_sexmale          20.782806   4.356772   76.984812
#> Precision for gA_sexmale        1132.581432  36.167628 7424.343524
#> Precision for gP_bmi              11.752742   6.244607   20.983277
#> Precision for gA_bmi              31.367916  18.604541   50.234266
#> Precision for gP_antibioticsyes    9.377213   2.318781   30.414672
#> Precision for gA_antibioticsyes    5.224217   3.140477    8.259817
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
#>    score 
#> 0.456205
```

All hyperparameters: `lambda`, the spread of the score effects and of
the adjustment effects.

``` r

fit4$fits$joint$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")]
#>                                        mean 0.025quant  0.975quant
#> Precision for eA_score           73.5900495 21.6891138  217.165531
#> Precision for gP_age             52.4855085 14.2625462  161.843665
#> Precision for gA_age            104.9735131 37.1944334  261.718987
#> Precision for gP_sexmale         24.6550800  4.5743734   98.741749
#> Precision for gA_sexmale        670.6470767 38.0683230 4107.235609
#> Precision for gP_bmi             11.5873626  6.1857715   20.674822
#> Precision for gA_bmi             29.4581845 17.7049046   46.349774
#> Precision for gP_antibioticsyes  10.0919354  2.4401318   33.805392
#> Precision for gA_antibioticsyes   5.2489492  3.1572695    8.254734
#> Beta for dPc_score                0.4616388  0.3782538    0.550552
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
#> 1      0 prevalence      149  8290.924  8427.113 0.5692490 355.78373  471.09308
#> 2      I prevalence      149  8290.924  8427.113 0.5692490 355.78372  471.09308
#> 3     II prevalence      149  7975.472  7994.656 0.5369222  40.33255   38.63631
#> 4     IV prevalence      149  7935.140  7956.019 0.5341827   0.00000    0.00000
#> 5      0  abundance      122  8636.362  8636.864 1.3546489 181.19257  183.02238
#> 6      I  abundance      122  9091.527  9096.038 1.4217952 636.35798  642.19644
#> 7     II  abundance      122  8576.773  8577.927 1.3219399 121.60391  124.08486
#> 8     IV  abundance      122  8455.169  8453.842 1.3001820   0.00000    0.00000
#> 9      0      total       NA 16927.285 17063.977 0.8081625 536.97630  654.11545
#> 10     I      total       NA 17382.451 17523.151 0.8285880 992.14170 1113.28952
#> 11    II      total       NA 16552.245 16572.583 0.7757195 161.93646  162.72117
#> 12    IV      total       NA 16390.309 16409.861 0.7671947   0.00000    0.00000
#>          dLCPO
#> 1  0.035066304
#> 2  0.035066304
#> 3  0.002739498
#> 4  0.000000000
#> 5  0.054466812
#> 6  0.121613171
#> 7  0.021757831
#> 8  0.000000000
#> 9  0.040967812
#> 10 0.061393300
#> 11 0.008524752
#> 12 0.000000000
```

Type 0 fits fewer taxa in the abundance part, so the comparison above
uses only those. Without type 0, types I, II and IV are compared on all
the taxa they fit:

``` r

cmp2 <- bm_compare(I = fit1, II = fit2, IV = fit4)
cmp2[, c("model", "part", "features", "DIC", "WAIC", "LCPO", "dDIC", "dWAIC", "dLCPO")]
#>   model       part features       DIC      WAIC      LCPO       dDIC      dWAIC
#> 1     I prevalence      149  8290.924  8427.113 0.5692490  355.78372  471.09308
#> 2    II prevalence      149  7975.472  7994.656 0.5369222   40.33255   38.63631
#> 3    IV prevalence      149  7935.140  7956.019 0.5341827    0.00000    0.00000
#> 4     I  abundance      149  9580.413  9546.452 1.4458889  689.73614  653.36255
#> 5    II  abundance      149  9021.464  9022.651 1.3326900  130.78746  129.56081
#> 6    IV  abundance      149  8890.677  8893.090 1.3081619    0.00000    0.00000
#> 7     I      total       NA 17871.337 17973.565 0.8443999 1045.51986 1124.45562
#> 8    II      total       NA 16996.937 17017.306 0.7866898  171.12001  168.19712
#> 9    IV      total       NA 16825.817 16849.109 0.7771115    0.00000    0.00000
#>         dLCPO
#> 1 0.035066304
#> 2 0.002739498
#> 3 0.000000000
#> 4 0.137726967
#> 5 0.024528080
#> 6 0.000000000
#> 7 0.067288402
#> 8 0.009578279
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
#>      feature      model       coef   lower_95     upper_95         lfsr
#> 1  taxon_150  abundance -1.0385226 -1.2516311 -0.825414074 1.604920e-18
#> 3  taxon_060  abundance -1.1043033 -1.4737964 -0.734810259 1.430404e-11
#> 4  taxon_056  abundance -0.9506282 -1.2962585 -0.604997917 1.501873e-10
#> 6  taxon_121  abundance -0.6638008 -0.9393067 -0.388294897 3.231354e-09
#> 7  taxon_092  abundance -0.7868107 -1.1199749 -0.453646582 4.496600e-09
#> 8  taxon_079  abundance  1.4985203  1.0793624  1.917678099 7.360820e-09
#> 10 taxon_123  abundance -0.5920348 -0.8688351 -0.315234495 3.133410e-08
#> 11 taxon_118  abundance -0.6621668 -0.9803172 -0.344016276 4.867331e-08
#> 12 taxon_099  abundance -0.5817621 -0.8676929 -0.295831244 8.251208e-08
#> 14 taxon_031  abundance -0.6659189 -1.0022339 -0.329603881 2.145719e-07
#> 17 taxon_146  abundance -0.5688236 -0.8952522 -0.242395092 1.181067e-06
#> 21 taxon_003  abundance -0.5954691 -0.9594312 -0.231506920 4.995903e-06
#> 24 taxon_119  abundance  0.9421246  0.6309573  1.253291918 1.213883e-05
#> 27 taxon_089  abundance -0.4091735 -0.7304148 -0.087932117 4.487313e-05
#> 31 taxon_040  abundance -0.3883741 -0.7703357 -0.006412472 5.821225e-04
#> 32 taxon_013  abundance -0.3257633 -0.6773915  0.025864928 7.603975e-04
#> 38 taxon_036  abundance  0.8118344  0.3935684  1.230100518 4.355055e-03
#> 2  taxon_150 prevalence -2.6586678 -3.3915569 -1.925778740 5.799177e-13
#> 5  taxon_060 prevalence -2.8040356 -3.6959104 -1.912160741 3.589659e-10
#> 9  taxon_056 prevalence -2.3922800 -3.2108282 -1.573731860 5.076006e-09
#> 13 taxon_079 prevalence  2.5021103  1.5690950  3.435125632 7.356066e-08
#> 15 taxon_092 prevalence -2.0028638 -2.7648554 -1.240872268 1.290778e-07
#> 18 taxon_146 prevalence -1.8357035 -2.5812241 -1.090182902 6.963706e-07
#> 19 taxon_121 prevalence -1.7879059 -2.5398900 -1.035921793 1.581198e-06
#> 20 taxon_123 prevalence -1.6639421 -2.3656628 -0.962221344 1.679685e-06
#> 22 taxon_031 prevalence -1.6563222 -2.4028289 -0.909815459 6.847426e-06
#> 23 taxon_099 prevalence -1.4666403 -2.1328224 -0.800458093 7.980904e-06
#> 25 taxon_118 prevalence -1.6914522 -2.4812701 -0.901634347 1.349955e-05
#> 26 taxon_003 prevalence -1.6372450 -2.4207886 -0.853701457 2.107004e-05
#> 28 taxon_119 prevalence  1.1476599  0.5123294  1.782990445 1.997035e-04
#> 30 taxon_089 prevalence -1.1407229 -1.7906776 -0.490768179 2.909702e-04
#> 34 taxon_013 prevalence -1.0689634 -1.7635734 -0.374353446 1.279535e-03
#> 35 taxon_040 prevalence -1.0596893 -1.7485202 -0.370858316 1.284112e-03
#> 36 taxon_036 prevalence  1.1661391  0.3876413  1.944636847 1.662915e-03
#>    qval_individual
#> 1     4.782663e-16
#> 3     2.131302e-09
#> 4     1.491860e-08
#> 6     2.407359e-07
#> 7     2.679974e-07
#> 8     3.655874e-07
#> 10    1.333938e-06
#> 11    1.813081e-06
#> 12    2.732067e-06
#> 14    6.394243e-06
#> 17    3.199618e-05
#> 21    1.240649e-04
#> 24    2.782593e-04
#> 27    9.551566e-04
#> 31    1.156483e-02
#> 32    1.416240e-02
#> 38    7.634155e-02
#> 2     1.728155e-10
#> 5     5.348591e-08
#> 9     5.042166e-07
#> 13    5.480269e-06
#> 15    7.693035e-06
#> 18    3.458641e-05
#> 19    6.256825e-05
#> 20    6.256825e-05
#> 22    2.267259e-04
#> 23    2.378309e-04
#> 25    3.657151e-04
#> 26    5.232393e-04
#> 28    4.577818e-03
#> 30    6.193510e-03
#> 34    2.391659e-02
#> 35    2.391659e-02
#> 36    2.914992e-02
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
#> 12 taxon_099  abundance fold change  0.56        0.46        0.68
#> 21 taxon_003  abundance fold change  0.56        0.43        0.72
#> 17 taxon_146  abundance fold change  0.57        0.45        0.71
#> 27 taxon_089  abundance fold change  0.63        0.51        0.79
#> 31 taxon_040  abundance fold change  0.64        0.49        0.84
#> 32 taxon_013  abundance fold change  0.67        0.53        0.86
#> 38 taxon_036  abundance fold change  1.48        1.10        1.97
#> 24 taxon_119  abundance fold change  1.61        1.30        2.00
#> 8  taxon_079  abundance fold change  2.37        1.78        3.18
#> 5  taxon_060 prevalence  odds ratio  0.06        0.02        0.15
#> 2  taxon_150 prevalence  odds ratio  0.07        0.03        0.15
#> 9  taxon_056 prevalence  odds ratio  0.09        0.04        0.21
#> 15 taxon_092 prevalence  odds ratio  0.13        0.06        0.29
#> 18 taxon_146 prevalence  odds ratio  0.16        0.08        0.34
#> 19 taxon_121 prevalence  odds ratio  0.17        0.08        0.35
#> 25 taxon_118 prevalence  odds ratio  0.18        0.08        0.41
#> 20 taxon_123 prevalence  odds ratio  0.19        0.09        0.38
#> 22 taxon_031 prevalence  odds ratio  0.19        0.09        0.40
#> 26 taxon_003 prevalence  odds ratio  0.19        0.09        0.43
#> 23 taxon_099 prevalence  odds ratio  0.23        0.12        0.45
#> 30 taxon_089 prevalence  odds ratio  0.32        0.17        0.61
#> 34 taxon_013 prevalence  odds ratio  0.34        0.17        0.69
#> 35 taxon_040 prevalence  odds ratio  0.35        0.17        0.69
#> 28 taxon_119 prevalence  odds ratio  3.15        1.67        5.95
#> 36 taxon_036 prevalence  odds ratio  3.21        1.47        6.99
#> 13 taxon_079 prevalence  odds ratio 12.21        4.80       31.04
```

**Q6. Which taxa should we validate first?** The ranking by `lfsr`,
smallest first, whether selected or not.

``` r

head(ok4[order(ok4$lfsr), c("feature", "model", "coef", "lfsr", "qval_individual")], 10)
#>      feature      model       coef         lfsr qval_individual
#> 1  taxon_150  abundance -1.0385226 1.604920e-18    4.782663e-16
#> 2  taxon_150 prevalence -2.6586678 5.799177e-13    1.728155e-10
#> 3  taxon_060  abundance -1.1043033 1.430404e-11    2.131302e-09
#> 4  taxon_056  abundance -0.9506282 1.501873e-10    1.491860e-08
#> 5  taxon_060 prevalence -2.8040356 3.589659e-10    5.348591e-08
#> 6  taxon_121  abundance -0.6638008 3.231354e-09    2.407359e-07
#> 7  taxon_092  abundance -0.7868107 4.496600e-09    2.679974e-07
#> 9  taxon_056 prevalence -2.3922800 5.076006e-09    5.042166e-07
#> 8  taxon_079  abundance  1.4985203 7.360820e-09    3.655874e-07
#> 10 taxon_123  abundance -0.5920348 3.133410e-08    1.333938e-06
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
#> 1  taxon_150 -1.0385226 0.1084209      0.996
#> 3  taxon_060 -1.1043033 0.1879245      0.971
#> 8  taxon_079  1.4985203 0.2134934      0.877
#> 4  taxon_056 -0.9506282 0.1756965      0.874
#> 7  taxon_092 -0.7868107 0.1693989      0.588
#> 14 taxon_031 -0.6659189 0.1708321      0.313
#> 11 taxon_118 -0.6621668 0.1618355      0.295
#> 6  taxon_121 -0.6638008 0.1401492      0.271
#> 21 taxon_003 -0.5954691 0.1850499      0.203
#> 17 taxon_146 -0.5688236 0.1659319      0.138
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
#> 149 taxon_150       -2.658668     -1.2891769 0.5663275 Both negative 1.0000000
#> 59  taxon_060       -2.804036     -1.3549577 0.7555224 Both negative 1.0000000
#> 55  taxon_056       -2.392280     -1.2012826 0.7221846 Both negative 1.0000000
#> 78  taxon_079        2.502110      1.2478659 0.7904740 Both positive 0.9999999
#> 91  taxon_092       -2.002864     -1.0374651 0.6974958 Both negative 0.9999999
#> 145 taxon_146       -1.835704     -0.8194780 0.6869809 Both negative 0.9999990
#> 120 taxon_121       -1.787906     -0.9144552 0.6463397 Both negative 0.9999984
#> 122 taxon_123       -1.663942     -0.8426891 0.6286380 Both negative 0.9999983
#> 30  taxon_031       -1.656322     -0.9165733 0.6932536 Both negative 0.9999931
#> 98  taxon_099       -1.466640     -0.8324164 0.6225602 Both negative 0.9999920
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
#> 59  taxon_060 score 0.1911078 -1.2444092 -0.05100187 -1.1043033 0.2506544
#> 149 taxon_150 score 0.1911078 -1.1780917 -0.05153862 -1.0385226 0.2506544
#> 78  taxon_079 score 0.1911078  1.1762810  0.13113154  1.4985203 0.2506544
#> 55  taxon_056 score 0.1911078 -1.0565643 -0.08517166 -0.9506282 0.2506544
#> 91  taxon_092 score 0.1911078 -0.8789107 -0.09900776 -0.7868107 0.2506544
#> 145 taxon_146 score 0.1911078 -0.8026513  0.04271988 -0.5688236 0.2506544
#> 120 taxon_121 score 0.1911078 -0.7808458 -0.07406273 -0.6638008 0.2506544
#> 117 taxon_118 score 0.1911078 -0.7368432 -0.11643131 -0.6621668 0.2506544
#> 122 taxon_123 score 0.1911078 -0.7242929 -0.05884964 -0.5920348 0.2506544
#> 30  taxon_031 score 0.1911078 -0.7208167 -0.13620994 -0.6659189 0.2506544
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
#> 60    0 prevalence -1.850768 -3.522716 -0.17881948 1.501905e-02
#> 11    I  abundance -1.062338 -1.320737 -0.80394028 3.761720e-14
#> 57    I prevalence -1.850768 -3.522716 -0.17881948 1.501905e-02
#> 12   II  abundance -1.065668 -1.296430 -0.83490478 3.651493e-19
#> 53   II prevalence -1.696042 -3.300926 -0.09115761 1.916584e-02
#> 13   IV  abundance -1.038523 -1.251631 -0.82541407 1.604920e-18
#> 2    IV prevalence -2.658668 -3.391557 -1.92577874 5.799177e-13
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
