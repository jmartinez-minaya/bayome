# Joint two-part model: prevalence and abundance of all features in one INLA
# fit.
#
# For feature j, sample i, exposure columns k (model-matrix columns of the
# exposure variable) and adjustment columns l (all other covariates):
#   prevalence  logit P(present_ij) = a_j^P + sum_k x_ik (mu_k^P + u_jk^P)
#                                     + sum_l z_il g_jl^P + random effects^P
#   abundance   log2 y_ij ~ N(a_j^A + sum_k x_ik (mu_k^A + lambda_k u_jk^P + e_jk)
#                             + sum_l z_il g_jl^A + random effects^A, sigma2_j)
#                                                                (present only)
# with
#   u_jk^P ~ N(0, fixed_sd_prevalence^2)   never pooled
#   e_jk                                   fixed N(0, adjustment_sd_abundance^2)
#                                          prior, or
#                                          pooled: N(0, 1 / tau_k), PC prior
#                                          on tau_k (`random` of bm_prior());
#                                          in type IV, N(0, 1 / tau0_k) for
#                                          features without a prevalence part
#   lambda_k                               0, or estimated with a N(0, 1)
#                                          prior (INLA `copy` of u_jk^P)
#   g_jl                                   fixed N(0, adjustment_sd_<part>^2)
#                                          prior, or
#                                          pooled, in each part separately:
#                                          m_l + h_jl, h_jl ~ N(0, 1 / tau_l)
#   sigma2_j                               "vb" updates: each feature's own
#                                          variance, or moderated with a common
#                                          Inv-chi2(d0, s0^2) prior, fixed by
#                                          bm_prior(residual = ) or estimated
#                                          from all features as in limma
#
# Model types (`model_type`). Types 0 to IV are nested, each adding one way of
# sharing information across features to the previous one:
#   "0"    nothing shared (MaAsLin3's model); each feature's own residual
#          variance (d0 = 0; the t correction uses nu_j = n_j - p)
#   "I"    + residual variances moderated across features
#   "II"   + adjustment effects pooled
#   "III"  + exposure deviations e_jk pooled
#   "IV"   + the prevalence-abundance link lambda_k (default)
#   "V"    type II + lambda_k, without pooling e_jk
# Types III and V are kept for ablation studies.
#
# Random effects of the formula (e.g. (1 | subject)) get one copy per part,
# replicated per feature with shared variances. The two parts are separated
# with zero weights (INLA crashed with NA indices). Features without both
# presences and absences only enter the abundance part, and features with
# too few non-zero samples only the prevalence part; for the former the
# lambda link is switched off.
#
# The residual variances are fixed in each INLA fit and updated between fits
# ("vb"); with residual_t, the abundance effects get a t correction for their
# uncertainty (gaussian.R). Under median comparison, effects are compared
# with the mean of the central features, a robust, median-like reference
# (gaussian.R). All summaries are computed exactly from INLA's Gaussian
# approximation of the latent field, without sampling.

.bm_model_types <- c("0", "I", "II", "III", "IV", "V")

# What each model type shares: moderated residual variances, pooled
# adjustment effects, pooled exposure deviations and lambda.
.bm_model_flags <- data.frame(
  row.names = .bm_model_types,
  moderate = c(FALSE, TRUE,  TRUE,  TRUE,  TRUE,  TRUE),
  pool_adj = c(FALSE, FALSE, TRUE,  TRUE,  TRUE,  TRUE),
  pool_exp = c(FALSE, FALSE, FALSE, TRUE,  TRUE,  FALSE),
  link     = c(FALSE, FALSE, FALSE, FALSE, TRUE,  TRUE))

# Fits the joint model. `features`: transformed abundances (NA = absent);
# `ok_prev`, `ok_abun`: features that enter each part; `compare` and
# `threshold`: median comparison per part; `control`: INLA and "vb" settings.
# Returns the results rows, the INLA fit and lambda (NULL without the link).
.bm_fit_joint <- function(features, ok_prev, ok_abun, model, design, prior,
                          model_type, exposure_cols, compare, threshold,
                          subtract_median, control) {
  flags <- .bm_model_flags[model_type, ]
  moderate <- flags$moderate
  pool_adj <- flags$pool_adj
  pool_exp <- flags$pool_exp
  estimate_link <- flags$link
  keep <- ok_prev | ok_abun
  feats <- colnames(features)[keep]
  ok_prev <- ok_prev[keep]
  ok_abun <- ok_abun[keep]
  Y <- as.matrix(features[, feats, drop = FALSE])
  X <- design$X
  n <- nrow(Y)
  J <- length(feats)
  data <- model$data
  coef_cols <- setdiff(colnames(X), "(Intercept)")
  safe <- make.unique(gsub("[^A-Za-z0-9_]", "_", coef_cols))
  K <- length(coef_cols)
  is_exp <- coef_cols %in% exposure_cols

  # Long format. Prevalence: every sample of features with presences and
  # absences. Abundance: present samples of features with enough of them.
  pj <- which(ok_prev)
  prev <- data.frame(i = rep(seq_len(n), length(pj)), j = rep(pj, each = n))
  prev$y <- as.numeric(!is.na(Y[cbind(prev$i, prev$j)]))
  obs <- which(!is.na(Y), arr.ind = TRUE)
  obs <- obs[ok_abun[obs[, 2]], , drop = FALSE]
  abun <- data.frame(i = obs[, 1], j = obs[, 2], y = Y[obs])
  NP <- nrow(prev)
  NA_ <- nrow(abun)
  N <- NP + NA_
  rows <- rbind(prev, abun)
  isA <- c(rep(0, NP), rep(1, NA_))
  isP <- 1 - isA
  resp <- matrix(NA_real_, N, 2)
  resp[seq_len(NP), 1] <- prev$y
  resp[NP + seq_len(NA_), 2] <- abun$y

  stack <- list(Y = resp,
                itP = rows$j, witP = isP, itA = rows$j, witA = isA,
                .bm_rep = rows$j)
  hyper <- prior$hyper
  hyper$between <- prior$hyper$random
  hyper$prev <- list(prec = list(initial = log(prior$fixed$prevalence), fixed = TRUE))
  hyper$beta <- list(beta = list(prior = "normal", param = c(0, 1)))
  # Unpooled per-feature effects: one fixed prior per part (log-odds and log2
  # scales differ).
  hyper$adjP <- list(prec = list(initial = log(prior$fixed$adjustment_prevalence),
                                 fixed = TRUE))
  hyper$adjA <- list(prec = list(initial = log(prior$fixed$adjustment_abundance),
                                 fixed = TRUE))
  # Intercepts: one per feature and part (iid with a fixed precision), and no
  # common intercept, which would not be identified next to them. Abundance
  # intercepts are free (very small precision, `strata_log_prec`);
  # prevalence intercepts get a weakly informative N(0,
  # intercept_sd_prevalence^2) prior, which keeps quasi-separated features
  # finite.
  rhs <- c("-1",
           sprintf(paste("f(itP, witP, model = \"iid\", n = %d,",
                         "hyper = .bm_hyper$intercept_prevalence)"), J),
           sprintf("f(itA, witA, model = \"iid\", n = %d, hyper = .bm_hyper$strata)", J))
  prec <- list()
  link_on <- ok_prev[rows$j]
  # Type IV: features without a prevalence part have no copy lambda u^P, so
  # all the variation of their abundance effects across features is in
  # e_jk. With one tau_k for all features it would be estimated mostly from
  # the features with the link, where lambda u^P explains most of the
  # variation, and it would shrink the others towards mu^A too. Their
  # deviations get their own pooled precision tau0_k (eA0).
  split_e <- pool_exp && estimate_link && any(ok_abun & ok_prev) && any(ok_abun & !ok_prev)
  for (k in seq_len(K)) {
    x <- X[rows$i, coef_cols[k]]
    s <- safe[k]
    if (!is_exp[k]) {
      # Adjustment covariate: one effect per feature and part, with a fixed
      # prior or (pool_adj) pooled across features around a common mean.
      stack[[paste0("gP_", s)]] <- rows$j
      stack[[paste0("wgP_", s)]] <- x * isP
      stack[[paste0("gA_", s)]] <- rows$j
      stack[[paste0("wgA_", s)]] <- x * isA
      rhs <- c(rhs,
               sprintf("f(gP_%s, wgP_%s, model = \"iid\", n = %d, hyper = .bm_hyper$%s)",
                       s, s, J, if (pool_adj) "between" else "adjP"),
               sprintf("f(gA_%s, wgA_%s, model = \"iid\", n = %d, hyper = .bm_hyper$%s)",
                       s, s, J, if (pool_adj) "between" else "adjA"))
      if (pool_adj) {
        stack[[paste0("mgP_", s)]] <- x * isP
        stack[[paste0("mgA_", s)]] <- x * isA
        prec[[paste0("mgP_", s)]] <- prior$fixed$prevalence
        prec[[paste0("mgA_", s)]] <- prior$fixed$abundance
        rhs <- c(rhs, paste0("mgP_", s), paste0("mgA_", s))
      }
      next
    }
    stack[[paste0("muP_", s)]] <- x * isP
    stack[[paste0("muA_", s)]] <- x * isA
    stack[[paste0("dP_", s)]] <- rows$j
    stack[[paste0("wdP_", s)]] <- x * isP
    stack[[paste0("eA_", s)]] <- rows$j
    stack[[paste0("weA_", s)]] <- x * isA * (if (split_e) link_on else 1)
    prec[[paste0("muP_", s)]] <- prior$fixed$prevalence
    prec[[paste0("muA_", s)]] <- prior$fixed$abundance
    rhs <- c(rhs, paste0("muP_", s), paste0("muA_", s),
             sprintf("f(dP_%s, wdP_%s, model = \"iid\", n = %d, hyper = .bm_hyper$prev)",
                     s, s, J),
             sprintf("f(eA_%s, weA_%s, model = \"iid\", n = %d, hyper = .bm_hyper$%s)",
                     s, s, J, if (pool_exp) "between" else "adjA"))
    if (split_e) {
      stack[[paste0("eA0_", s)]] <- rows$j
      stack[[paste0("weA0_", s)]] <- x * isA * (!link_on)
      rhs <- c(rhs, sprintf("f(eA0_%s, weA0_%s, model = \"iid\", n = %d, hyper = .bm_hyper$between)",
                            s, s, J))
    }
    if (estimate_link) {
      # lambda_k * u_jk^P in the abundance part: INLA copy of the prevalence
      # effect. Without it lambda_k = 0 and the two parts are fitted together
      # but do not share their effects.
      stack[[paste0("dPc_", s)]] <- rows$j
      stack[[paste0("wdPc_", s)]] <- x * isA * link_on
      rhs <- c(rhs, sprintf(paste("f(dPc_%s, wdPc_%s, copy = \"dP_%s\", fixed = FALSE,",
                                  "hyper = .bm_hyper$beta)"), s, s, s))
    }
  }

  # Formula random effects and strata: one term per part, replicated per
  # feature, separated by zero weights.
  ft <- model$terms[!is.na(model$terms$index), , drop = FALSE]
  for (t in seq_len(nrow(ft))) {
    idx <- ft$index[t]
    w <- if (is.na(ft$weights[t])) rep(1, N) else data[[ft$weights[t]]][rows$i]
    for (part in c("P", "A")) {
      nm <- paste0(idx, "_", part)
      stack[[nm]] <- data[[idx]][rows$i]
      stack[[paste0("w", nm)]] <- w * if (part == "P") isP else isA
      rhs <- c(rhs, sprintf("f(%s, w%s, %s, replicate = .bm_rep, hyper = .bm_hyper$%s)",
                            nm, nm, ft$f_args[t], ft$hyper[t]))
    }
  }

  formula <- stats::as.formula(paste("Y ~", paste(rhs, collapse = " + ")),
                               env = .bm_formula_env(list(hyper = hyper)))
  stack$.bm_ntrials <- rep(1, N)
  n_j <- tabulate(abun$j, nbins = J)
  ctrl_family <- list(list(), list(hyper = list(prec = list(initial = 0, fixed = TRUE))))
  # One INLA fit, with the summaries of the linear predictor (used by the
  # "vb" updates and by bm_criteria()). `theta`: hyperparameter mode of the
  # previous fit, used as a warm start.
  # `control$inla_args`: the user's extra arguments for INLA::inla().
  run <- function(prec_j, config = FALSE, strategy = control$int_strategy,
                  theta = NULL) {
    stack$.bm_scale <- c(rep(1, NP), prec_j[abun$j])
    args <- list(formula = formula, data = stack, family = c("binomial", "gaussian"),
                 control.family = ctrl_family,
                 control.fixed = list(mean = 0, prec = prec),
                 control.predictor = list(compute = TRUE),
                 control.compute = list(config = config, return.marginals = FALSE,
                                        return.marginals.predictor = FALSE),
                 control.inla = list(int.strategy = strategy),
                 control.mode = if (is.null(theta)) list() else
                   list(theta = theta, restart = TRUE),
                 num.threads = control$num.threads, verbose = FALSE)
    .bm_call_inla(.bm_merge_inla_args(args, control$inla_args))
  }

  # Residual variances: "vb". Every fit uses the hyperparameter mode only
  # ("eb"), unless the user asks the final fit to integrate over the
  # hyperparameters (int_strategy = "ccd" or "grid"). With many features the
  # hyperparameters are well estimated and integrating over them changes the
  # results little but costs a fit per integration point.
  final_strategy <- if (control$int_strategy == "auto") "eb" else control$int_strategy
  # With "eb" for the final fit too, the vb fits keep their configurations
  # (config = TRUE) and, once the variances have converged, the last vb fit
  # is the final fit: refitting with variances that changed by less than
  # vb_tol would give the same model.
  reuse <- final_strategy == "eb"
  prec_j <- 1 / .bm_initial_variances(abun$y, X[abun$i, , drop = FALSE], abun$j, J,
                                      prior$residual)
  vb_iter <- 0
  theta <- NULL
  seconds <- numeric()
  changes <- numeric()
  last_step <- NULL
  say <- control$say
  say_detail <- control$say_detail
  t_start <- Sys.time()
  n_hyper <- (pool_exp + split_e + estimate_link) * sum(is_exp) +
    2 * pool_adj * sum(!is_exp) + 2 * sum(ft$hyper != "strata")
  say(sprintf(paste("  Model type %s: %d INLA hyperparameters (exposure: %s; adjustment: %s;",
                    "plus random effects); residual variances by \"vb\"%s, stopping when",
                    "they change less than %g%%."),
              model_type, n_hyper,
              paste0(if (split_e) {
                       "tau, tau0 (features without a prevalence part)"
                     } else if (pool_exp) "tau" else "not pooled",
                     if (estimate_link) ", lambda" else ""),
              if (pool_adj) "pooled, one tau per column and part" else "not pooled",
              if (moderate) ", moderated" else ", one per feature",
              100 * control$vb_tol))
  repeat {
    vb_iter <- vb_iter + 1
    t0 <- Sys.time()
    prec_fit <- prec_j
    fit <- run(prec_j, config = reuse, strategy = "eb", theta = theta)
    seconds[vb_iter] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    theta <- fit$mode$theta
    lp <- fit$summary.linear.predictor[NP + seq_len(NA_), ]
    ss <- as.vector(tapply((abun$y - lp$mean)^2 + lp$sd^2,
                           factor(abun$j, levels = seq_len(J)), sum))
    has <- n_j > 0
    new <- prec_j
    if (moderate) {
      mom <- .bm_moderate_variances(ss[has] / n_j[has], n_j[has], prior$residual)
      new[has] <- if (is.finite(mom$d0)) {
        (mom$d0 + n_j[has]) / (mom$d0 * mom$s02 + ss[has])
      } else {
        1 / mom$s02
      }
    } else {
      # model type 0: each feature's own variance, E[1 / sigma_j^2] = n_j / SS_j
      mom <- list(d0 = 0, s02 = NA_real_)
      new[has] <- n_j[has] / ss[has]
    }
    change <- max(abs(new[has] / prec_j[has] - 1))
    changes[vb_iter] <- change
    # The updates converge linearly, each step a near-constant fraction r of
    # the previous one; extrapolating the remaining steps (Aitken), on the log
    # scale, saves iterations. Skipped once converged.
    step <- log(new[has]) - log(prec_j[has])
    if (!is.null(last_step) && change >= control$vb_tol) {
      r <- sqrt(sum(step^2) / sum(last_step^2))
      if (is.finite(r) && r > 0 && r < 0.9) {
        r <- min(r, 0.8)
        new[has] <- exp(log(new[has]) + r / (1 - r) * step)
      }
    }
    last_step <- step
    prec_j <- new
    say_detail(sprintf(
      "  vb iteration %d: largest change in the residual variances %.1f%% (%.0f s)",
      vb_iter, 100 * change, seconds[vb_iter]))
    if (change < control$vb_tol || vb_iter >= control$vb_max_iter) break
  }
  if (change >= control$vb_tol) {
    say(sprintf("  vb stopped after %d iterations without reaching the tolerance.",
                vb_iter))
  } else {
    say(sprintf("  Residual variances converged after %d vb iterations (%.0f s).",
                vb_iter, sum(seconds)))
  }
  if (reuse && change < control$vb_tol) {
    # The last vb fit is the final fit, with the variances it used.
    prec_j <- prec_fit
    seconds <- c(seconds, final = 0)
    say_detail(paste("  The last vb fit is the final fit.",
                     "Computing the posterior summaries..."))
  } else {
    say(sprintf("  Final fit (int_strategy = \"%s\")...", final_strategy))
    t0 <- Sys.time()
    # (the linear predictor is kept for bm_criteria())
    fit <- run(prec_j, config = TRUE, strategy = final_strategy, theta = theta)
    seconds <- c(seconds, final = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    say(sprintf("  Final fit done (%.0f s). Computing the posterior summaries...",
                seconds[["final"]]))
  }
  # t correction of the residual variances (gaussian.R): the abundance effects
  # of feature j get nu_j = d0 + n_j degrees of freedom, those of
  # q(sigma_j^2). No correction with d0 = Inf (all variances equal) or
  # residual_t = FALSE.
  # Model type 0 (no moderation): nu_j = n_j - p, the residual degrees of
  # freedom of a least-squares fit with the p columns of the design, as in
  # a per-feature linear model (bayome() gives these features at least
  # p + 3 non-zero samples, so nu_j > 2).
  df_abun <- if (isFALSE(control$residual_t)) {
    rep(Inf, J)
  } else if (!moderate) {
    ifelse(n_j > 0, pmax(n_j - ncol(X), 3), Inf)
  } else if (is.finite(mom$d0)) {
    mom$d0 + n_j
  } else {
    rep(Inf, J)
  }
  attr(fit, "bm_residual_variance") <- stats::setNames(1 / prec_j, feats)
  # The observations, in the order of the linear predictor, for bm_criteria():
  # the response (presence or log2 abundance) and, for abundance, the
  # precision the fit used.
  attr(fit, "bm_obs") <- data.frame(
    part = rep(.bm_parts, c(NP, NA_)), feature = feats[rows$j],
    y = c(prev$y, abun$y), prec = c(rep(NA_real_, NP), prec_j[abun$j]),
    stringsAsFactors = FALSE)
  attr(fit, "bm_vb") <- list(iterations = vb_iter, last_change = change,
                             changes = changes, d0 = mom$d0, s02 = mom$s02,
                             df = stats::setNames(df_abun, feats), seconds = seconds,
                             model_type = model_type)

  # Effects as linear combinations of the latent field (see gaussian.R):
  #   exposure    beta^P_j = mu^P + u^P_j
  #               beta^A_j = mu^A + lambda u^P_j + e_j, where lambda u^P_j is
  #               INLA's copy of u^P_j (dPc), used only for the features in
  #               the prevalence part;
  #   adjustment  beta_j = g_j, one per part (m + h_j when pooled, model
  #               types II-V).
  # Means, sds, intervals and P(> 0) are exact under INLA's Gaussian
  # approximation, also under median comparison (gaussian.R).
  # Abundance effects get the t correction for the uncertainty of sigma_j^2,
  # applied only to the part that depends on it: mu^A + e_j (exposure) or g_j
  # (adjustment), not the prevalence copy lambda u^P_j.
  g <- .bm_latent_gaussian(fit)
  # (model type 0 without random effects has no hyperparameters)
  n_theta <- length(g$configs[[1]]$theta)
  theta_w <- numeric()
  if (n_theta > 0) {
    tw <- vapply(g$configs, function(z) as.numeric(z$theta), numeric(n_theta))
    theta_w <- if (is.matrix(tw)) as.numeric(tw %*% g$weights) else sum(tw * g$weights)
  }
  theta_names <- names(g$configs[[1]]$theta)
  info <- design$coef_info
  info <- info[info$column != "(Intercept)", , drop = FALSE]
  N_nz <- colSums(!is.na(Y))
  out <- list()
  lambda <- NULL
  if (estimate_link) {
    # Posterior mean over the hyperparameter configurations (with "eb", the
    # mode). The copy's beta has the identity internal scale.
    lambda <- vapply(safe[is_exp], function(s) {
      theta_w[grep(paste0("for dPc_", s, "$"), theta_names)][1]
    }, numeric(1))
    names(lambda) <- coef_cols[is_exp]
  }
  # Posterior of each lambda_k: INLA's marginal of the copy's beta (also
  # with "eb"), kept for bm_plot_lambda() without saving the whole fit.
  lambda_posterior <- NULL
  if (estimate_link && !is.null(fit$marginals.hyperpar)) {
    hp <- names(fit$marginals.hyperpar)
    lambda_posterior <- lapply(safe[is_exp], function(s) {
      i <- grep(paste0("for dPc_", s, "$"), hp)[1]
      m <- fit$marginals.hyperpar[[i]]
      list(marginal = m, summary = fit$summary.hyperpar[hp[i], , drop = FALSE],
           prob_positive = 1 - INLA::inla.pmarginal(0, m))
    })
    names(lambda_posterior) <- coef_cols[is_exp]
  }
  joint <- list()
  decomposition <- list()
  for (k in seq_len(K)) {
    s <- safe[k]
    W_delta <- list()
    for (part in .bm_parts) {
      take <- if (part == "prevalence") ok_prev else ok_abun
      if (!any(take)) next
      jj <- which(take)
      terms <- if (!is_exp[k]) {
        p1 <- if (part == "prevalence") "P_" else "A_"
        c(if (pool_adj) list(list(tag = paste0("mg", p1, s), index = 1)),
          list(list(tag = paste0("g", p1, s), index = jj)))
      } else if (part == "prevalence") {
        list(list(tag = paste0("muP_", s), index = 1),
             list(tag = paste0("dP_", s), index = jj))
      } else {
        # e_jk: eA, or with split_e eA for the features with a prevalence
        # part and eA0 for the others
        e_terms <- if (split_e) {
          list(list(tag = paste0("eA_", s), index = jj, weight = as.numeric(ok_prev[jj])),
               list(tag = paste0("eA0_", s), index = jj, weight = as.numeric(!ok_prev[jj])))
        } else {
          list(list(tag = paste0("eA_", s), index = jj))
        }
        c(list(list(tag = paste0("muA_", s), index = 1)), e_terms,
          if (estimate_link) list(list(tag = paste0("dPc_", s), index = jj,
                                       weight = as.numeric(ok_prev[jj]))))
      }
      # exposure abundance terms: mu^A, the e terms, then the copy (if any)
      n_e <- if (is_exp[k] && part == "abundance") length(terms) - 1 - estimate_link else 0
      W <- .bm_lincombs(g, length(jj), terms)
      df <- Inf
      W_scaled <- NULL
      if (part == "abundance") {
        df <- df_abun[jj]
        # without the prevalence copy (the last term, when present)
        if (is_exp[k] && estimate_link) {
          W_scaled <- .bm_lincombs(g, length(jj), terms[seq_len(1 + n_e)])
        }
      }
      st <- .bm_coef_results(g, W, compare[[part]], subtract_median,
                             threshold = threshold[[part]], df = df, W_scaled = W_scaled,
                             central_share = control$central_share)
      out[[length(out) + 1]] <- data.frame(
        feature = feats[take], metadata = info$metadata[k], value = info$value[k],
        name = info$name[k], st[, c("coef", "stderr", "lower_95", "upper_95",
                                    "prob_positive", "lfsr")],
        error = NA_character_, model = part, N = n,
        N_not_zero = N_nz[take], null_hypothesis = st$null_hypothesis,
        stringsAsFactors = FALSE, row.names = NULL)
      W_delta[[part]] <- attr(st, "W_delta")
      colnames(W_delta[[part]]) <- feats[take]
      if (is_exp[k] && part == "abundance") {
        # Decomposition of the abundance effect, beta^A = mu^A + lambda u^P
        # + e: the posterior mean of each term (the copy is 0 without the
        # link or for features without a prevalence part).
        term_mean <- function(tt) {
          if (!length(tt)) return(rep(0, length(jj)))
          mo <- .bm_lincomb_moments(g, .bm_lincombs(g, length(jj), tt))
          as.numeric(mo$mean %*% g$weights)
        }
        decomposition[[length(decomposition) + 1]] <- data.frame(
          feature = feats[take], name = info$name[k],
          common = term_mean(terms[1]),
          shared = term_mean(if (estimate_link) terms[2 + n_e]),
          specific = term_mean(terms[1 + seq_len(n_e)]), total = st$coef,
          reference = st$null_hypothesis, stringsAsFactors = FALSE, row.names = NULL)
      }
    }
    # Joint posterior of the prevalence and abundance effects (relative to
    # their references) of the exposure, for the features with both parts:
    # with the link they are correlated through the shared u^P.
    both <- feats[ok_prev & ok_abun]
    if (is_exp[k] && length(both)) {
      jm <- .bm_joint_moments(g, W_delta$prevalence[, both, drop = FALSE],
                              W_delta$abundance[, both, drop = FALSE])
      qp <- .bm_quadrant_probs(jm$mean_a, jm$mean_b, jm$sd_a, jm$sd_b, jm$cor)
      joint[[length(joint) + 1]] <- data.frame(
        feature = both, name = info$name[k],
        mean_prevalence = jm$mean_a, mean_abundance = jm$mean_b,
        sd_prevalence = jm$sd_a, sd_abundance = jm$sd_b, cor = jm$cor, qp,
        stringsAsFactors = FALSE, row.names = NULL)
    }
  }
  joint <- if (length(joint)) do.call(rbind, joint) else NULL
  decomposition <- if (length(decomposition)) do.call(rbind, decomposition) else NULL
  attr(fit, "bm_lambda") <- lambda
  say(sprintf("  Joint model done in %.1f minutes.",
              as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  list(results = do.call(rbind, out), fit = fit, lambda = lambda, joint = joint,
       lambda_posterior = lambda_posterior, decomposition = decomposition)
}

# Starting values for the residual variances of the "vb" updates: for each
# feature, the residual variance of a least-squares fit of its abundance on
# the fixed effects, moderated towards a common value as in limma (features
# with too few samples get the common value). Random effects are ignored,
# so the values are somewhat too large, but much closer than one global
# variance, which also absorbs the differences between feature means. With
# a fixed prior (`residual` from bm_prior()), that prior is used instead.
.bm_initial_variances <- function(y, X, j, J, residual = NULL) {
  s2 <- rep(NA_real_, J)
  d <- rep(0, J)
  for (k in seq_len(J)) {
    i <- which(j == k)
    if (length(i) < 2) next
    q <- qr(X[i, , drop = FALSE])
    d[k] <- length(i) - q$rank
    if (d[k] > 0) s2[k] <- sum(qr.resid(q, y[i])^2) / d[k]
  }
  ok <- is.finite(s2) & s2 > 0 & d > 0
  if (!any(ok)) {
    return(rep(if (is.null(residual)) stats::var(y) else residual[[2]], J))
  }
  mom <- .bm_moderate_variances(s2[ok], d[ok], residual)
  out <- rep(mom$s02, J)
  if (is.finite(mom$d0)) {
    out[ok] <- (mom$d0 * mom$s02 + d[ok] * s2[ok]) / (mom$d0 + d[ok])
  }
  out
}

# Common scaled-Inv-chi2(d0, s0^2) prior for variances s2 with degrees of
# freedom d. With `fixed` = c(d0, s0_2) (from bm_prior(residual = )), that
# prior is returned as is. Otherwise it is estimated by the method of moments
# (limma's fitFDist, without the robust and trend options); d0 = Inf means
# all variances are equal.
.bm_moderate_variances <- function(s2, d, fixed = NULL) {
  if (!is.null(fixed)) return(list(d0 = fixed[[1]], s02 = fixed[[2]]))
  ok <- is.finite(s2) & s2 > 0 & d > 0
  s2 <- s2[ok]
  d <- d[ok]
  e <- log(s2) - digamma(d / 2) + log(d / 2)
  extra <- stats::var(e) - mean(trigamma(d / 2))   # = trigamma(d0 / 2)
  if (!is.finite(extra) || extra <= 0) {
    return(list(d0 = Inf, s02 = exp(mean(e))))
  }
  # Inverse of trigamma by Newton's method (as in limma::trigammaInverse).
  y <- 0.5 + 1 / extra
  for (i in seq_len(50)) {
    tri <- trigamma(y)
    step <- tri * (1 - tri / extra) / psigamma(y, deriv = 2)
    y <- y + step
    if (-step / y < 1e-8) break
  }
  d0 <- 2 * y
  list(d0 = d0, s02 = exp(mean(e) + digamma(d0 / 2) - log(d0 / 2)))
}
