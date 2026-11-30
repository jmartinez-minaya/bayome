# Joint two-part model (shrinkage = "joint"): prevalence and abundance of all
# features in one INLA fit, with the abundance effects linked to the
# prevalence effects.
#
# For feature j, sample i, exposure columns k (model-matrix columns of the
# exposure variable) and adjustment columns l (all other covariates):
#   prevalence  logit P(present_ij) = a_j^P + sum_k x_ik (mu_k^P + u_jk^P)
#                                     + sum_l z_il g_jl^P + random effects^P
#   abundance   log2 y_ij ~ N(a_j^A + sum_k x_ik (mu_k^A + lambda_k u_jk^P + e_jk)
#                             + sum_l z_il g_jl^A + random effects^A, sigma2_j)
#                                                                (present only)
# with
#   u_jk^P ~ N(0, 1 / prec_prev)   fixed, weakly informative: no pooling
#   e_jk   ~ N(0, 1 / tau_k)       pooled across features (PC prior on tau_k);
#                                  with effect_prior = "t", a Student t with
#                                  bm_prior(effect_df = ) degrees of freedom
#                                  (see below)
#   lambda_k                       one per exposure column, N(0, 1) prior
#                                  (INLA `copy` of the prevalence effect);
#                                  fixed at 0 with joint_link = "none"
#   g_jl   ~ N(0, 1 / prec_adj)    adjustment effects, one per feature and
#                                  part, fixed prior: no pooling, no link and
#                                  no hyperparameters
#   sigma2_j                       "vb" updates with a common Inv-chi2(d0, s0^2)
#                                  prior: fixed by bm_prior(residual = ) or,
#                                  by default, estimated from all features;
#                                  with residual_t, the abundance effects get
#                                  a t correction for its uncertainty
# Hyperparameters: lambda_k and tau_k per exposure column, plus the
# variances of the formula's random effects.
# Random effects of the formula (e.g. (1 | subject)) get one copy per part,
# replicated per feature with shared variances. The two parts are separated
# with zero weights (INLA crashed with NA indices). Features without both
# presences and absences only enter the abundance part, and features with
# too few non-zero samples only the prevalence part; for the former the
# lambda link is switched off.
#
# Under median comparison, effects are compared with their median over
# features, computed on joint draws from INLA's Gaussian approximation of
# the latent field (gaussian.R); all other summaries are computed exactly
# from that approximation, without sampling.
#
# effect_prior = "t": heavy-tailed prior on the abundance deviations e_jk.
# A normal prior shrinks every feature by the same amount, and with sparse
# effects (a few large ones among many nulls) tau_k is set by the nulls and
# the true effects are shrunk towards 0. The Student t keeps the shrinkage of
# the nulls and lets large effects through. It is not Gaussian, so it is
# written as a scale mixture,
#   e_jk | omega_jk ~ N(0, omega_jk / tau_k),  omega_jk ~ Inv-Gamma(nu/2, nu/2),
# which is Gaussian given omega. As for the residual variances, INLA fits the
# model with the omega fixed (model "generic0" with precision tau_k * C_k,
# C_k = diag(w_jk), w_jk = E[1 / omega_jk]; all w = 1 is the normal prior),
# and each omega gets a mean-field update in closed form,
#   q(omega_jk) = Inv-Gamma((nu + 1) / 2, (nu + tau_k E[e_jk^2]) / 2),
#   w_jk = E[1 / omega_jk] = (nu + 1) / (nu + tau_k E[e_jk^2]),
# within the same "vb" loop. The uncertainty of omega is not carried into
# the effects (they are Gaussian given w), so with few non-zero samples the
# intervals of large effects can be too narrow.

.bm_fit_joint <- function(features, ok_prev, ok_abun, model, design_full, prior,
                          compare, subtract_median, control, n_draws = 1000,
                          exposure_cols = NULL, estimate_link = TRUE) {
  if (any(model$terms$type == "ordered")) {
    stop("ordered() is not supported yet with shrinkage = \"joint\".", call. = FALSE)
  }
  keep <- ok_prev | ok_abun
  feats <- colnames(features)[keep]
  ok_prev <- ok_prev[keep]
  ok_abun <- ok_abun[keep]
  Y <- as.matrix(features[, feats, drop = FALSE])
  X <- design_full$X
  n <- nrow(Y)
  J <- length(feats)
  data <- model$data
  coef_cols <- setdiff(colnames(X), "(Intercept)")
  safe <- make.unique(gsub("[^A-Za-z0-9_]", "_", coef_cols))
  K <- length(coef_cols)
  if (!K) stop("The joint model needs at least one covariate.", call. = FALSE)
  if (is.null(exposure_cols)) exposure_cols <- coef_cols
  is_exp <- coef_cols %in% exposure_cols
  if (!any(is_exp)) stop("No model column belongs to the exposure.", call. = FALSE)
  # Prior of the abundance deviations e_jk (see the header)
  effect_t <- identical(control$effect_prior, "t")
  effect_df <- if (is.null(prior$effect_df)) 3 else prior$effect_df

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
  adj_prec <- if (is.null(prior$fixed$adjustment)) 1 / 2.5^2 else prior$fixed$adjustment
  hyper$adj <- list(prec = list(initial = log(adj_prec), fixed = TRUE))
  # Intercepts: one free intercept per feature and part (iid with a fixed,
  # very small precision), and no common intercept, which would not be
  # identified next to them.
  rhs <- c("-1",
           sprintf("f(itP, witP, model = \"iid\", n = %d, hyper = .bm_hyper$strata)", J),
           sprintf("f(itA, witA, model = \"iid\", n = %d, hyper = .bm_hyper$strata)", J))
  prec <- list()
  link_on <- ok_prev[rows$j]
  for (k in seq_len(K)) {
    x <- X[rows$i, coef_cols[k]]
    s <- safe[k]
    if (!is_exp[k]) {
      # Adjustment covariate: one effect per feature and part, fixed prior.
      stack[[paste0("gP_", s)]] <- rows$j
      stack[[paste0("wgP_", s)]] <- x * isP
      stack[[paste0("gA_", s)]] <- rows$j
      stack[[paste0("wgA_", s)]] <- x * isA
      rhs <- c(rhs,
               sprintf("f(gP_%s, wgP_%s, model = \"iid\", n = %d, hyper = .bm_hyper$adj)",
                       s, s, J),
               sprintf("f(gA_%s, wgA_%s, model = \"iid\", n = %d, hyper = .bm_hyper$adj)",
                       s, s, J))
      next
    }
    stack[[paste0("muP_", s)]] <- x * isP
    stack[[paste0("muA_", s)]] <- x * isA
    stack[[paste0("dP_", s)]] <- rows$j
    stack[[paste0("wdP_", s)]] <- x * isP
    stack[[paste0("eA_", s)]] <- rows$j
    stack[[paste0("weA_", s)]] <- x * isA
    prec[[paste0("muP_", s)]] <- prior$fixed$prevalence
    prec[[paste0("muA_", s)]] <- prior$fixed$abundance
    rhs <- c(rhs, paste0("muP_", s), paste0("muA_", s),
             sprintf("f(dP_%s, wdP_%s, model = \"iid\", n = %d, hyper = .bm_hyper$prev)",
                     s, s, J),
             if (effect_t) {
               # precision tau_k * diag(w_jk); .bm_C is updated before every fit
               sprintf(paste("f(eA_%s, weA_%s, model = \"generic0\", Cmatrix = .bm_C$eA_%s,",
                             "hyper = .bm_hyper$between)"), s, s, s)
             } else {
               sprintf("f(eA_%s, weA_%s, model = \"iid\", n = %d, hyper = .bm_hyper$between)",
                       s, s, J)
             })
    if (estimate_link) {
      # lambda_k * u_jk^P in the abundance part: INLA copy of the prevalence
      # effect. Without it (estimate_link = FALSE) lambda_k = 0 and the two
      # parts are fitted together but do not share their effects.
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
  # Weights w_jk of the t prior, one vector per exposure column; all 1 (the
  # normal prior) at the start. Features without an abundance part keep 1.
  exp_safe <- safe[is_exp]
  w <- if (effect_t) stats::setNames(lapply(exp_safe, function(s) rep(1, J)), exp_safe) else
    list()
  # One INLA fit. `predictor`: compute the linear predictor (needed only by
  # the "vb" updates); `theta`: hyperparameter mode of the previous fit, used
  # as a warm start; `w`: weights of the t prior.
  run <- function(prec_j, config = FALSE, strategy = control$int_strategy,
                  predictor = TRUE, theta = NULL, w = list()) {
    if (effect_t) {
      environment(formula)$.bm_C <- stats::setNames(
        lapply(w, function(v) Matrix::Diagonal(J, x = v)), paste0("eA_", names(w)))
    }
    stack$.bm_scale <- c(rep(1, NP), prec_j[abun$j])
    INLA::inla(formula, data = stack, family = c("binomial", "gaussian"),
               Ntrials = .bm_ntrials, scale = .bm_scale,
               control.family = ctrl_family,
               control.fixed = list(mean = 0, prec = prec),
               control.predictor = list(compute = predictor),
               control.compute = list(config = config, return.marginals = FALSE,
                                      return.marginals.predictor = FALSE),
               control.inla = list(int.strategy = strategy),
               control.mode = if (is.null(theta)) list() else
                 list(theta = theta, restart = TRUE),
               num.threads = control$num.threads, verbose = FALSE)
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
  say <- if (is.function(control$say)) control$say else function(...) NULL
  t_start <- Sys.time()
  say(sprintf(paste("  %d INLA hyperparameters (%d exposure coefficient(s)",
                    "x %s, plus random effects); residual variances%s",
                    "by \"vb\", stopping when they change less than %g%%."),
              (1 + estimate_link) * sum(is_exp) + 2 * sum(ft$hyper != "strata"),
              sum(is_exp), if (estimate_link) "lambda and tau" else "tau",
              if (effect_t) sprintf(" and t(%g) effect weights ", effect_df) else " ",
              100 * control$vb_tol))
  has <- n_j > 0
  repeat {
    vb_iter <- vb_iter + 1
    t0 <- Sys.time()
    prec_fit <- prec_j
    w_fit <- w
    fit <- run(prec_j, config = reuse, strategy = "eb", theta = theta, w = w)
    seconds[vb_iter] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    theta <- fit$mode$theta
    lp <- fit$summary.linear.predictor[NP + seq_len(NA_), ]
    ss <- as.vector(tapply((abun$y - lp$mean)^2 + lp$sd^2,
                           factor(abun$j, levels = seq_len(J)), sum))
    mom <- .bm_moderate_variances(ss[has] / n_j[has], n_j[has], prior$residual)
    new <- prec_j
    new[has] <- if (is.finite(mom$d0)) (mom$d0 + n_j[has]) / (mom$d0 * mom$s02 + ss[has]) else
      1 / mom$s02
    change_var <- max(abs(new[has] / prec_j[has] - 1))
    step <- log(new[has]) - log(prec_j[has])
    # Weights of the t prior: w_jk = (nu + 1) / (nu + tau_k E[e_jk^2]), with
    # E[e_jk^2] from INLA's marginal of e_jk and tau_k at its mode.
    w_new <- w
    change_w <- 0
    for (s in names(w)) {
      tau <- exp(theta[[grep(paste0("precision for eA_", s, "$"), names(theta))[1]]])
      re <- fit$summary.random[[paste0("eA_", s)]]
      e2 <- re$mean^2 + re$sd^2
      w_new[[s]][has] <- (effect_df + 1) / (effect_df + tau * e2[has])
      change_w <- max(change_w, abs(w_new[[s]][has] / w[[s]][has] - 1))
      step <- c(step, log(w_new[[s]][has]) - log(w[[s]][has]))
    }
    change <- max(change_var, change_w)
    changes[vb_iter] <- change
    # The updates converge linearly, each step a near-constant fraction r of
    # the previous one; extrapolating the remaining steps (Aitken), on the log
    # scale, saves iterations. Skipped once converged.
    if (!is.null(last_step) && change >= control$vb_tol && length(step) == length(last_step)) {
      r <- sqrt(sum(step^2) / sum(last_step^2))
      if (is.finite(r) && r > 0 && r < 0.9) {
        r <- min(r, 0.8)
        f <- r / (1 - r)
        new[has] <- exp(log(new[has]) + f * (log(new[has]) - log(prec_j[has])))
        for (s in names(w)) {
          w_new[[s]][has] <- exp(log(w_new[[s]][has]) +
                                   f * (log(w_new[[s]][has]) - log(w[[s]][has])))
        }
      }
    }
    last_step <- step
    prec_j <- new
    w <- w_new
    say(sprintf("  vb iteration %d: largest change in the residual variances %.1f%%%s (%.0f s)",
                vb_iter, 100 * change_var,
                if (effect_t) sprintf(", in the effect weights %.1f%%", 100 * change_w) else "",
                seconds[vb_iter]))
    if (change < control$vb_tol || vb_iter >= control$vb_max_iter) break
  }
  if (change >= control$vb_tol) {
    say(sprintf("  vb stopped after %d iterations without reaching the tolerance.",
                vb_iter))
  }
  if (reuse && change < control$vb_tol) {
    # The last vb fit is the final fit, with the variances (and weights) it used.
    prec_j <- prec_fit
    w <- w_fit
    seconds <- c(seconds, final = 0)
    say(paste("  Variances converged: the last vb fit is the final fit.",
              "Computing the posterior summaries..."))
  } else {
    say(sprintf("  Final fit (int_strategy = \"%s\")...", final_strategy))
    t0 <- Sys.time()
    fit <- run(prec_j, config = TRUE, strategy = final_strategy, predictor = FALSE,
               theta = theta, w = w)
    seconds <- c(seconds, final = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    say(sprintf("  Final fit done (%.0f s). Computing the posterior summaries...",
                seconds[["final"]]))
  }
  # t correction of the residual variances (gaussian.R): the abundance effects
  # of feature j get nu_j = d0 + n_j degrees of freedom, those of
  # q(sigma_j^2). No correction with d0 = Inf (all variances equal) or
  # residual_t = FALSE.
  df_abun <- if (!isFALSE(control$residual_t) && is.finite(mom$d0)) mom$d0 + n_j else
    rep(Inf, J)
  attr(fit, "bm_residual_variance") <- stats::setNames(1 / prec_j, feats)
  attr(fit, "bm_vb") <- list(iterations = vb_iter, last_change = change,
                             changes = changes, d0 = mom$d0, s02 = mom$s02,
                             df = stats::setNames(df_abun, feats), seconds = seconds,
                             effect_prior = if (effect_t) "t" else "normal",
                             effect_df = if (effect_t) effect_df else NULL,
                             effect_weights = if (effect_t) {
                               matrix(unlist(w), J, length(w),
                                      dimnames = list(feats, coef_cols[is_exp]))
                             })

  # Effects as linear combinations of the latent field (see gaussian.R):
  #   exposure    beta^P_j = mu^P + u^P_j
  #               beta^A_j = mu^A + lambda u^P_j + e_j, where lambda u^P_j is
  #               INLA's copy of u^P_j (dPc), used only for the features in
  #               the prevalence part;
  #   adjustment  beta_j = g_j, one per part.
  # Means, sds, intervals and P(> 0) are exact under INLA's Gaussian
  # approximation; joint draws are only made for the median comparison.
  # Abundance effects get the t correction for the uncertainty of sigma_j^2,
  # applied only to the part that depends on it: mu^A + e_j (exposure) or g_j
  # (adjustment), not the prevalence copy lambda u^P_j.
  g <- .bm_latent_gaussian(fit)
  theta_w <- vapply(g$configs, function(z) z$theta, numeric(length(g$configs[[1]]$theta)))
  theta_w <- if (is.matrix(theta_w)) as.numeric(theta_w %*% g$weights) else
    sum(theta_w * g$weights)
  theta_names <- names(g$configs[[1]]$theta)
  info <- design_full$coef_info
  info <- info[info$column != "(Intercept)", , drop = FALSE]
  N_nz <- colSums(!is.na(Y))
  out <- list()
  lambda <- stats::setNames(rep(NA_real_, K), coef_cols)
  for (k in seq_len(K)) {
    s <- safe[k]
    if (is_exp[k]) {
      # lambda: posterior mean over the hyperparameter configurations (with
      # "eb", the mode). The copy's beta has the identity internal scale.
      lambda[k] <- if (estimate_link) {
        theta_w[grep(paste0("for dPc_", s, "$"), theta_names)][1]
      } else {
        0
      }
    }
    for (part in c("prevalence", "abundance")) {
      take <- if (part == "prevalence") ok_prev else ok_abun
      if (!any(take)) next
      jj <- which(take)
      terms <- if (!is_exp[k]) {
        list(list(tag = paste0(if (part == "prevalence") "gP_" else "gA_", s), index = jj))
      } else if (part == "prevalence") {
        list(list(tag = paste0("muP_", s), index = 1),
             list(tag = paste0("dP_", s), index = jj))
      } else {
        c(list(list(tag = paste0("muA_", s), index = 1),
               list(tag = paste0("eA_", s), index = jj)),
          if (estimate_link) list(list(tag = paste0("dPc_", s), index = jj,
                                       weight = as.numeric(ok_prev[jj]))))
      }
      W <- .bm_lincombs(g, length(jj), terms)
      df <- Inf
      W_scaled <- NULL
      if (part == "abundance") {
        df <- df_abun[jj]
        # without the prevalence copy (the last term, when present)
        if (is_exp[k] && estimate_link) W_scaled <- .bm_lincombs(g, length(jj), terms[1:2])
      }
      st <- .bm_coef_results(g, W, compare[[part]], subtract_median, n_draws,
                             df = df, W_scaled = W_scaled)
      out[[length(out) + 1]] <- data.frame(
        feature = feats[take], metadata = info$metadata[k], value = info$value[k],
        name = info$name[k], st[, c("coef", "stderr", "lower_95", "upper_95",
                                    "prob_positive", "lfsr")],
        error = NA_character_, model = part, N = n,
        N_not_zero = N_nz[take], null_hypothesis = st$null_hypothesis,
        stringsAsFactors = FALSE, row.names = NULL)
    }
  }
  lambda <- lambda[is_exp]
  attr(fit, "bm_lambda") <- lambda
  say(sprintf("  Joint model done in %.1f minutes.",
              as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  list(results = do.call(rbind, out), fit = fit, lambda = lambda)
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
