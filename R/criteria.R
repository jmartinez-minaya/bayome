#' Model comparison criteria
#'
#' `bm_criteria()` computes predictive criteria of a [bayome()] fit, for each
#' model part; `bm_compare()` puts several fits side by side, for example the
#' model types fitted to the same data.
#'
#' The criteria are computed after the fit, from the posterior of the linear
#' predictor of every observation, `eta_i ~ N(m_i, s_i^2)` (INLA's Gaussian
#' approximation), so they cost nothing while fitting. Abundance
#' observations are Gaussian with the residual variance of the final
#' `"vb"` update, and the expectations have closed forms; prevalence
#' observations are Bernoulli, integrated with 30-point Gauss-Hermite
#' quadrature.
#' * **DIC** `= Dbar + pD`, with `Dbar = -2 sum E[log p(y_i | eta_i)]` and
#'   `pD = Dbar + 2 sum log p(y_i | m_i)`. Smaller is better.
#' * **WAIC** `= -2 (lppd - pWAIC)`, with `lppd = sum log E[p(y_i | eta_i)]`
#'   and `pWAIC = sum Var[log p(y_i | eta_i)]`. Smaller is better.
#' * **LCPO** `= -mean(log CPO_i)`, the mean leave-one-out log predictive
#'   density with the sign changed, where `CPO_i = p(y_i | y_-i) =
#'   1 / E[1 / p(y_i | eta_i)]`. Smaller is better. Being a mean per
#'   observation, it can also be compared between parts. A Gaussian `CPO_i`
#'   does not exist when the posterior of `eta_i` is wider than the residual
#'   sd (`s_i^2 >= sigma_j^2`); those observations are left out and counted
#'   in `cpo_failures`.
#' * **mlik**: INLA's log marginal likelihood of the whole model (both parts
#'   together). Larger is better; it depends on the priors.
#'
#' Criteria are only comparable between fits of the same data (same
#' features, samples and filtering), and per part. They measure how well a
#' model predicts the data, which is not the same as how well it finds
#' associations: use them together with the checks of the model types. The
#' residual variances are fixed at their `"vb"` estimates, so their
#' uncertainty is not penalised; this favours model type `"0"`, whose
#' variances are not moderated.
#'
#' @param fit A [bayome()] fit made with `save_models = TRUE`.
#' @param by `"part"` (default): one row per model part, plus `"total"`;
#'   `"feature"`: one row per feature and part.
#' @param ... Fits to compare, preferably named (for example
#'   `bm_compare("0" = fit0, IV = fit4)`); unnamed fits are named by their
#'   model type.
#' @return `bm_criteria()`: a data frame with `part` (and `feature`), `n` (the
#'   number of observations), `DIC`, `pD`, `WAIC`, `pWAIC`, `LCPO`,
#'   `cpo_failures` and, for `by = "part"`, `mlik` (on the `"total"` row).
#'   `bm_compare()`: one row per fit and part (and `"total"`), with `model`,
#'   the number of `features`, the criteria and the differences from the best
#'   model of each part (`dDIC`, `dWAIC`, `dLCPO`; 0 for the best). Model
#'   types can differ in which features enter a part (type `"0"` needs more
#'   non-zero samples for the abundance part), so each part is compared on
#'   the features that all fits have; `mlik` is then `NA`, because it covers
#'   each fit's own data.
#' @examples
#' \dontrun{
#' fit0 <- bayome(counts, meta, formula = ~ group + age, model_type = "0",
#'                save_models = TRUE)
#' fit4 <- bayome(counts, meta, formula = ~ group + age, save_models = TRUE)
#' bm_criteria(fit4)
#' bm_compare("0" = fit0, IV = fit4)
#' }
#' @author Joaquín Martínez-Minaya
#' @export
bm_criteria <- function(fit, by = c("part", "feature")) {
  by <- match.arg(by)
  if (!inherits(fit, "bayome")) stop("`fit` must be a bayome() fit.", call. = FALSE)
  jf <- fit$fits$joint
  obs <- attr(jf, "bm_obs")
  if (is.null(jf) || is.null(obs)) {
    stop("bm_criteria() needs the INLA fit: refit with save_models = TRUE.", call. = FALSE)
  }
  lp <- jf$summary.linear.predictor
  if (is.null(lp) || nrow(lp) < nrow(obs)) {
    stop("The fit has no linear predictor summaries.", call. = FALSE)
  }
  m <- lp$mean[seq_len(nrow(obs))]
  s <- lp$sd[seq_len(nrow(obs))]
  terms <- .bm_pointwise_criteria(obs, m, s)
  group <- if (by == "part") list(obs$part) else list(obs$part, obs$feature)
  agg <- function(d) {
    data.frame(n = nrow(d),
               DIC = sum(2 * d$dbar - d$dhat), pD = sum(d$dbar - d$dhat),
               WAIC = -2 * sum(d$lppd - d$pwaic), pWAIC = sum(d$pwaic),
               LCPO = -mean(d$lcpo, na.rm = TRUE), cpo_failures = sum(is.na(d$lcpo)))
  }
  pieces <- split(terms, group, drop = TRUE)
  out <- do.call(rbind, lapply(pieces, agg))
  keys <- do.call(rbind, lapply(pieces, function(d) {
    if (by == "part") {
      data.frame(part = d$part[1])
    } else {
      data.frame(part = d$part[1], feature = d$feature[1])
    }
  }))
  out <- cbind(keys, out)
  if (by == "part") {
    out <- out[match(intersect(.bm_parts, out$part), out$part), ]
    total <- cbind(data.frame(part = "total"), agg(terms))
    out$mlik <- NA_real_
    total$mlik <- unname(jf$mlik[1, 1])
    out <- rbind(out, total)
  } else {
    out <- out[order(match(out$part, .bm_parts), out$feature), ]
  }
  rownames(out) <- NULL
  out
}

#' @rdname bm_criteria
#' @export
bm_compare <- function(...) {
  fits <- list(...)
  if (!length(fits)) stop("Give at least one bayome() fit.", call. = FALSE)
  nms <- names(fits)
  if (is.null(nms)) nms <- rep("", length(fits))
  for (i in which(!nzchar(nms))) {
    nms[i] <- if (inherits(fits[[i]], "bayome")) fits[[i]]$settings$model_type else
      as.character(i)
  }
  if (anyDuplicated(nms)) stop("Name the fits: their model types repeat.", call. = FALSE)
  # Per-feature criteria, restricted in each part to the features that every
  # fit has (model types differ in which features enter the abundance part).
  # LCPO is a mean, so it is carried as the sum of log CPO over the
  # observations where it exists and turned back into a mean at the end.
  per <- lapply(fits, function(f) {
    t <- bm_criteria(f, by = "feature")
    t$cpo_n <- t$n - t$cpo_failures
    t$log_cpo <- -t$LCPO * t$cpo_n
    t
  })
  sums <- c("n", "DIC", "pD", "WAIC", "pWAIC", "log_cpo", "cpo_n", "cpo_failures")
  add_up <- function(t) as.data.frame(as.list(colSums(t[, sums])))
  dropped <- FALSE
  tabs <- lapply(seq_along(per), function(i) {
    rows <- lapply(.bm_parts, function(p) {
      common <- Reduce(intersect, lapply(per, function(t) t$feature[t$part == p]))
      t <- per[[i]][per[[i]]$part == p, ]
      if (any(!t$feature %in% common)) dropped <<- TRUE
      t <- t[t$feature %in% common, ]
      cbind(data.frame(model = nms[i], part = p, features = nrow(t)), add_up(t))
    })
    rows <- do.call(rbind, rows)
    total <- cbind(data.frame(model = nms[i], part = "total", features = NA_integer_),
                   add_up(rows))
    rows <- rbind(rows, total)
    rows$LCPO <- -rows$log_cpo / rows$cpo_n
    rows <- rows[, c("model", "part", "features", "n", "DIC", "pD", "WAIC", "pWAIC",
                     "LCPO", "cpo_failures")]
    rows$mlik <- NA_real_
    rows$mlik[rows$part == "total"] <- unname(fits[[i]]$fits$joint$mlik[1, 1])
    rows
  })
  out <- do.call(rbind, tabs)
  if (dropped) {
    message("Criteria are compared on the features that all fits have in each part; ",
            "mlik covers each fit's own data and is not comparable.")
    out$mlik <- NA_real_
  }
  for (p in unique(out$part)) {
    i <- out$part == p
    out$dDIC[i] <- out$DIC[i] - min(out$DIC[i])
    out$dWAIC[i] <- out$WAIC[i] - min(out$WAIC[i])
    out$dLCPO[i] <- out$LCPO[i] - min(out$LCPO[i])
  }
  out <- out[order(match(out$part, c(.bm_parts, "total")), out$model), ]
  rownames(out) <- NULL
  out
}

# Pointwise terms of the criteria: for each observation, E[log p] (as
# dbar = -2 E[log p]), the deviance at the posterior mean (dhat), log E[p]
# (lppd), Var[log p] (pwaic) and log CPO (lcpo; NA where it does not exist).
.bm_pointwise_criteria <- function(obs, m, s) {
  n <- nrow(obs)
  dbar <- dhat <- lppd <- pwaic <- lcpo <- numeric(n)

  # Abundance: y ~ N(eta, 1 / prec), eta ~ N(m, s^2), so y - eta ~ N(y - m, s^2).
  a <- which(obs$part == "abundance")
  if (length(a)) {
    y <- obs$y[a]
    pr <- obs$prec[a]
    mu <- y - m[a]
    v <- s[a]^2
    c0 <- 0.5 * log(pr / (2 * pi))
    dbar[a] <- -2 * (c0 - pr / 2 * (mu^2 + v))
    dhat[a] <- -2 * (c0 - pr / 2 * mu^2)
    lppd[a] <- stats::dnorm(y, m[a], sqrt(1 / pr + v), log = TRUE)
    pwaic[a] <- pr^2 / 4 * (2 * v^2 + 4 * mu^2 * v)
    # E[1 / p] = sqrt(2 pi / prec) E[exp(prec / 2 (y - eta)^2)], finite if prec v < 1
    ok <- pr * v < 1
    lcpo[a] <- NA_real_
    lcpo[a][ok] <- -(-c0[ok] - 0.5 * log(1 - pr[ok] * v[ok]) +
                       pr[ok] * mu[ok]^2 / (2 * (1 - pr[ok] * v[ok])))
  }

  # Prevalence: Bernoulli with logit eta; Gauss-Hermite over eta.
  b <- which(obs$part == "prevalence")
  if (length(b)) {
    gh <- .bm_gauss_hermite(30)
    eta <- outer(m[b], rep(1, length(gh$x))) + outer(s[b] * sqrt(2), gh$x)
    sgn <- ifelse(obs$y[b] == 1, 1, -1)        # log p = log plogis(sgn * eta)
    lp <- stats::plogis(sgn * eta, log.p = TRUE)  # sgn recycles down the rows
    w <- gh$w / sqrt(pi)
    e_lp <- as.numeric(lp %*% w)
    dbar[b] <- -2 * e_lp
    dhat[b] <- -2 * stats::plogis(sgn * m[b], log.p = TRUE)
    lse <- function(x) {
      mx <- apply(x, 1, max)
      mx + log(as.numeric(exp(x - mx) %*% w))
    }
    lppd[b] <- lse(lp)
    pwaic[b] <- pmax(as.numeric(lp^2 %*% w) - e_lp^2, 0)
    lcpo[b] <- -lse(-lp)
  }
  data.frame(part = obs$part, feature = obs$feature, dbar = dbar, dhat = dhat,
             lppd = lppd, pwaic = pwaic, lcpo = lcpo, stringsAsFactors = FALSE)
}

# Nodes and weights of n-point Gauss-Hermite quadrature (weight exp(-x^2)),
# by the Golub-Welsch algorithm.
.bm_gauss_hermite <- function(n) {
  off <- sqrt(seq_len(n - 1) / 2)
  J <- diag(0, n)
  J[cbind(seq_len(n - 1), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1))] <- off
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi) * e$vectors[1, ]^2)
}
