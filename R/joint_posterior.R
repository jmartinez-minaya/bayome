#' Joint posterior of the prevalence and abundance effects
#'
#' bayome fits both parts in one model, so for each feature the posterior of
#' its prevalence effect and its abundance effect is joint: with the
#' prevalence-abundance link (model types `"IV"` and `"V"`) the two are
#' correlated, through the shared prevalence deviation. These functions use
#' that joint posterior, not only the two marginals.
#'
#' * `bm_joint_probabilities()`: for each feature with both parts, the
#'   posterior means, standard deviations and correlation of the two effects
#'   of an exposure coefficient, and the posterior probabilities of the four
#'   sign patterns: `p_pos_pos` = `P(prevalence effect > 0, abundance effect > 0 | data)`,
#'   `p_pos_neg`, `p_neg_pos` and `p_neg_neg`. `pattern` is the
#'   most probable one and `p_pattern` its probability.
#' * `bm_plot_joint_posterior()`: the joint posterior of a few features as
#'   ellipses (credible regions at `levels`) around the posterior means, on
#'   the four quadrants of the sign patterns (shaded: green both positive,
#'   blue both negative, orange opposite directions). Each feature is
#'   coloured by its most probable pattern and labelled with its
#'   probability, or shown in grey as uncertain when that probability is
#'   below `certain`.
#'
#' The effects are relative to their references, as `prob_positive` in the
#' results: the abundance effect is compared with the mean of the central
#' features (and the prevalence effect too with
#' `median_comparison_prevalence = TRUE`); otherwise with zero. They are
#' summarised from INLA's Gaussian approximation of the latent field,
#' without the t correction of the residual variances, so the abundance
#' marginals can be slightly narrower than in the results table.
#'
#' @param x A [bayome()] fit.
#' @param name An exposure coefficient (value of the `name` column, such as
#'   `"diagnosisCD"`). Default for `bm_joint_probabilities()`: all of them.
#' @param features Features to plot. Default: the `n_top` features with the
#'   most probable pattern (largest `p_pattern`).
#' @param n_top Number of features plotted when `features` is not given.
#' @param levels Probabilities of the credible ellipses.
#' @param certain Probability below which a feature's most probable pattern
#'   is shown as uncertain, in grey (default 0.8).
#' @return `bm_joint_probabilities()`: a data frame with `feature`, `name`,
#'   `mean_prevalence`, `mean_abundance`, `sd_prevalence`, `sd_abundance`,
#'   `cor`, the four pattern probabilities, `pattern` and `p_pattern`.
#'   `bm_plot_joint_posterior()`: a `ggplot` object.
#' @examples
#' \dontrun{
#' fit <- bayome(counts, meta, formula = ~ score + age, exposure = "score")
#' bm_joint_probabilities(fit, "score")
#' bm_plot_joint_posterior(fit, "score")
#' }
#' @author Joaquín Martínez-Minaya
#' @export
bm_joint_probabilities <- function(x, name = NULL) {
  if (!inherits(x, "bayome")) stop("`x` must be a bayome() fit.", call. = FALSE)
  jp <- x$joint_posterior
  if (is.null(jp) || !nrow(jp)) {
    stop("The fit has no joint posterior (no feature has both parts).", call. = FALSE)
  }
  if (!is.null(name)) {
    if (!all(name %in% jp$name)) {
      stop(sprintf("Not an exposure coefficient of the fit: %s. Available: %s.",
                   paste(setdiff(name, jp$name), collapse = ", "),
                   paste(unique(jp$name), collapse = ", ")), call. = FALSE)
    }
    jp <- jp[jp$name %in% name, , drop = FALSE]
  }
  probs <- as.matrix(jp[, .bm_pattern_cols])
  best <- max.col(probs, ties.method = "first")
  jp$pattern <- factor(names(.bm_pattern_cols)[best], levels = names(.bm_pattern_cols))
  jp$p_pattern <- probs[cbind(seq_len(nrow(jp)), best)]
  rownames(jp) <- NULL
  jp
}

#' @rdname bm_joint_probabilities
#' @export
bm_plot_joint_posterior <- function(x, name, features = NULL, n_top = 6,
                                    levels = c(0.5, 0.8, 0.95), certain = 0.8) {
  if (!is.numeric(certain) || length(certain) != 1 || certain <= 0.25 || certain >= 1) {
    stop("`certain` must be a probability between 0.25 and 1.", call. = FALSE)
  }
  jp <- bm_joint_probabilities(x, name)
  if (!is.null(features)) {
    miss <- setdiff(features, jp$feature)
    if (length(miss)) {
      stop(sprintf("Feature(s) without both parts or not found: %s.",
                   paste(miss, collapse = ", ")), call. = FALSE)
    }
    jp <- jp[match(features, jp$feature), , drop = FALSE]
  } else {
    jp <- jp[order(-jp$p_pattern), , drop = FALSE][seq_len(min(n_top, nrow(jp))), ]
  }
  if (any(levels <= 0 | levels >= 1)) stop("`levels` must be in (0, 1).", call. = FALSE)
  levels <- sort(levels)

  # ellipse of a bivariate normal: mean + chol(Sigma) %*% circle * radius
  t <- seq(0, 2 * pi, length.out = 120)
  ell <- do.call(rbind, lapply(seq_len(nrow(jp)), function(i) {
    s1 <- jp$sd_prevalence[i]
    s2 <- jp$sd_abundance[i]
    r <- jp$cor[i]
    do.call(rbind, lapply(levels, function(lv) {
      rad <- sqrt(stats::qchisq(lv, 2))
      u <- cos(t) * rad
      v <- sin(t) * rad
      data.frame(feature = jp$feature[i], level = lv, pattern = jp$pattern[i],
                 x = jp$mean_prevalence[i] + s1 * u,
                 y = jp$mean_abundance[i] + s2 * (r * u + sqrt(max(1 - r^2, 0)) * v))
    }))
  }))
  # features whose most probable pattern is below `certain` are uncertain
  jp$shown <- factor(ifelse(jp$p_pattern >= certain, as.character(jp$pattern), "Uncertain"),
                     levels = c(levels(jp$pattern), "Uncertain"))
  ell$shown <- jp$shown[match(ell$feature, jp$feature)]
  ell$group <- paste(ell$feature, ell$level)
  ell$alpha <- (1 - ell$level) / max(1 - levels) * 0.3
  prob <- ifelse(jp$p_pattern > 0.995, ">99%",
                 sprintf("%.0f%%", 100 * jp$p_pattern))
  prob[jp$shown == "Uncertain"] <- "uncertain"
  jp$label <- paste(jp$feature, "\u00b7", prob)
  # labels above the outer ellipse, so that they do not cover the points
  top <- tapply(ell$y, ell$feature, max)
  jp$label_y <- top[jp$feature]

  # symmetric axes and the four quadrants, shaded by pattern
  lim_x <- max(abs(ell$x)) * 1.12
  lim_y <- max(abs(c(ell$y, jp$label_y))) * 1.18
  pos <- "#1A9E4B"
  neg <- "#2F67E0"
  opp <- "#E07B12"
  quad <- data.frame(xmin = c(0, -lim_x, 0, -lim_x), xmax = c(lim_x, 0, lim_x, 0),
                     ymin = c(0, -lim_y, -lim_y, 0), ymax = c(lim_y, 0, 0, lim_y),
                     fill = c(pos, neg, opp, opp),
                     label = c("P(+,+)", "P(-,-)", "P(+,-)", "P(-,+)"),
                     lx = 0.98 * c(lim_x, -lim_x, lim_x, -lim_x),
                     ly = 0.97 * c(lim_y, -lim_y, -lim_y, lim_y),
                     hj = c(1, 0, 1, 0), vj = c(1, 0, 0, 1))
  cols <- c("Both positive" = pos, "Both negative" = neg,
            "Prevalence up, abundance down" = opp, "Prevalence down, abundance up" = opp,
            "Uncertain" = "grey55")

  ggplot2::ggplot() +
    ggplot2::geom_rect(data = quad, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                                 ymin = .data$ymin, ymax = .data$ymax),
                       fill = quad$fill, alpha = 0.06) +
    ggplot2::geom_text(data = quad, ggplot2::aes(x = .data$lx, y = .data$ly,
                                                 label = .data$label,
                                                 hjust = .data$hj, vjust = .data$vj),
                       colour = quad$fill, size = 3.6, nudge_x = 0) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50", linetype = "dashed") +
    ggplot2::geom_polygon(data = ell, ggplot2::aes(x = .data$x, y = .data$y,
                                                   group = .data$group,
                                                   colour = .data$shown,
                                                   fill = .data$shown,
                                                   alpha = .data$alpha),
                          linewidth = 0.5, show.legend = FALSE) +
    ggplot2::geom_point(data = jp, ggplot2::aes(x = .data$mean_prevalence,
                                                y = .data$mean_abundance,
                                                colour = .data$shown), size = 2.4) +
    ggplot2::geom_text(data = jp, ggplot2::aes(x = .data$mean_prevalence,
                                               y = .data$label_y,
                                               label = .data$label, colour = .data$shown),
                       size = 3.2, fontface = "bold", vjust = -0.4, show.legend = FALSE) +
    ggplot2::scale_alpha_identity() +
    ggplot2::scale_colour_manual(values = cols, name = "Most probable pattern",
                                 drop = TRUE) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::coord_cartesian(xlim = c(-lim_x, lim_x), ylim = c(-lim_y, lim_y),
                             expand = FALSE) +
    ggplot2::labs(x = sprintf("Prevalence effect of %s (log-odds)", name),
                  y = sprintf("Abundance effect of %s (log2, vs reference)", name),
                  caption = sprintf(paste("Ellipses: %s posterior credible regions.",
                                          "Uncertain: most probable pattern below %.0f%%."),
                                    paste0(100 * levels, "%", collapse = ", "),
                                    100 * certain)) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "bottom")
}

#' Posterior of the prevalence-abundance link lambda
#'
#' For each exposure coefficient, the posterior density of its link
#' `lambda_k` (solid, shaded), with its prior, `N(0, 1)` (dashed), and the
#' posterior probability `P(lambda > 0 | data)`. `lambda > 0`: features whose
#' presence changes with the exposure also change their abundance in the
#' same direction; `lambda < 0`: in the opposite direction; `lambda` near 0:
#' the two parts do not share information. Only for model types with the
#' link (`"IV"` and `"V"`). The posterior is INLA's marginal of the
#' hyperparameter, stored in the fit (`fit$lambda_posterior`), so
#' `save_models = TRUE` is not needed.
#'
#' @param x A [bayome()] fit of model type `"IV"` or `"V"`.
#' @param name Exposure coefficients to plot (default: all), one panel each.
#' @return A `ggplot` object.
#' @examples
#' \dontrun{
#' fit <- bayome(counts, meta, formula = ~ score + age, exposure = "score")
#' bm_plot_lambda(fit)
#' }
#' @author Joaquín Martínez-Minaya
#' @export
bm_plot_lambda <- function(x, name = NULL) {
  if (!inherits(x, "bayome")) stop("`x` must be a bayome() fit.", call. = FALSE)
  lp <- x$lambda_posterior
  if (is.null(lp)) {
    stop("The fit has no lambda: use model type \"IV\" or \"V\".", call. = FALSE)
  }
  if (is.null(name)) name <- names(lp)
  miss <- setdiff(name, names(lp))
  if (length(miss)) {
    stop(sprintf("No lambda for: %s. Available: %s.", paste(miss, collapse = ", "),
                 paste(names(lp), collapse = ", ")), call. = FALSE)
  }
  post <- do.call(rbind, lapply(name, function(nm) {
    m <- lp[[nm]]$marginal
    data.frame(name = nm, x = m[, 1], y = m[, 2])
  }))
  lo <- min(-1.5, post$x)
  hi <- max(1.5, post$x)
  prior <- do.call(rbind, lapply(name, function(nm) {
    xs <- seq(lo, hi, length.out = 300)
    data.frame(name = nm, x = xs, y = stats::dnorm(xs, 0, 1))
  }))
  dens <- rbind(cbind(post, curve = "Posterior"), cbind(prior, curve = "Prior"))
  labs <- data.frame(name = name, x = vapply(name, function(nm) {
    m <- lp[[nm]]$marginal
    m[which.max(m[, 2]), 1]
  }, numeric(1)), y = vapply(name, function(nm) max(lp[[nm]]$marginal[, 2]), numeric(1)),
  # plotmath, so that lambda is drawn on every graphics device
  label = sprintf("P(lambda > 0) == '%.2f'",
                  vapply(name, function(nm) lp[[nm]]$prob_positive, numeric(1))))
  col <- "#1A9E4B"

  ggplot2::ggplot(dens, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_area(data = post, fill = col, alpha = 0.18) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(colour = .data$curve, linetype = .data$curve),
                       linewidth = 0.9) +
    ggplot2::geom_text(data = labs, ggplot2::aes(label = .data$label), colour = col,
                       vjust = -0.6, size = 3.8, parse = TRUE) +
    ggplot2::scale_colour_manual(values = c(Posterior = col, Prior = "grey50"), name = NULL) +
    ggplot2::scale_linetype_manual(values = c(Posterior = "solid", Prior = "dashed"),
                                   name = NULL) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::facet_wrap(~ name, scales = "free_y") +
    ggplot2::labs(x = expression(lambda), y = "Density") +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "bottom",
                   strip.background = ggplot2::element_blank())
}

#' Decomposition of the abundance effects
#'
#' In bayome the abundance effect of the exposure on feature `j` is
#' `beta^A_j = mu^A + lambda * u^P_j + e_j`. For a few features, this plot
#' shows the posterior mean of each term as stacked bars: the common effect
#' `mu^A` shared by all features (grey), the shared component
#' `lambda * u^P_j` that comes from the feature's prevalence effect through
#' the link (green; 0 without the link or for features without a prevalence
#' part), and the feature's specific component `e_j` (purple). The point is
#' the total effect, the solid line 0 and the dashed line the reference of
#' the central features, which the abundance effects are compared with.
#' It shows where each estimated effect comes from (information shared with
#' the prevalence part or specific to the feature's abundance); it is a
#' decomposition of the model, not a causal one.
#'
#' @param x A [bayome()] fit.
#' @param name An exposure coefficient (value of the `name` column).
#' @param features Features to plot. Default: the `n_top` features with the
#'   smallest abundance `lfsr`.
#' @param n_top Number of features plotted when `features` is not given.
#' @return A `ggplot` object. The numbers are in `x$decomposition`.
#' @examples
#' \dontrun{
#' fit <- bayome(counts, meta, formula = ~ score + age, exposure = "score")
#' bm_plot_decomposition(fit, "score")
#' }
#' @author Joaquín Martínez-Minaya
#' @export
bm_plot_decomposition <- function(x, name, features = NULL, n_top = 10) {
  if (!inherits(x, "bayome")) stop("`x` must be a bayome() fit.", call. = FALSE)
  dc <- x$decomposition
  if (is.null(dc) || !name %in% dc$name) {
    stop(sprintf("No decomposition for `%s`: it must be an exposure coefficient.", name),
         call. = FALSE)
  }
  dc <- dc[dc$name == name, , drop = FALSE]
  if (!is.null(features)) {
    miss <- setdiff(features, dc$feature)
    if (length(miss)) {
      stop(sprintf("Feature(s) without an abundance part or not found: %s.",
                   paste(miss, collapse = ", ")), call. = FALSE)
    }
    dc <- dc[match(features, dc$feature), , drop = FALSE]
  } else {
    r <- x$results
    r <- r[r$name == name & r$model == "abundance" & is.na(r$error), ]
    top <- r$feature[order(r$lfsr)][seq_len(min(n_top, nrow(r)))]
    dc <- dc[match(top, dc$feature), , drop = FALSE]
  }
  dc$feature <- factor(dc$feature, levels = rev(dc$feature[order(dc$total)]))
  comp <- c(common = "Common effect", shared = "Shared with prevalence",
            specific = "Specific to the feature")
  long <- do.call(rbind, lapply(names(comp), function(cc) {
    data.frame(feature = dc$feature, component = comp[[cc]], value = dc[[cc]])
  }))
  long$component <- factor(long$component, levels = rev(unname(comp)))
  cols <- stats::setNames(c("#97A3B6", "#1A9E4B", "#9B6BC9"), unname(comp))

  ggplot2::ggplot(long, ggplot2::aes(x = .data$value, y = .data$feature)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$component), width = 0.65) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::geom_vline(xintercept = mean(dc$reference), colour = "grey40",
                        linetype = "dashed") +
    ggplot2::geom_point(data = dc, ggplot2::aes(x = .data$total, shape = "Total effect"),
                        size = 2.8, fill = "black", colour = "white", stroke = 0.6) +
    ggplot2::scale_fill_manual(values = cols, breaks = unname(comp), name = NULL) +
    ggplot2::scale_shape_manual(values = c("Total effect" = 21), name = NULL) +
    ggplot2::labs(x = sprintf("Abundance effect of %s (log2)", name), y = NULL,
                  caption = "Dashed line: reference (mean of the central features)") +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "bottom")
}

# Columns of the pattern probabilities and the names of the patterns.
.bm_pattern_cols <- c("Both positive" = "p_pos_pos",
                      "Prevalence up, abundance down" = "p_pos_neg",
                      "Prevalence down, abundance up" = "p_neg_pos",
                      "Both negative" = "p_neg_neg")
