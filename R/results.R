# Design matrix, results rows and q-values.

.bm_parts <- c("prevalence", "abundance")

# Fixed-effect design matrix of the formula (fixed terms and group()
# factors) and the MaAsLin3-style description of its columns.
.bm_design <- function(model) {
  parsed <- model$parsed
  rhs <- c(if (parsed$intercept) "1" else "-1", parsed$fixed, parsed$group)
  X <- stats::model.matrix(stats::as.formula(paste("~", paste(rhs, collapse = " + "))),
                           model$data)
  list(X = X, coef_info = .bm_coef_info(X, model$data, c(parsed$fixed, parsed$group)))
}

# Maps model-matrix columns to MaAsLin3's metadata / value / name columns.
.bm_coef_info <- function(X, data, term_labels) {
  labs <- c("(Intercept)", term_labels)[attr(X, "assign") + 1]
  value <- colnames(X)
  for (k in seq_along(value)) {
    lab <- labs[k]
    if (!lab %in% colnames(data)) next
    x <- data[[lab]]
    value[k] <- if (is.factor(x) || is.character(x) || is.logical(x)) {
      substring(colnames(X)[k], nchar(lab) + 1)
    } else {
      lab
    }
  }
  data.frame(column = colnames(X), metadata = labs, value = value,
             name = colnames(X), stringsAsFactors = FALSE)
}

# Rows of a model part that could not be fitted for a feature, with the
# reason in `error`.
.bm_empty_rows <- function(design, part, feature, abundance, msg) {
  info <- design$coef_info
  info <- info[info$column != "(Intercept)", c("metadata", "value", "name"), drop = FALSE]
  if (!nrow(info)) return(NULL)
  data.frame(feature = feature, info, coef = NA_real_, stderr = NA_real_,
             lower_95 = NA_real_, upper_95 = NA_real_, prob_positive = NA_real_,
             lfsr = NA_real_, error = msg, model = part,
             N = length(abundance), N_not_zero = sum(!is.na(abundance)),
             null_hypothesis = 0, stringsAsFactors = FALSE)
}

# Adds `lfsr_joint`, `qval_individual` and `qval_joint`.
#   qval_individual: Benjamini-Hochberg on 2 * lfsr, separately for each
#     coefficient (`name`, e.g. diagnosisCD) and model part. The family of
#     hypotheses is "which features are associated with this coefficient";
#     MaAsLin3 pools all coefficients, so that covariates with many true
#     effects let null features of another coefficient through.
#   qval_joint ("associated in at least one part"): as MaAsLin3,
#     pbeta(min(p_prevalence, p_abundance), 1, 2), then BH within each
#     coefficient.
#   lfsr_joint: the smaller lfsr of the two parts.
.bm_add_qvalues <- function(res) {
  bh <- function(p) {
    q <- rep(NA_real_, length(p))
    ok <- !is.na(p)
    q[ok] <- stats::p.adjust(p[ok], "BH")
    q
  }
  key <- paste(res$feature, res$name, sep = "\r")
  min_by_key <- function(v) {
    tapply(v, key, function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE))
  }
  res$lfsr_joint <- as.vector(min_by_key(res$lfsr)[key])

  p <- pmin(2 * res$lfsr, 1)
  res$qval_individual <- NA_real_
  for (i in split(seq_len(nrow(res)), list(res$name, res$model), drop = TRUE)) {
    res$qval_individual[i] <- bh(p[i])
  }
  pj <- min_by_key(p)
  n_parts <- tapply(!is.na(p), key, sum)
  pj <- ifelse(n_parts[names(pj)] >= 2, stats::pbeta(pj, 1, 2), pj)
  key_name <- res$name[match(names(pj), key)]
  qj <- stats::setNames(rep(NA_real_, length(pj)), names(pj))
  for (i in split(seq_along(pj), key_name)) qj[i] <- bh(unname(pj[i]))
  res$qval_joint <- as.vector(qj[key])
  res
}
