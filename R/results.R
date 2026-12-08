# Design matrix, results rows and the joint lfsr.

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

# Adds `lfsr_joint` ("associated in at least one part"): the smaller lfsr of
# the two parts of a feature and coefficient. Declaring the sign of the part
# with the smaller lfsr is wrong with posterior probability lfsr_joint; the
# claim "at least one part has an effect of that sign" is wrong only if both
# parts are, so lfsr_joint is, if anything, conservative.
.bm_add_lfsr_joint <- function(res) {
  key <- paste(res$feature, res$name, sep = "\r")
  min_by_key <- tapply(res$lfsr, key, function(x) {
    if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
  })
  res$lfsr_joint <- as.vector(min_by_key[key])
  res
}
