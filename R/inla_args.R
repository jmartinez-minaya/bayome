# Extra arguments for INLA::inla() (`inla_args` of bayome()).

# Arguments that bayome sets itself: they define the model, the priors and
# the threads, or would break the posterior summaries.
.bm_inla_reserved <- c(
  "formula", "data", "family", "Ntrials", "scale", "E", "offset", "weights",
  "strata", "lp.scale", "link.covariates", "control.family", "control.fixed",
  "control.predictor", "control.mode", "control.lp.scale", "num.threads",
  "only.hyperparam", ".parent.frame")

# Elements of the control lists that bayome sets itself; the others are
# merged with bayome's settings.
.bm_inla_protected <- list(control.compute = "config", control.inla = "int.strategy")

# Checks `inla_args`. `allowed`: the arguments of INLA::inla().
.bm_check_inla_args <- function(inla_args, allowed) {
  if (!is.list(inla_args)) {
    stop("`inla_args` must be a named list of arguments for INLA::inla().",
         call. = FALSE)
  }
  if (!length(inla_args)) return(invisible(NULL))
  nm <- names(inla_args)
  if (is.null(nm) || any(is.na(nm) | nm == "") || anyDuplicated(nm)) {
    stop("All elements of `inla_args` must have distinct names.", call. = FALSE)
  }
  unknown <- setdiff(nm, allowed)
  if (length(unknown)) {
    stop(sprintf("`inla_args` has arguments that INLA::inla() does not know: %s.",
                 paste(unknown, collapse = ", ")), call. = FALSE)
  }
  hint <- c(num.threads = " (use `cores`)", control.fixed = " (use `prior = bm_prior()`)",
            control.family = " (use `prior = bm_prior()`)")
  bad <- intersect(nm, .bm_inla_reserved)
  if (length(bad)) {
    h <- hint[bad]
    h[is.na(h)] <- ""
    stop(sprintf("`inla_args` cannot set arguments that bayome sets itself: %s.",
                 paste0(bad, h, collapse = ", ")), call. = FALSE)
  }
  for (ctrl in names(.bm_inla_protected)) {
    if (!ctrl %in% nm) next
    if (!is.list(inla_args[[ctrl]])) {
      stop(sprintf("`inla_args$%s` must be a list.", ctrl), call. = FALSE)
    }
    fixed <- intersect(names(inla_args[[ctrl]]), .bm_inla_protected[[ctrl]])
    if (length(fixed)) {
      stop(sprintf("`inla_args$%s` cannot set %s, which bayome sets itself%s.", ctrl,
                   paste0("`", fixed, "`", collapse = ", "),
                   if (ctrl == "control.inla") " (use `int_strategy`)" else ""),
           call. = FALSE)
    }
  }
  invisible(NULL)
}

# bayome's arguments for INLA::inla() (`args`) with the user's (`user`):
# control.compute and control.inla are merged element by element, the other
# arguments are added or replaced (`verbose`, for example).
.bm_merge_inla_args <- function(args, user) {
  for (nm in names(user)) {
    args[[nm]] <- if (nm %in% names(.bm_inla_protected) && !is.null(args[[nm]])) {
      utils::modifyList(args[[nm]], user[[nm]])
    } else {
      user[[nm]]
    }
  }
  args
}

# Calls INLA::inla() with `args`. The values are passed by name from an
# environment, not inlined into the call, so INLA's record of the call stays
# small (an inlined data set would be deparsed). `Ntrials` and `scale` are
# columns of the data.
.bm_call_inla <- function(args) {
  env <- list2env(args, parent = environment())
  cl <- as.call(c(list(quote(INLA::inla)),
                  sapply(names(args), as.name, simplify = FALSE),
                  list(Ntrials = quote(.bm_ntrials), scale = quote(.bm_scale))))
  eval(cl, env)
}
