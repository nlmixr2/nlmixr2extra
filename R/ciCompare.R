#' Compare confidence intervals from different methods
#'
#' Puts the confidence intervals of the fixed effects from several methods next
#' to each other, like the ones from the covariance of the fit, a bootstrap,
#' likelihood profiling or sampling importance resampling (SIR).
#'
#' The first method is the covariance that is active in the fit
#' (`fit$covMethod`), which gives the usual symmetric (Wald) intervals.  Each
#' argument in `...` adds one more method:
#'
#' - `"bootstrap"`: the intervals of [bootstrapFit()] for this fit, which are
#'   percentile intervals unless it was run with `stdErrType = "sd"`
#'
#' - the name of another covariance of the fit, like `"boot200"` or `"r,s"`:
#'   the Wald intervals with that covariance.  They are the names of
#'   `fit$covList`; the fit is not changed.
#'
#' - the result of `profile()`, or of `runLLP()` from 'nlmixr2llp'
#'
#' - the result of `runBootstrap()` from 'nlmixr2boot' or `runSIR()` from
#'   'nlmixr2sir'
#'
#' - another fit of the same model: its estimates and Wald intervals
#'
#' - a data frame or matrix with the parameters as row names and the columns
#'   `lower`, `upper` and optionally `estimate`, on the estimation scale
#'
#' - a matrix with one named column per parameter and one row per sample, on the
#'   estimation scale: percentile intervals
#'
#' Other packages can add their own results with a method for `ciLimits()`.
#'
#' @section Asymmetric intervals:
#'
#' Intervals from a bootstrap, SIR or a profile do not need to be symmetric around
#' the estimate, and both bounds are used as they are.  A covariance only keeps
#' the spread, so `"boot200"` or `"sir"` (the covariance that these methods add to
#' the fit) always gives symmetric intervals on the estimation scale.  To see the
#' asymmetry, use `"bootstrap"` or the result of `runSIR()` instead.
#'
#' The asymmetry is the distance from the estimate to the upper bound divided by
#' the distance to the lower bound: 1 is symmetric, and above 1 the interval
#' reaches further up.  The estimate is the one of the method, so that a shift of
#' the whole interval is in the bias instead.  Back-transformed Wald intervals are
#' asymmetric too, for example with `exp()`; use `backTransform = FALSE` to compare
#' the asymmetry of the methods themselves.
#'
#' @section Bias:
#'
#' The bias is the estimate of a method minus the estimate of the fit, where the
#' estimate of a bootstrap or of samples is their mean.  A relative bias of a few
#' percent is usually not a concern.  It is 0 for methods that only give an
#' interval around the estimate of the fit, like a covariance or a profile.
#'
#' @param fit nlmixr2 fit
#' @param ... methods to compare, see the details.  The names are used as
#'   labels.
#' @param level confidence level.  Profiles and `"bootstrap"` have the level they
#'   were run with, and there is a warning when it is different.
#' @param which parameters to compare, by default all of the estimated fixed
#'   effects and residual error parameters.
#' @param backTransform should the parameters be back-transformed, like with
#'   `exp()` for log-scale parameters?  Otherwise they are on the estimation
#'   scale.
#' @returns `ciCompare()` returns a data frame of class `ciCompare` with one row
#'   per parameter and method and the columns:
#'
#'   - `parameter` and `method`
#'   - `estimate`, `lower` and `upper`
#'   - `bias` and `relBias`: the bias, and the bias in percent of the estimate of
#'     the fit
#'   - `asymmetry`: see the "Asymmetric intervals" section
#'   - `widthRatio`: the width of the interval divided by that of the first
#'     method
#'
#'   Its `plot()` method shows the intervals by parameter.
#' @export
#' @examples
#' \dontrun{
#' one.cmt <- function() {
#'   ini({
#'     tka <- 0.45
#'     tcl <- 1
#'     tv <- 3.45
#'     eta.cl ~ 0.3
#'     eta.v ~ 0.1
#'     add.sd <- 0.7
#'   })
#'   model({
#'     ka <- exp(tka)
#'     cl <- exp(tcl + eta.cl)
#'     v <- exp(tv + eta.v)
#'     linCmt() ~ add(add.sd)
#'   })
#' }
#'
#' fit <- nlmixr2(one.cmt, nlmixr2data::theo_sd, "focei")
#' covMethod <- fit$covMethod
#'
#' withr::with_tempdir({
#'   bootstrapFit(fit, nboot = 50)
#' })
#' nlmixr2est::setCov(fit, covMethod)
#'
#' cmp <- ciCompare(fit, "bootstrap", profile = profile(fit, which = "tka"))
#' cmp
#' plot(cmp)
#' }
ciCompare <- function(fit, ..., level = 0.95, which = NULL, backTransform = TRUE) {
  if (!inherits(fit, "nlmixr2FitCore")) {
    stop("'fit' needs to be a nlmixr2 fit", call. = FALSE)
  }
  checkmate::assertNumber(level, lower = 0.01, upper = 0.9999)
  checkmate::assertFlag(backTransform)
  .est <- .ciEstimates(fit)
  if (is.null(which)) {
    which <- names(.est)
  }
  checkmate::assertSubset(which, names(.est), empty.ok = FALSE)
  .est <- .est[which]
  .trans <- .ciTransform(fit, which, backTransform, parent.frame())

  .items <- list(...)
  .lab <- .ciLabels(.items)
  if (.ciHasCov(fit)) {
    .items <- c(list(fit), .items)
    .lab <- c(fit$covMethod, .lab)
  } else {
    message("'fit' has no covariance, so it has no intervals to compare")
  }
  if (length(.items) == 0L) {
    stop("no confidence intervals to compare", call. = FALSE)
  }
  .lab <- make.unique(.lab)

  .ret <- lapply(seq_along(.items), function(i) {
    .cur <- ciLimits(.items[[i]], fit = fit, level = level, transform = .trans)
    .cur <- .cur[match(which, .cur$parameter), c("estimate", "lower", "upper")]
    if (all(is.na(.cur$lower) & is.na(.cur$upper))) {
      warning("'", .lab[i], "' has no intervals for these parameters", call. = FALSE)
    }
    data.frame(parameter = which, method = .lab[i], .cur, row.names = NULL)
  })
  .ref <- .ciApply(.trans, .est)
  .width <- .ret[[1]]$upper - .ret[[1]]$lower
  .ret <- do.call(
    rbind,
    lapply(.ret, function(x) {
      x$bias <- x$estimate - .ref
      x$relBias <- 100 * x$bias / abs(.ref)
      x$asymmetry <- (x$upper - x$estimate) / (x$estimate - x$lower)
      x$widthRatio <- (x$upper - x$lower) / .width
      # not a parameter of this method
      x[!is.na(x$lower) | !is.na(x$upper), , drop = FALSE]
    })
  )
  .ret <- .ret[order(match(.ret$parameter, which)), , drop = FALSE]
  row.names(.ret) <- NULL
  attr(.ret, "reference") <- stats::setNames(.ref, which)
  attr(.ret, "level") <- level
  class(.ret) <- c("ciCompare", "data.frame")
  .ret
}

#' @rdname ciCompare
#' @param x for `ciLimits()`, a result with confidence intervals; for the
#'   `plot()` method, the result of `ciCompare()`
#' @param transform named list with a function for each parameter, which
#'   changes it from the estimation scale to the scale to compare
#' @returns `ciLimits()` returns a data frame with the columns `parameter`,
#'   `estimate`, `lower` and `upper`, after `transform`.
#' @export
ciLimits <- function(x, fit, level, transform, ...) {
  UseMethod("ciLimits")
}

#' @rdname ciCompare
#' @export
ciLimits.default <- function(x, fit, level, transform, ...) {
  if (!is.null(attr(x, "resampledMat"))) {
    # runSIR()
    return(ciLimits(attr(x, "resampledMat"), fit = fit, level = level, transform = transform))
  }
  if (is.list(x) && is.data.frame(x$results) && all(c("role", "sample") %in% names(x$results))) {
    # runBootstrap()
    .r <- x$results[x$results$role == "sample", , drop = FALSE]
    if (!is.null(.r$minimization_successful)) {
      .r <- .r[.r$minimization_successful %in% 1, , drop = FALSE]
    }
    .r <- as.matrix(.r[, intersect(names(transform), names(.r)), drop = FALSE])
    return(ciLimits(.r, fit = fit, level = level, transform = transform))
  }
  stop("no confidence intervals for an object of class '", class(x)[1], "'", call. = FALSE)
}

#' @export
ciLimits.nlmixr2FitCore <- function(x, fit, level, transform, ...) {
  if (!.ciHasCov(x)) {
    stop("a fit to compare has no covariance", call. = FALSE)
  }
  .ciWald(.ciEstimates(x), x$cov, level, transform, x$ui$mixProbs)
}

#' @export
ciLimits.character <- function(x, fit, level, transform, ...) {
  checkmate::assertString(x)
  if (identical(x, "bootstrap")) {
    return(.ciBootSummary(fit, level, transform))
  }
  .cov <- if (identical(x, fit$covMethod)) fit$cov else fit$covList[[x]]
  if (is.null(.cov)) {
    stop(
      "'fit' does not have the covariance '",
      x,
      "'; it has: ",
      paste(unique(c(fit$covMethod, names(fit$covList))), collapse = "; "),
      call. = FALSE
    )
  }
  .ciWald(.ciEstimates(fit), .cov, level, transform, fit$ui$mixProbs)
}

#' @export
ciLimits.data.frame <- function(x, fit, level, transform, ...) {
  if (!is.null(attr(x, "resampledMat"))) {
    return(ciLimits.default(x, fit = fit, level = level, transform = transform))
  }
  if (all(c("Parameter", "OFV") %in% names(x))) {
    return(.ciProfile(x, fit, level, transform))
  }
  if (!all(c("lower", "upper") %in% names(x))) {
    stop("a data frame of confidence intervals needs the columns 'lower' and 'upper'", call. = FALSE)
  }
  .par <- intersect(names(transform), row.names(x))
  if (length(.par) == 0L) {
    stop("the row names of the confidence intervals are not parameters of the fit", call. = FALSE)
  }
  .est <- if (is.null(x$estimate)) .ciEstimates(fit)[.par] else x[.par, "estimate"]
  .ciFrame(.par, .est, x[.par, "lower"], x[.par, "upper"], transform)
}

#' @export
ciLimits.matrix <- function(x, fit, level, transform, ...) {
  if (all(c("lower", "upper") %in% colnames(x))) {
    return(ciLimits(as.data.frame(x), fit = fit, level = level, transform = transform))
  }
  .par <- intersect(names(transform), colnames(x))
  if (length(.par) == 0L) {
    stop("the columns of the samples are not parameters of the fit", call. = FALSE)
  }
  .p <- c((1 - level) / 2, 1 - (1 - level) / 2)
  do.call(
    rbind,
    lapply(.par, function(n) {
      .v <- .ciApply(rep(transform[n], nrow(x)), x[, n])
      .q <- unname(stats::quantile(.v, .p, na.rm = TRUE))
      data.frame(parameter = n, estimate = mean(.v, na.rm = TRUE), lower = .q[1], upper = .q[2])
    })
  )
}

#' Intervals on the estimation scale as a transformed data frame
#' @param parameter,estimate,lower,upper vectors of the same length
#' @param transform named list of functions
#' @return data frame for `ciLimits()`
#' @noRd
.ciFrame <- function(parameter, estimate, lower, upper, transform) {
  .t <- function(x) .ciApply(transform[parameter], x)
  .low <- .t(lower)
  .up <- .t(upper)
  # a decreasing transformation swaps the bounds, also when one is not known
  .h <- pmax(abs(estimate) * 1e-4, 1e-6)
  .swap <- which(.t(estimate + .h) < .t(estimate - .h))
  data.frame(
    parameter = parameter,
    estimate = .t(estimate),
    lower = replace(.low, .swap, .up[.swap]),
    upper = replace(.up, .swap, .low[.swap]),
    row.names = NULL
  )
}

#' Wald intervals
#' @param est named estimates
#' @param cov covariance matrix
#' @param level confidence level
#' @param transform named list of functions
#' @param mix names of the mixture proportions, which have an interval on the
#'   logit scale, like in the table of the fit
#' @return data frame for `ciLimits()`
#' @noRd
.ciWald <- function(est, cov, level, transform, mix = NULL) {
  .par <- Reduce(intersect, list(names(transform), names(est), colnames(cov)))
  .d <- diag(as.matrix(cov))[match(.par, colnames(cov))]
  .d[.d < 0] <- NA_real_
  .half <- stats::qnorm(1 - (1 - level) / 2) * sqrt(unname(.d))
  .e <- unname(est[.par])
  .low <- .e - .half
  .up <- .e + .half
  .w <- which(.par %in% mix & .e > 0 & .e < 1)
  .j <- .half[.w] / (.e[.w] * (1 - .e[.w]))
  .low[.w] <- stats::plogis(stats::qlogis(.e[.w]) - .j)
  .up[.w] <- stats::plogis(stats::qlogis(.e[.w]) + .j)
  .ciFrame(.par, .e, .low, .up, transform)
}

#' Intervals of `profile()` or `runLLP()`
#' @param x result of `profile()`
#' @inheritParams ciLimits
#' @return data frame for `ciLimits()`, `NA` for a bound that was not found
#' @noRd
.ciProfile <- function(x, fit, level, transform) {
  x <- as.data.frame(x)
  # there is no such column when no bound was found
  .b <- x[!is.na(x[["profileBound"]]), , drop = FALSE]
  .par <- intersect(names(transform), .b$Parameter)
  if (length(.par) == 0L) {
    stop("the profile has no confidence bounds for the parameters to compare", call. = FALSE)
  }
  .level <- stats::pchisq(abs(.b$profileBound[1]), 1)
  .ciWarnLevel("profile", .level, level)
  .bound <- function(n, sign) {
    .v <- .b[[n]][.b$Parameter == n & base::sign(.b$profileBound) == sign]
    if (length(.v) == 0L) NA_real_ else .v[1]
  }
  .ciFrame(
    .par,
    unname(.ciEstimates(fit)[.par]),
    vapply(.par, .bound, numeric(1), sign = -1, USE.NAMES = FALSE),
    vapply(.par, .bound, numeric(1), sign = 1, USE.NAMES = FALSE),
    transform
  )
}

#' Percentile intervals of `bootstrapFit()`
#' @inheritParams ciLimits
#' @return data frame for `ciLimits()`
#' @noRd
.ciBootSummary <- function(fit, level, transform) {
  .s <- fit$bootSummary
  if (is.null(.s)) {
    stop("'fit' has no bootstrap; run 'bootstrapFit()' first", call. = FALSE)
  }
  if (!is.null(.s$ci)) {
    .ciWarnLevel("bootstrap", .s$ci, level)
  }
  .s <- .s$parFixedDf
  .all <- rownames(.s$mean)
  if (is.null(.all)) {
    .all <- row.names(fit$parFixedDf)
  }
  .par <- intersect(names(transform), .all)
  .w <- match(.par, .all)
  .ret <- .ciFrame(
    .par,
    unname(.s$mean[.w, 1]),
    unname(.s$confLower[.w, 1]),
    unname(.s$confUpper[.w, 1]),
    transform
  )
  # the mean of the back-transformed estimates, not the back-transformed mean
  .bt <- .ciApply(transform[.par], unname(.ciEstimates(fit)[.par]))
  .isBt <- abs(.bt - unname(.ciEstimates(fit)[.par])) > 1e-8
  .ret$estimate[.isBt] <- unname(.s$mean[.w, 2])[.isBt]
  .ret
}

#' Warn when intervals have another confidence level
#' @param what name of the method
#' @param is,asked confidence levels
#' @return nothing, called for the warning
#' @noRd
.ciWarnLevel <- function(what, is, asked) {
  if (abs(is - asked) > 1e-3) {
    warning(
      "the ",
      what,
      " intervals are for a level of ",
      signif(is, 3),
      ", not ",
      asked,
      call. = FALSE
    )
  }
}

#' Estimated fixed effects and residual error parameters
#' @param fit nlmixr2 fit
#' @return named vector, without the fixed parameters
#' @noRd
.ciEstimates <- function(fit) {
  .i <- fit$ui$iniDf
  .i <- .i$name[!is.na(.i$ntheta) & !.i$fix]
  .e <- nlmixr2est::fixef(fit)
  .e[intersect(names(.e), .i)]
}

#' Does the fit have a covariance?
#' @param fit nlmixr2 fit
#' @return `TRUE` or `FALSE`
#' @noRd
.ciHasCov <- function(fit) {
  is.matrix(fit$cov) && !is.null(colnames(fit$cov))
}

#' Functions that back-transform the parameters
#' @param fit nlmixr2 fit
#' @param which names of the parameters
#' @param backTransform `FALSE` to leave them as they are
#' @param envir where to look for a `backTransform()` function of the model
#' @return named list of functions
#' @noRd
.ciTransform <- function(fit, which, backTransform, envir) {
  .cur <- fit$ui$muRefCurEval
  .ini <- fit$ui$iniDf
  .ret <- lapply(which, function(n) {
    if (!backTransform) {
      return(identity)
    }
    .f <- .ini$backTransform[match(n, .ini$name)]
    if (length(.f) == 1L && !is.na(.f)) {
      .fun <- get0(.f, envir = envir, mode = "function")
      if (is.null(.fun)) {
        warning("'", n, "' is not back-transformed, since '", .f, "()' was not found", call. = FALSE)
        .fun <- identity
      }
      return(.fun)
    }
    .w <- match(n, .cur$parameter)
    .low <- if (is.na(.w) || is.na(.cur$low[.w])) 0 else .cur$low[.w]
    .hi <- if (is.na(.w) || is.na(.cur$hi[.w])) 1 else .cur$hi[.w]
    switch(
      if (is.na(.w)) "" else .cur$curEval[.w],
      exp = exp,
      expit = function(x) rxode2::expit(x, .low, .hi),
      probitInv = function(x) rxode2::probitInv(x, .low, .hi),
      identity
    )
  })
  stats::setNames(.ret, which)
}

#' Apply each function to its value
#' @param transform list of functions
#' @param x vector of the same length
#' @return numeric vector
#' @noRd
.ciApply <- function(transform, x) {
  vapply(seq_along(x), function(i) if (is.na(x[[i]])) NA_real_ else as.numeric(transform[[i]](x[[i]])), numeric(1))
}

#' Labels of the methods
#' @param items list of methods
#' @return the names, or a description of the methods without a name
#' @noRd
.ciLabels <- function(items) {
  .n <- names(items)
  vapply(
    seq_along(items),
    function(i) {
      if (!is.null(.n) && nzchar(.n[i])) {
        return(.n[i])
      }
      .x <- items[[i]]
      if (is.character(.x) && length(.x) == 1L) {
        .x
      } else if (inherits(.x, "nlmixr2FitCore")) {
        paste0("fit (", .x$covMethod, ")")
      } else if (is.data.frame(.x) && all(c("Parameter", "OFV") %in% names(.x))) {
        "profile"
      } else if (!is.null(attr(.x, "resampledMat"))) {
        "SIR"
      } else {
        paste("method", i)
      }
    },
    character(1)
  )
}

#' @export
print.ciCompare <- function(x, ..., digits = 3) {
  print(as.data.frame(x), ..., digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname ciCompare
#' @export
plot.ciCompare <- function(x, ...) {
  .df <- as.data.frame(x)
  .df$parameter <- factor(.df$parameter, unique(.df$parameter))
  .df$method <- factor(.df$method, rev(unique(.df$method)))
  .ref <- attr(x, "reference")
  .ref <- .ref[names(.ref) %in% .df$parameter]
  .ref <- data.frame(parameter = factor(names(.ref), levels(.df$parameter)), estimate = unname(.ref))
  ggplot2::ggplot(.df, ggplot2::aes(x = .data$estimate, y = .data$method)) +
    ggplot2::geom_vline(
      data = .ref,
      ggplot2::aes(xintercept = .data$estimate),
      linetype = "dashed",
      colour = "grey50"
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
      width = 0.25,
      orientation = "y"
    ) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(ggplot2::vars(.data$parameter), scales = "free_x") +
    ggplot2::labs(x = paste0("Estimate and ", 100 * attr(x, "level"), "% confidence interval"), y = NULL)
}
