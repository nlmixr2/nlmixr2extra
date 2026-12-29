#' Compare the random effect variances and objective functions of two fits
#'
#' Calculates how much the variance of each random effect that is in both fits
#' changes, for example after adding a covariate, and how much the objective
#' function value (OFV) changes.
#'
#' The random effects are matched by name and variability level, so
#' between-occasion variability is compared too.  Random effects that are in
#' only one of the fits are listed in a message.
#'
#' The reduction is `100*(1 - varFit/varBase)`: a percentage of the variance,
#' not of the standard deviation or the CV%.  It is negative when the variance
#' increases, and `NA` when the variance in `base` is (nearly) zero.
#'
#' There is a warning when the fits have a different number of observations, or
#' when a random effect is transformed differently in the two models (like
#' additive and log-normal), because the variances are then not comparable.
#'
#' The change in OFV and its p-value follow 'nlmixr2scm'.  The change is `fit`
#' minus `base`, so a negative value is an improvement.  The p-value is from a
#' one-sided likelihood ratio test of the larger model against the smaller one;
#' it is 1 when the larger model does not have the lower OFV.  The degrees of
#' freedom are the difference in the number of estimated parameters.
#'
#' The test assumes that one model is nested in the other, which is not
#' checked.  There is no p-value when both have the same number of estimated
#' parameters.  When the fits have a different number of observations, or their
#' OFVs are different types (like FOCEi and Gaussian quadrature), the change in
#' OFV is `NA` too.  Use [nlmixr2est::setOfv()] to give both fits the same type.
#' Only the name of the type (`fit$ofvType`) is compared, and some methods share
#' one, like "foce" and "focep" or REML and ML with "nlme".  Use the same method
#' for both fits.
#'
#' @param base the reference fit, for example without the covariate
#' @param fit the fit to compare with `base`
#' @returns A data frame of class `bsvReduction` with one row per shared random
#'   effect and the columns:
#'
#'   - `level`: the variability level, `"id"` for between-subject variability
#'   - `eta`: the name of the random effect
#'   - `varBase`, `varFit`: the variance in `base` and in `fit`
#'   - `reduction`: the reduction of the variance in percent
#'   - `deltObjf`: the change in OFV between the fits, the same in every row
#'
#'   The attributes `objfBase`, `objfFit`, `deltObjf`, `dof` and `pchisqr` have
#'   the OFV of each fit, the change, the degrees of freedom (negative when `fit`
#'   is the smaller model) and the p-value.
#'   They are shown below the table when it is printed.
#' @export
#' @examples
#' \dontrun{
#' one.cmt <- function() {
#'   ini({
#'     tka <- 0.45
#'     tcl <- 1
#'     tv <- 3.45
#'     eta.ka ~ 0.6
#'     eta.cl ~ 0.3
#'     eta.v ~ 0.1
#'     add.sd <- 0.7
#'   })
#'   model({
#'     ka <- exp(tka + eta.ka)
#'     cl <- exp(tcl + eta.cl)
#'     v <- exp(tv + eta.v)
#'     linCmt() ~ add(add.sd)
#'   })
#' }
#'
#' fitBase <- nlmixr2(one.cmt, nlmixr2data::theo_sd, "focei")
#'
#' fitWt <- fitBase |>
#'   model(v <- exp(tv + eta.v + cov.wt.v * log(WT / 70))) |>
#'   ini(cov.wt.v = 1) |>
#'   nlmixr2(nlmixr2data::theo_sd, "focei")
#'
#' bsvReduction(fitBase, fitWt)
#' }
bsvReduction <- function(base, fit) {
  .base <- .bsvVariance(base, "base")
  .fit <- .bsvVariance(fit, "fit")
  .keyBase <- paste(.base$level, .base$eta, sep = "\r")
  .keyFit <- paste(.fit$level, .fit$eta, sep = "\r")
  .m <- match(.keyBase, .keyFit)
  .w <- which(!is.na(.m))
  if (length(.w) == 0L) {
    stop("the fits have no random effects in common", call. = FALSE)
  }
  .bsvOnlyIn(.base$eta[is.na(.m)], "base")
  .bsvOnlyIn(.fit$eta[!(.keyFit %in% .keyBase)], "fit")
  .m <- .m[.w]
  .nobs <- c(stats::nobs(base), stats::nobs(fit))
  .sameData <- .nobs[1] == .nobs[2]
  if (!.sameData) {
    warning(
      "the fits have a different number of observations (",
      .nobs[1],
      " and ",
      .nobs[2],
      ")",
      call. = FALSE
    )
  }
  .diff <- .base$eta[.w][.base$eval[.w] != .fit$eval[.m]]
  if (length(.diff) > 0L) {
    warning(
      "transformed differently in the two models, so the variances are not comparable: ",
      paste(.diff, collapse = ", "),
      call. = FALSE
    )
  }
  .varBase <- .base$var[.w]
  .varFit <- .fit$var[.m]
  .red <- 100 * (1 - .varFit / .varBase)
  .red[.varBase < sqrt(.Machine$double.eps)] <- NA_real_
  .objf <- .bsvObjf(base, fit, .sameData)
  .ret <- data.frame(
    level = .base$level[.w],
    eta = .base$eta[.w],
    varBase = .varBase,
    varFit = .varFit,
    reduction = .red,
    deltObjf = .objf$deltObjf
  )
  attributes(.ret) <- c(attributes(.ret), .objf)
  class(.ret) <- c("bsvReduction", "data.frame")
  .ret
}

#' Print the comparison of two fits
#' @param x result of `bsvReduction()`
#' @param ... passed to the `print()` method for data frames
#' @return `x`, invisibly
#' @export
#' @noRd
print.bsvReduction <- function(x, ...) {
  print(as.data.frame(x), ...)
  .delt <- attr(x, "deltObjf")
  if (is.null(.delt) || !identical(unique(x$deltObjf), .delt)) {
    # some functions drop the attributes, and `rbind()` keeps the ones of the
    # first comparison
    return(invisible(x))
  }
  cat(sprintf("\nOFV    : base %.3f -> fit %.3f", attr(x, "objfBase"), attr(x, "objfFit")))
  .p <- attr(x, "pchisqr")
  .dof <- attr(x, "dof")
  if (is.na(.delt)) {
    cat(" (not comparable)\n")
  } else if (is.na(.p)) {
    cat(sprintf(" (dOFV %.3f)\np-value: none, the models have the same number of estimated parameters\n", .delt))
  } else {
    .p <- if (.p < 0.0001) "< 0.0001" else sprintf("%.4f", .p)
    cat(sprintf(" (dOFV %.3f)\np-value: %s (likelihood ratio test, df = %d)\n", .delt, .p, abs(.dof)))
  }
  invisible(x)
}

#' Change in objective function between two fits, with the conventions of nlmixr2scm
#' @param base,fit nlmixr2 fits
#' @param sameData do the fits have the same number of observations?
#' @return list with `objfBase`, `objfFit`, `deltObjf` (`fit` minus `base`),
#'   `dof` (negative when `fit` is the smaller model) and `pchisqr`
#' @noRd
.bsvObjf <- function(base, fit, sameData) {
  # the objective function is first, since it can be calculated on demand and
  # then sets the type
  .ret <- list(objfBase = base$objf, objfFit = fit$objf)
  .type <- c(.bsvOfvType(base), .bsvOfvType(fit))
  .same <- sameData
  if (!identical(tolower(.type[1]), tolower(.type[2]))) {
    .same <- FALSE
    warning(
      "the fits have different types of objective functions (",
      .type[1],
      " and ",
      .type[2],
      "), so they are not compared; see 'setOfv()'",
      call. = FALSE
    )
  } else if (sameData && !.bsvSameConstant(base, fit)) {
    .same <- FALSE
    warning(
      "the objective functions leave out different constants (like 'adjObf'), so they are not compared",
      call. = FALSE
    )
  }
  .ret$deltObjf <- if (.same) .ret$objfFit - .ret$objfBase else NA_real_
  .ret$dof <- .bsvNpar(fit) - .bsvNpar(base)
  .ret$pchisqr <- .bsvPchisqr(.ret$deltObjf, .ret$dof)
  .ret
}

#' Type of the objective function
#' @param fit nlmixr2 fit
#' @return the type, `"unknown"` when the fit does not have it
#' @noRd
.bsvOfvType <- function(fit) {
  .type <- fit$ofvType
  if (length(.type) != 1L || is.na(.type)) "unknown" else .type
}

#' Is the objective function the same distance from -2 log-likelihood in both fits?
#' @param base,fit nlmixr2 fits
#' @return `FALSE` when they differ, `TRUE` otherwise, also when it is not known
#' @noRd
.bsvSameConstant <- function(base, fit) {
  .const <- function(x) x$objf + 2 * as.numeric(stats::logLik(x))
  !isTRUE(abs(.const(fit) - .const(base)) > 0.01)
}

#' Number of estimated parameters
#'
#' This is not from `logLik()`, whose degrees of freedom leave out the
#' mu-referenced parameters for methods like "mfocei".
#' @param fit nlmixr2 fit
#' @return number of parameters that are not fixed
#' @noRd
.bsvNpar <- function(fit) {
  sum(!fit$ui$iniDf$fix)
}

#' One-sided likelihood ratio test
#' @param deltObjf change in objective function
#' @param dof change in the number of estimated parameters
#' @return p-value, 1 when the larger model is not better and `NA` when there is
#'   no test
#' @noRd
.bsvPchisqr <- function(deltObjf, dof) {
  if (is.na(deltObjf) || dof == 0L) {
    return(NA_real_)
  }
  .stat <- -sign(dof) * deltObjf
  if (.stat <= 0) {
    return(1)
  }
  stats::pchisq(.stat, df = abs(dof), lower.tail = FALSE)
}

#' Variances of the random effects of a fit
#' @param fit nlmixr2 fit
#' @param arg argument name for the error messages
#' @return data frame with the `level`, `eta`, `var` and transformation (`eval`)
#' @noRd
.bsvVariance <- function(fit, arg) {
  if (!inherits(fit, "nlmixr2FitCore")) {
    stop("'", arg, "' needs to be a nlmixr2 fit", call. = FALSE)
  }
  .omega <- fit$omega
  if (is.null(.omega)) {
    stop("'", arg, "' has no random effects", call. = FALSE)
  }
  if (!is.list(.omega)) {
    .omega <- list(id = .omega)
  }
  .ret <- do.call(
    rbind,
    lapply(names(.omega), function(.level) {
      .o <- .omega[[.level]]
      data.frame(level = .level, eta = rownames(.o), var = unname(diag(.o)))
    })
  )
  .cur <- fit$ui$muRefCurEval
  .ret$eval <- .cur$curEval[match(.ret$eta, .cur$parameter)]
  .ret$eval[is.na(.ret$eval)] <- ""
  .ret
}

#' Message about the random effects in only one of the fits
#' @param eta names of the random effects
#' @param arg argument name of the fit
#' @return nothing, called for the message
#' @noRd
.bsvOnlyIn <- function(eta, arg) {
  if (length(eta) > 0L) {
    message("only in '", arg, "', not compared: ", paste(eta, collapse = ", "))
  }
  invisible()
}
