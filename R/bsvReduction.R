#' Compare the random effect variances of two fits
#'
#' Calculates how much the variance of each random effect that is in both fits
#' changes, for example after adding a covariate.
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
#' @param base the reference fit, for example without the covariate
#' @param fit the fit to compare with `base`
#' @returns A data frame with one row per shared random effect and the columns:
#'
#'   - `level`: the variability level, `"id"` for between-subject variability
#'   - `eta`: the name of the random effect
#'   - `varBase`, `varFit`: the variance in `base` and in `fit`
#'   - `reduction`: the reduction of the variance in percent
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
  if (.nobs[1] != .nobs[2]) {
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
  data.frame(
    level = .base$level[.w],
    eta = .base$eta[.w],
    varBase = .varBase,
    varFit = .varFit,
    reduction = .red
  )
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
