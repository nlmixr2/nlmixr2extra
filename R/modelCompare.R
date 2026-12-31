#' Compare the objective functions and information criteria of several fits
#'
#' Puts the usual model selection criteria of two or more fits in one table: the
#' objective function value (OFV), the likelihood ratio test against a reference
#' model, the Akaike and Bayesian information criteria (AIC and BIC) and the
#' Akaike weights.
#'
#' The change in OFV, the degrees of freedom and the p-value are calculated like
#' in [bsvReduction()] and 'nlmixr2scm': the change is the model minus the
#' reference, so a negative value is an improvement, and the test is one-sided,
#' for the larger model against the smaller one.
#'
#' The likelihood ratio test assumes that one of the models is nested in the
#' other, which is not checked.  Only use AIC and BIC for models that are not
#' nested.  There is no p-value for models with the same number of estimated
#' parameters as the reference.
#'
#' Fits can only be compared when they have the same data and the same type of
#' OFV.  There is a warning for each fit that has a different number of
#' observations or subjects, different observed values (like log-transformed
#' ones) or another type of OFV than the reference; it is then left out of the
#' differences, tests and weights.  Use
#' [nlmixr2est::setOfv()] to give the fits the same type of OFV.  Some methods
#' share a type, like "foce" and "focep", so use the same method for all fits.
#' A model without random effects has the type "Pop"; use `setOfv(fit, "focei")`
#' to compare it with a FOCEi fit.
#'
#' @section Variances and boundaries:
#'
#' A variance cannot be negative, so testing if it is zero is a test on the
#' boundary, where the usual chi-square distribution gives a p-value that is too
#' large.  When the larger model has exactly one more variance, `pBoundary` is
#' the p-value from an equal mixture of the chi-square distributions with `dof`
#' and `dof - 1` degrees of freedom (Self and Liang 1987, Stram and Lee 1994);
#' for one degree of freedom it is half of `pchisqr`.  The variances are those of
#' the random effects and of the residual errors (additive, proportional, power,
#' log-normal, logit-normal and probit-normal).
#'
#' With more than one additional variance the mixture depends on the model, so
#' `pBoundary` is `NA`.  `pchisqr` is then conservative.
#'
#' `boundary` and `pBoundary` are both `NA` when it is not clear if the additional
#' variance is tested to be zero, for example when one variance is split into two
#' (which tests if they are equal), when a random effect has another name in the
#' larger model, or when the exponent of a power error is added too.
#'
#' @param ... two or more nlmixr2 fits, or lists of fits.  The names are used as
#'   the names of the models.
#' @param ref the reference model for the likelihood ratio test: its name or
#'   number
#' @returns A data frame of class `modelCompare` with one row per model and the
#'   columns:
#'
#'   - `model`: the name of the model
#'   - `objf`: the OFV
#'   - `nPar`: the number of estimated parameters
#'   - `deltObjf`: the change in OFV from the reference
#'   - `dof`: the change in the number of estimated parameters, negative for a
#'     model that is smaller than the reference
#'   - `pchisqr`: the p-value of the likelihood ratio test
#'   - `boundary`: the number of variances that are tested to be zero, `NA` when
#'     this is not clear
#'   - `pBoundary`: the p-value that accounts for the boundary, `NA` when no
#'     variance or more than one is tested, or when this is not clear
#'   - `AIC`, `deltAIC`: the AIC, and the difference from the lowest AIC
#'   - `wAIC`: the Akaike weight, the relative support for the model in this set
#'   - `BIC`, `deltBIC`: the BIC, and the difference from the lowest BIC
#'
#'   The name of the reference is in the attribute `ref`.
#' @references
#' Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood
#' estimators and likelihood ratio tests under nonstandard conditions. Journal
#' of the American Statistical Association 82(398), 605-610.
#'
#' Stram DO, Lee JW (1994). Variance components testing in the longitudinal
#' mixed effects model. Biometrics 50(4), 1171-1177.
#' @seealso [bsvReduction()] for the change in the random effect variances,
#'   [getMinAICFit()] to select the fit with the lowest AIC and
#'   [nlmixr2est::nlmixr2ModelAverage()] to average the predictions of the models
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
#' fitComb <- fitBase |>
#'   model(linCmt() ~ add(add.sd) + prop(prop.sd)) |>
#'   ini(prop.sd = 0.1) |>
#'   nlmixr2(nlmixr2data::theo_sd, "focei")
#'
#' modelCompare(base = fitBase, "WT on V" = fitWt, "combined error" = fitComb)
#' }
modelCompare <- function(..., ref = 1L) {
  .fits <- .fitFlatten(list(...))
  if (length(.fits) < 2L) {
    stop("at least two fits are needed for a comparison", call. = FALSE)
  }
  .names <- .modelCompareNames(names(.fits), length(.fits), as.list(substitute(list(...)))[-1L])
  .sum <- Map(.fitSummary, .fits, .names)
  .ref <- .modelCompareRef(ref, .names)
  if (is.na(.sum[[.ref]]$objf)) {
    stop("'", .names[.ref], "' has no objective function value, so it cannot be the reference", call. = FALSE)
  }
  .differ <- lapply(.sum, function(x) .fitDiffer(.sum[[.ref]], x))
  .same <- lengths(.differ) == 0L
  for (.i in which(!.same)) {
    warning(
      "'",
      .names[.i],
      "' is not compared with '",
      .names[.ref],
      "', since they have ",
      paste(.differ[[.i]], collapse = " and "),
      call. = FALSE
    )
  }
  .lrt <- do.call(
    rbind,
    Map(function(x, same) as.data.frame(.fitLrt(.sum[[.ref]], x, same)), .sum, .same)
  )
  # the reference itself is not tested
  .lrt[.ref, c("deltObjf", "dof", "boundary")] <- 0
  .get <- function(what) vapply(.sum, function(x) as.numeric(x[[what]]), numeric(1))
  .aic <- .get("aic")
  .bic <- .get("bic")
  .deltAIC <- .fitDeltaMin(.aic, .same)
  .w <- exp(-0.5 * .deltAIC)
  .ret <- data.frame(
    model = .names,
    objf = .get("objf"),
    nPar = as.integer(.get("df")),
    .lrt[, c("deltObjf", "dof", "pchisqr", "boundary", "pBoundary")],
    AIC = .aic,
    deltAIC = .deltAIC,
    wAIC = .w / sum(.w, na.rm = TRUE),
    BIC = .bic,
    deltBIC = .fitDeltaMin(.bic, .same),
    row.names = NULL
  )
  attr(.ret, "ref") <- .names[.ref]
  class(.ret) <- c("modelCompare", "data.frame")
  .ret
}

#' Print the comparison of fits
#' @param x result of `modelCompare()`
#' @param ... passed to the `print()` method for data frames
#' @param row.names print the row names?
#' @return `x`, invisibly
#' @export
#' @noRd
print.modelCompare <- function(x, ..., row.names = FALSE) {
  .df <- as.data.frame(x)
  # only show the boundary when there is one
  .bound <- .df$boundary
  if (!any(.bound > 0, na.rm = TRUE)) {
    .df <- .df[, !(names(.df) %in% c("boundary", "pBoundary")), drop = FALSE]
  }
  for (.n in intersect(names(.df), c("pchisqr", "pBoundary"))) {
    .df[[.n]] <- .fitFormatP(.df[[.n]])
  }
  .digits <- c(objf = 2, deltObjf = 2, dof = 0, AIC = 2, deltAIC = 2, wAIC = 3, BIC = 2, deltBIC = 2)
  for (.n in intersect(names(.df), names(.digits))) {
    .df[[.n]] <- .fitFormat(.df[[.n]], .digits[[.n]])
  }
  print(.df, ..., row.names = row.names)
  .ref <- attr(x, "ref")
  if (!is.null(.ref) && !is.null(x$deltObjf)) {
    cat("\nLikelihood ratio tests against '", .ref, "', only valid for nested models\n", sep = "")
  }
  if (any(.bound > 1, na.rm = TRUE)) {
    cat("No pBoundary for more than one variance: pchisqr is conservative\n")
  }
  invisible(x)
}

#' Names of the models
#' @param names names of the fits, or `NULL`
#' @param n number of fits
#' @param args the arguments as they were written
#' @return unique names: the given name, otherwise the argument when it is the
#'   name of an object, otherwise the number of the model
#' @noRd
.modelCompareNames <- function(names, n, args) {
  if (is.null(names)) {
    names <- rep("", n)
  }
  .w <- which(!nzchar(names))
  if (length(args) == n) {
    # without lists of fits, each argument is one fit
    .sym <- vapply(args, is.symbol, logical(1))
    names[.w] <- ifelse(.sym[.w], vapply(args[.w], function(x) deparse(x)[1], character(1)), "")
    .w <- which(!nzchar(names))
  }
  names[.w] <- paste("model", .w)
  make.unique(names)
}

#' Number of the reference model
#' @param ref name or number
#' @param names names of the models
#' @return number of the reference model
#' @noRd
.modelCompareRef <- function(ref, names) {
  if (is.character(ref)) {
    checkmate::assertChoice(ref, names)
    return(match(ref, names))
  }
  checkmate::assertInt(ref, lower = 1, upper = length(names))
  as.integer(ref)
}

# Shared by the functions that compare fits ----

#' Flatten fits and lists of fits to one list
#' @param args list of fits, failed fits (`try-error`) and lists of them
#' @return list of fits, which keeps the names
#' @noRd
.fitFlatten <- function(args) {
  .ret <- list()
  for (.i in seq_along(args)) {
    .arg <- args[[.i]]
    if (inherits(.arg, "nlmixr2FitCore") || !is.list(.arg)) {
      .arg <- args[.i]
    }
    .ret <- c(.ret, .arg)
  }
  .ret
}

#' What is needed of a fit to compare it with another one
#' @param fit nlmixr2 fit
#' @param arg name of the fit for the error message
#' @return list with the `objf`, its `type` (`"unknown"` when the fit does not
#'   have it) and the constant `const` that it leaves out of -2 log-likelihood,
#'   `aic`, `bic`, `df` (the number of estimated parameters), `nobs`, `nsub`, the
#'   sorted observations `dv` and the variances `var`
#' @noRd
.fitSummary <- function(fit, arg) {
  if (!inherits(fit, "nlmixr2FitCore")) {
    stop("'", arg, "' needs to be a nlmixr2 fit", call. = FALSE)
  }
  # the objective function is first, since it can be calculated on demand and
  # then sets the type
  .ret <- list(objf = fit$objf)
  .ret$type <- fit$ofvType
  if (length(.ret$type) != 1L || is.na(.ret$type)) {
    .ret$type <- "unknown"
  }
  .ret$nobs <- stats::nobs(fit)
  # not from the degrees of freedom of `logLik()` (or `AIC()` and `BIC()`): they
  # left out the mu-referenced parameters for methods like "mfocei"
  .ret$df <- sum(!fit$ui$iniDf$fix)
  .m2ll <- -2 * as.numeric(stats::logLik(fit))
  .ret$const <- .m2ll - .ret$objf
  .ret$aic <- .m2ll + 2 * .ret$df
  .ret$bic <- .m2ll + log(.ret$nobs) * .ret$df
  .ret$nsub <- fit$nsub
  .ret$dv <- .fitDv(fit$origData, .ret$nobs)
  .ret$var <- .fitVariances(fit$ui$iniDf)
  .ret
}

#' Observed values in the data of a fit
#' @param data the data
#' @param nobs number of observations of the fit
#' @return sorted observations, `NULL` when they cannot be told apart from the
#'   other records
#' @noRd
.fitDv <- function(data, nobs) {
  if (!is.data.frame(data)) {
    return(NULL)
  }
  data <- as.data.frame(data)
  names(data) <- tolower(names(data))
  if (!is.numeric(data$dv)) {
    return(NULL)
  }
  .obs <- rep(TRUE, nrow(data))
  if (!is.null(data$evid)) {
    .obs <- data$evid %in% c(0, "0")
  } else if (!is.null(data$amt)) {
    .obs <- data$amt %in% c(0, NA)
  }
  if (!is.null(data$mdv)) {
    .obs <- .obs & !(data$mdv %in% 1)
  }
  .dv <- sort(data$dv[.obs])
  if (length(.dv) == nobs) .dv else NULL
}

#' Variance parameters of a model
#' @param iniDf the `iniDf` of the model
#' @return data frame of the variances (or standard deviations) that are not
#'   fixed to zero: the `name`, the `endpoint` (`NA` for a random effect), the
#'   type of residual error `err` and if it is `fix`ed.  The attribute `power` is
#'   the number of estimated exponents of power errors.
#' @noRd
.fitVariances <- function(iniDf) {
  .err <- sub("^(prop|pow)[TF]?$", "prop", iniDf$err)
  .isErr <- .err %in% c("add", "prop", "lnorm", "logitNorm", "probitNorm")
  .isEta <- !is.na(iniDf$neta1) & iniDf$neta1 == iniDf$neta2
  .w <- which((.isEta | .isErr) & !(iniDf$fix & iniDf$est == 0))
  .ret <- data.frame(
    name = iniDf$name[.w],
    endpoint = ifelse(.isErr, iniDf$condition, NA_character_)[.w],
    err = .err[.w],
    fix = iniDf$fix[.w]
  )
  attr(.ret, "power") <- sum(grepl("^pow[TF]?2$", iniDf$err) & !iniDf$fix)
  .ret
}

#' Why two fits cannot be compared
#' @param base,fit results of `.fitSummary()`
#' @return the differences, empty when the objective functions can be compared
#' @noRd
.fitDiffer <- function(base, fit) {
  .and <- function(what) paste0(" (", base[[what]], " and ", fit[[what]], ")")
  .ret <- character(0)
  if (base$nobs != fit$nobs) {
    .ret <- c(.ret, paste0("a different number of observations", .and("nobs")))
  } else if (!identical(as.numeric(base$nsub), as.numeric(fit$nsub))) {
    .ret <- c(.ret, paste0("a different number of subjects", .and("nsub")))
  } else if (!is.null(base$dv) && !is.null(fit$dv) && !isTRUE(all.equal(base$dv, fit$dv))) {
    .ret <- c(.ret, "different observed values")
  }
  if (tolower(base$type) != tolower(fit$type)) {
    .ret <- c(.ret, paste0("different types of objective functions", .and("type"), ", see 'setOfv()'"))
  } else if (length(.ret) == 0L && isTRUE(abs(base$const - fit$const) > 0.01)) {
    # with other data the constants are different too
    .ret <- "objective functions that leave out different constants (like 'adjObf')"
  }
  .ret
}

#' Likelihood ratio test of two fits, with the conventions of nlmixr2scm
#' @param base,fit results of `.fitSummary()`
#' @param same can the objective functions be compared?
#' @return list with `objfBase`, `objfFit`, `deltObjf` (`fit` minus `base`),
#'   `dof` (negative when `fit` is the smaller model), `pchisqr`, `boundary` (the
#'   number of variances that are tested to be zero) and `pBoundary`
#' @noRd
.fitLrt <- function(base, fit, same = length(.fitDiffer(base, fit)) == 0L) {
  .ret <- list(
    objfBase = base$objf,
    objfFit = fit$objf,
    deltObjf = if (same) fit$objf - base$objf else NA_real_,
    dof = as.integer(fit$df - base$df)
  )
  .ret$pchisqr <- .fitPchisqr(.ret$deltObjf, .ret$dof)
  .ret$boundary <- if (.ret$dof < 0L) .fitBoundary(fit$var, base$var) else .fitBoundary(base$var, fit$var)
  if (.ret$dof == 0L) {
    # there is no test
    .ret$boundary <- 0L
  } else if (isTRUE(.ret$boundary > abs(.ret$dof))) {
    # the models are not nested
    .ret$boundary <- NA_integer_
  }
  .ret$pBoundary <- if (.ret$boundary %in% 1L) {
    .fitPchisqr(.ret$deltObjf, .ret$dof, boundary = TRUE)
  } else {
    NA_real_
  }
  .ret
}

#' Number of variances that are zero in the smaller model
#' @param small,large results of `.fitVariances()`
#' @return number of variances, `NA` when it is not clear if they are zero in the
#'   smaller model
#' @noRd
.fitBoundary <- function(small, large) {
  .eta <- function(x) x[is.na(x$endpoint), , drop = FALSE]
  .res <- function(x) x[!is.na(x$endpoint), , drop = FALSE]
  .key <- function(x) paste(x$endpoint, x$err)
  .resSmall <- .res(small)
  .resLarge <- .res(large)
  .nEta <- .fitAdded(.eta(small)$name, .eta(large)$name, .eta(large)$fix)
  # the same residual error can have another name in the other model
  .nRes <- .fitAdded(.key(.resSmall), .key(.resLarge), .resLarge$fix)
  # it is only zero when the endpoint has another residual error
  if (!is.na(.nRes) && .nRes > 0L && !all(.resLarge$endpoint %in% .resSmall$endpoint)) {
    .nRes <- NA_integer_
  }
  .ret <- .nEta + .nRes
  if (!is.na(.ret) && .ret > 0L && attr(large, "power") > attr(small, "power")) {
    # there is no exponent when the variance is zero
    .ret <- NA_integer_
  }
  .ret
}

#' Number of estimated variances that are only in the larger model
#' @param small,large identifiers of the variances
#' @param fix are the ones of `large` fixed?
#' @return number, `NA` when `large` has more of them but not all of `small`
#' @noRd
.fitAdded <- function(small, large, fix) {
  if (all(small %in% large)) {
    return(sum(!(large %in% small) & !fix))
  }
  if (length(large) > length(small)) NA_integer_ else 0L
}

#' One-sided likelihood ratio test
#' @param deltObjf change in objective function
#' @param dof change in the number of estimated parameters
#' @param boundary is one of the parameters on the boundary, like a variance of
#'   zero?
#' @return p-value, 1 when the larger model is not better and `NA` when there is
#'   no test
#' @noRd
.fitPchisqr <- function(deltObjf, dof, boundary = FALSE) {
  if (is.na(deltObjf) || dof == 0L) {
    return(NA_real_)
  }
  .stat <- -sign(dof) * deltObjf
  if (.stat <= 0) {
    return(1)
  }
  .df <- abs(dof) - if (boundary) 0:1 else 0
  # a chi-square distribution with 0 degrees of freedom is a point mass at 0
  mean(stats::pchisq(.stat, df = .df, lower.tail = FALSE))
}

#' Difference from the lowest value
#' @param x numeric vector
#' @param use which values can be compared?
#' @return difference, `NA` for the values that cannot be compared
#' @noRd
.fitDeltaMin <- function(x, use) {
  x[!use] <- NA_real_
  x - min(x, na.rm = TRUE)
}

#' Format numbers and p-values for printing
#' @param x numeric vector
#' @param digits number of decimals
#' @return character vector, empty for `NA`
#' @noRd
.fitFormat <- function(x, digits) {
  ifelse(is.na(x), "", sprintf("%.*f", as.integer(digits), x))
}

#' @rdname dot-fitFormat
#' @noRd
.fitFormatP <- function(x) {
  ifelse(!is.na(x) & x < 0.0001, "< 0.0001", .fitFormat(x, 4))
}
