skip_on_cran()

.mcModel <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    linCmt() ~ add(add.sd)
  })
}

.mcFit <- function(model, data = nlmixr2data::theo_sd, est = "focei") {
  suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(model, data, est, control = list(print = 0))
  ))
}

.mcBase <- .mcFit(.mcModel)

.mcWt <- .mcFit(rxode2::ini(
  rxode2::model(.mcModel, v <- exp(tv + eta.v + cov.wt.v * log(WT / 70))),
  cov.wt.v = 1
))

.mcComb <- .mcFit(rxode2::ini(
  rxode2::model(.mcModel, linCmt() ~ add(add.sd) + prop(prop.sd)),
  prop.sd = 0.1
))

test_that("modelCompare() has the criteria of each fit", {
  .fits <- list(base = .mcBase, wt = .mcWt, comb = .mcComb)
  .r <- expect_silent(modelCompare(base = .mcBase, wt = .mcWt, comb = .mcComb))
  expect_s3_class(.r, c("modelCompare", "data.frame"), exact = TRUE)
  expect_named(
    .r,
    c(
      "model",
      "objf",
      "nPar",
      "deltObjf",
      "dof",
      "pchisqr",
      "boundary",
      "pBoundary",
      "AIC",
      "deltAIC",
      "wAIC",
      "BIC",
      "deltBIC"
    )
  )
  expect_equal(.r$model, names(.fits))
  .objf <- vapply(.fits, function(x) x$objf, numeric(1), USE.NAMES = FALSE)
  .aic <- vapply(.fits, AIC, numeric(1), USE.NAMES = FALSE)
  .bic <- vapply(.fits, BIC, numeric(1), USE.NAMES = FALSE)
  expect_equal(.r$objf, .objf)
  expect_equal(.r$nPar, c(7L, 8L, 8L))
  expect_equal(.r$deltObjf, .objf - .objf[1])
  expect_equal(.r$dof, c(0, 1, 1))
  .p <- pchisq(.objf[1] - .objf[-1], df = 1, lower.tail = FALSE)
  expect_equal(.r$pchisqr, c(NA, .p))
  # the proportional error is a variance, the covariate is not
  expect_equal(.r$boundary, c(0, 0, 1))
  expect_equal(.r$pBoundary, c(NA, NA, .p[2] / 2))
  expect_equal(.r$AIC, .aic)
  expect_equal(.r$deltAIC, .aic - min(.aic))
  expect_equal(.r$BIC, .bic)
  expect_equal(.r$deltBIC, .bic - min(.bic))
  expect_equal(sum(.r$wAIC), 1)
  expect_equal(.r$wAIC[2] / .r$wAIC[3], exp(-0.5 * (.aic[2] - .aic[3])))
})

test_that("modelCompare() agrees with bsvReduction()", {
  .r <- modelCompare(.mcBase, .mcWt)
  .b <- bsvReduction(.mcBase, .mcWt)
  expect_equal(.r$objf, c(attr(.b, "objfBase"), attr(.b, "objfFit")))
  expect_equal(.r$deltObjf[2], attr(.b, "deltObjf"))
  expect_equal(.r$dof[2], attr(.b, "dof"))
  expect_equal(.r$pchisqr[2], attr(.b, "pchisqr"))
})

test_that("modelCompare() takes lists of fits, names and a reference", {
  expect_equal(modelCompare(.mcBase, .mcWt)$model, c(".mcBase", ".mcWt"))
  expect_equal(modelCompare(list(a = .mcBase, .mcWt), .mcComb)$model, c("a", "model 2", "model 3"))
  expect_equal(modelCompare(a = .mcBase, a = .mcWt)$model, c("a", "a.1"))

  .r <- modelCompare(list(base = .mcBase, wt = .mcWt), ref = "wt")
  expect_equal(attr(.r, "ref"), "wt")
  expect_equal(.r$deltObjf, c(.mcBase$objf - .mcWt$objf, 0))
  expect_equal(.r$dof, c(-1, 0))
  # the same test in the other direction
  .p <- modelCompare(.mcBase, .mcWt)$pchisqr[2]
  expect_equal(.r$pchisqr, c(.p, NA))
  expect_equal(modelCompare(list(base = .mcBase, wt = .mcWt), ref = 2), .r)
  expect_equal(modelCompare(comb = .mcComb, base = .mcBase)$boundary, c(0, 1))

  expect_error(modelCompare(.mcBase, .mcWt, ref = "other"), "ref")
  expect_error(modelCompare(.mcBase, .mcWt, ref = 3), "ref")
  expect_error(modelCompare(.mcBase), "at least two fits")
  expect_error(modelCompare(.mcBase, b = 3), "'b' needs to be a nlmixr2 fit")
})

test_that("modelCompare() leaves out the fits that are not comparable", {
  .dat <- nlmixr2data::theo_sd
  .fewer <- .mcFit(.mcModel, .dat[.dat$ID != 1, ])
  expect_warning(
    .r <- modelCompare(base = .mcBase, fewer = .fewer, wt = .mcWt),
    "'fewer' is not compared with 'base'.*number of observations \\(132 and 121\\)"
  )
  expect_equal(.r$objf[2], .fewer$objf)
  expect_equal(.r$AIC[2], AIC(.fewer))
  expect_true(all(is.na(.r[2, c("deltObjf", "pchisqr", "deltAIC", "wAIC", "deltBIC")])))
  .without <- modelCompare(base = .mcBase, wt = .mcWt)
  expect_equal(.r$wAIC[-2], .without$wAIC)
  expect_equal(.r$deltAIC[-2], .without$deltAIC)

  .foce <- .mcFit(.mcModel, est = "foce")
  expect_warning(modelCompare(.mcBase, .foce), "focei and foce")

  .dat$DV <- .dat$DV * 1000
  .unit <- .mcFit(rxode2::ini(.mcModel, tv = 3.45 - log(1000), add.sd = 700), .dat)
  expect_warning(modelCompare(.mcBase, .unit), "different observed values")
  expect_warning(bsvReduction(.mcBase, .unit), "different observed values")
})

test_that("modelCompare() counts the mu-referenced parameters", {
  .r <- modelCompare(.mcFit(.mcModel, est = "mfocei"), .mcFit(rxode2::ini(.mcModel, tka = fix(0.45)), est = "mfocei"))
  expect_equal(.r$nPar, c(7L, 6L))
  expect_equal(.r$AIC[1] - .r$AIC[2], .r$objf[1] - .r$objf[2] + 2)
})

test_that("modelCompare() prints the table", {
  .r <- modelCompare(base = .mcBase, wt = .mcWt)
  .out <- capture.output(.ret <- withVisible(print(.r)))
  expect_false(.ret$visible)
  expect_identical(.ret$value, .r)
  expect_no_match(.out[1], "oundary")
  expect_match(.out[1], "deltObjf dof pchisqr +AIC deltAIC +wAIC +BIC deltBIC")
  expect_match(.out[5], "against 'base', only valid for nested models")

  expect_output(print(modelCompare(.mcBase, .mcComb)), "pBoundary")
  .r$boundary <- c(0, 2)
  expect_output(print(.r), "pchisqr is conservative")
  expect_output(print(.r, row.names = TRUE), "1 +base")
  # some functions drop columns
  expect_output(print(.r[, c("model", "objf")]), "wt")
  expect_output(print(.r[2, ]), "wt")
})

test_that("the p-value of a variance is a mixture", {
  .p <- loadNamespace("nlmixr2extra")$.fitPchisqr
  # the critical value is 2.71 instead of 3.84
  expect_equal(.p(-2.705543, 1L, boundary = TRUE), 0.05, tolerance = 1e-6)
  expect_equal(.p(2.705543, -1L, boundary = TRUE), 0.05, tolerance = 1e-6)
  # a variance and its covariance, Stram and Lee (1994)
  expect_equal(.p(-5.138, 2L, boundary = TRUE), 0.05, tolerance = 1e-3)
  expect_equal(.p(1, 1L, boundary = TRUE), 1)
  expect_equal(.p(-5, 0L, boundary = TRUE), NA_real_)
})

test_that("the number of variances on the boundary", {
  .ns <- loadNamespace("nlmixr2extra")
  .var <- function(model) .ns$.fitVariances(suppressMessages(rxode2::rxode2(model))$iniDf)
  .n <- function(small, large) .ns$.fitBoundary(.var(small), .var(large))
  expect_equal(.var(.mcModel)$name, c("add.sd", "eta.ka", "eta.cl", "eta.v"))

  # one or more random effects less
  .noKa <- rxode2::model(.mcModel, ka <- exp(tka))
  .noKaV <- rxode2::model(.noKa, v <- exp(tv))
  expect_equal(.n(.noKa, .mcModel), 1L)
  expect_equal(.n(.noKaV, .mcModel), 2L)
  expect_equal(.n(.mcModel, .noKa), 0L)
  # a covariance is not on the boundary
  expect_equal(.n(.mcModel, rxode2::ini(.mcModel, eta.cl + eta.v ~ c(0.3, 0.01, 0.1))), 0L)
  # a variance that was fixed to a value, not to zero
  expect_equal(.n(rxode2::ini(.mcModel, eta.ka ~ fix(0.6)), .mcModel), 0L)
  expect_equal(.n(rxode2::ini(.mcModel, eta.ka ~ fix(0)), .mcModel), 1L)
  # one variance is split, which tests if they are equal
  # rxode2 warns that these random effects are not mu-referenced
  .split <- suppressWarnings(rxode2::model(.mcModel, cl <- exp(tcl + eta.cl1 * (WT > 70) + eta.cl2 * (WT <= 70))))
  .split <- rxode2::ini(.split, eta.cl1 ~ 0.3, eta.cl2 ~ 0.3)
  expect_equal(.n(.mcModel, .split), NA_integer_)

  # residual errors, also with another name
  .prop <- rxode2::model(.mcModel, linCmt() ~ prop(p.sd))
  expect_equal(.n(.mcModel, .prop), 0L)
  expect_equal(.n(.mcModel, rxode2::model(.mcModel, linCmt() ~ add(a) + prop(b))), 1L)
  expect_equal(.n(.mcModel, rxode2::model(.mcModel, linCmt() ~ add(a) + pow(b, d))), NA_integer_)
  expect_equal(.n(.prop, rxode2::model(.mcModel, linCmt() ~ pow(b, d))), 0L)
})

test_that("a variance for each endpoint is not a test of a variance of zero", {
  .ns <- loadNamespace("nlmixr2extra")
  .var <- function(endpoint, err = "add", power = 0) {
    structure(
      data.frame(name = paste0("sd", seq_along(endpoint)), endpoint = endpoint, err = err, fix = FALSE),
      power = power
    )
  }
  expect_equal(.ns$.fitBoundary(.var("cp"), .var(c("cp", "eff"))), NA_integer_)
  expect_equal(.ns$.fitBoundary(.var(c("cp", "eff")), .var(c("cp", "eff", "eff"), c("add", "add", "prop"))), 1L)
})

test_that("there is no boundary when the models are not nested or have the same size", {
  .ns <- loadNamespace("nlmixr2extra")
  .sum <- function(df, eta) {
    list(
      objf = 100 - df,
      df = df,
      var = structure(
        data.frame(name = eta, endpoint = NA_character_, err = NA_character_, fix = FALSE),
        power = 0
      )
    )
  }
  .lrt <- function(...) .ns$.fitLrt(..., same = TRUE)[c("boundary", "pBoundary")]
  .na <- list(boundary = NA_integer_, pBoundary = NA_real_)
  # two more variances with one more parameter
  expect_equal(.lrt(.sum(6, "eta.ka"), .sum(7, c("eta.ka", "eta.cl", "eta.v"))), .na)
  expect_equal(.lrt(.sum(6, "eta.ka"), .sum(6, c("eta.ka", "eta.cl"))), list(boundary = 0L, pBoundary = NA_real_))
})

test_that("the observations are found without an EVID", {
  .dv <- loadNamespace("nlmixr2extra")$.fitDv
  .d <- nlmixr2data::theo_sd
  .n <- sum(.d$EVID == 0)
  .ref <- sort(.d$DV[.d$EVID == 0])
  expect_equal(.dv(.d, .n), .ref)
  expect_equal(.dv(.d[, names(.d) != "EVID"], .n), .ref)
  .d$MDV <- as.integer(.d$EVID != 0 | .d$TIME == 0)
  .w <- .d$MDV == 0
  expect_equal(.dv(.d, sum(.w)), sort(.d$DV[.w]))
  expect_null(.dv(.d, .n))
  expect_null(.dv(NULL, .n))
})
