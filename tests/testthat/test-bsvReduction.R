skip_on_cran()

.bsvModel <- function() {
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

.bsvFit <- function(model, data = nlmixr2data::theo_sd, est = "focei") {
  suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(model, data, est, control = list(print = 0))
  ))
}

.fitBase <- .bsvFit(.bsvModel)

.fitWt <- .bsvFit(rxode2::ini(
  rxode2::model(.bsvModel, v <- exp(tv + eta.v + cov.wt.v * log(WT / 70))),
  cov.wt.v = 1
))

test_that("bsvReduction() compares the variances of the shared random effects", {
  .r <- expect_silent(bsvReduction(.fitBase, .fitWt))
  expect_named(.r, c("level", "eta", "varBase", "varFit", "reduction", "deltObjf"))
  expect_equal(.r$eta, c("eta.ka", "eta.cl", "eta.v"))
  expect_equal(.r$level, rep("id", 3))
  expect_equal(.r$varBase, unname(diag(.fitBase$omega)))
  expect_equal(.r$varFit, unname(diag(.fitWt$omega)))
  expect_equal(.r$reduction, 100 * (1 - .r$varFit / .r$varBase))
  # weight explains some of the variability of the volume
  expect_gt(.r$reduction[.r$eta == "eta.v"], 0)
  # the other direction is an increase
  expect_lt(bsvReduction(.fitWt, .fitBase)$reduction[3], 0)
  expect_equal(bsvReduction(.fitBase, .fitBase)$reduction, rep(0, 3))
})

test_that("bsvReduction() has the change in objective function and its p-value", {
  .d <- .fitWt$objf - .fitBase$objf
  expect_lt(.d, 0)
  .p <- pchisq(-.d, df = 1, lower.tail = FALSE)

  .r <- bsvReduction(.fitBase, .fitWt)
  expect_s3_class(.r, c("bsvReduction", "data.frame"), exact = TRUE)
  expect_equal(.r$deltObjf, rep(.d, 3))
  expect_equal(attr(.r, "objfBase"), .fitBase$objf)
  expect_equal(attr(.r, "objfFit"), .fitWt$objf)
  expect_equal(attr(.r, "deltObjf"), .d)
  expect_equal(attr(.r, "dof"), 1L)
  expect_equal(attr(.r, "pchisqr"), .p)

  # removing the covariate tests the same models
  .r <- bsvReduction(.fitWt, .fitBase)
  expect_equal(.r$deltObjf, rep(-.d, 3))
  expect_equal(attr(.r, "dof"), -1L)
  expect_equal(attr(.r, "pchisqr"), .p)

  # no test for the same number of parameters
  .r <- bsvReduction(.fitBase, .fitBase)
  expect_equal(.r$deltObjf, rep(0, 3))
  expect_equal(attr(.r, "pchisqr"), NA_real_)
})

test_that("bsvReduction() does not count fixed parameters", {
  .fitFix <- .bsvFit(rxode2::ini(.bsvModel, tka = fix(0.45)))
  .r <- bsvReduction(.fitFix, .fitBase)
  expect_equal(attr(.r, "dof"), 1L)
})

test_that("bsvReduction() does not compare different types of objective functions", {
  .fitFoce <- .bsvFit(.bsvModel, est = "foce")
  expect_warning(.r <- bsvReduction(.fitBase, .fitFoce), "focei and foce")
  expect_equal(.r$deltObjf, rep(NA_real_, 3))
  expect_equal(attr(.r, "pchisqr"), NA_real_)
  expect_false(anyNA(.r$reduction))
})

test_that("bsvReduction() counts the mu-referenced parameters", {
  .mu <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      cov.wt.v <- 1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v + cov.wt.v * lwt)
      linCmt() ~ add(add.sd)
    })
  }
  .dat <- nlmixr2data::theo_sd
  .dat$lwt <- log(.dat$WT / 70)
  .r <- bsvReduction(.bsvFit(.bsvModel, .dat, "mfocei"), .bsvFit(.mu, .dat, "mfocei"))
  expect_equal(attr(.r, "dof"), 1L)
  expect_false(is.na(attr(.r, "pchisqr")))
})

test_that("bsvReduction() does not compare objective functions with different constants", {
  .saem <- function(adjObf) {
    suppressWarnings(suppressMessages(nlmixr2est::nlmixr2(
      .bsvModel,
      nlmixr2data::theo_sd,
      "saem",
      control = nlmixr2est::saemControl(print = 0, nBurn = 10, nEm = 10, adjObf = adjObf)
    )))
  }
  .with <- .saem(TRUE)
  expect_warning(.r <- bsvReduction(.with, .saem(FALSE)), "different constants")
  expect_equal(.r$deltObjf, rep(NA_real_, 3))
  expect_no_warning(bsvReduction(.with, .with))
})

test_that("the p-value of bsvReduction() is one-sided", {
  .p <- loadNamespace("nlmixr2extra")$.fitPchisqr
  expect_equal(.p(-3.841459, 1L), 0.05, tolerance = 1e-6)
  expect_equal(.p(3.841459, -1L), 0.05, tolerance = 1e-6)
  expect_equal(.p(-5.991465, 2L), 0.05, tolerance = 1e-6)
  # the larger model is worse
  expect_equal(.p(2, 1L), 1)
  expect_equal(.p(-2, -1L), 1)
  expect_equal(.p(0, 1L), 1)
  # no underflow
  expect_gt(.p(-200, 1L), 0)
  expect_equal(.p(-5, 0L), NA_real_)
  expect_equal(.p(NA_real_, 1L), NA_real_)
})

test_that("bsvReduction() prints the change in objective function", {
  .r <- bsvReduction(.fitBase, .fitWt)
  .out <- capture.output(.ret <- withVisible(print(.r)))
  expect_false(.ret$visible)
  expect_identical(.ret$value, .r)
  expect_match(.out[1], "reduction +deltObjf")
  expect_match(.out[6], "^OFV    : base [0-9.]+ -> fit [0-9.]+ \\(dOFV -[0-9.]+\\)$")
  expect_match(.out[7], "^p-value: (0|< 0)\\.[0-9]{4} \\(likelihood ratio test, df = 1\\)$")

  attr(.r, "pchisqr") <- 1e-10
  expect_output(print(.r), "p-value: < 0.0001 (", fixed = TRUE)
  expect_output(print(bsvReduction(.fitBase, .fitBase)), "p-value: none")

  # one row still has the change
  .sub <- .r[.r$eta == "eta.v", ]
  expect_output(print(.sub), "dOFV")
  expect_equal(.sub$deltObjf, attr(.r, "deltObjf"))

  # two comparisons do not have one change
  .both <- rbind(.r, bsvReduction(.fitBase, .fitBase))
  expect_length(capture.output(print(.both)), 7)

  # only the table without the attributes, which some functions drop
  attr(.sub, "deltObjf") <- NULL
  expect_length(capture.output(print(.sub)), 2)
})

test_that("bsvReduction() names the random effects in only one fit", {
  .fitNoKa <- .bsvFit(rxode2::model(.bsvModel, ka <- exp(tka)))
  expect_message(.r <- bsvReduction(.fitBase, .fitNoKa), "only in 'base'.*eta.ka")
  expect_equal(.r$eta, c("eta.cl", "eta.v"))
  expect_equal(.r$varFit, unname(diag(.fitNoKa$omega)[c("eta.cl", "eta.v")]))
  expect_message(bsvReduction(.fitNoKa, .fitBase), "only in 'fit'.*eta.ka")
})

test_that("bsvReduction() matches by name when the order differs", {
  .fitOrder <- .bsvFit(function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.v ~ 0.1
      eta.cl ~ 0.3
      eta.ka ~ 0.6
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  })
  expect_equal(rownames(.fitOrder$omega), c("eta.v", "eta.cl", "eta.ka"))
  .r <- bsvReduction(.fitBase, .fitOrder)
  expect_equal(.r$eta, c("eta.ka", "eta.cl", "eta.v"))
  expect_equal(.r$varFit, unname(diag(.fitOrder$omega)[.r$eta]))
})

test_that("bsvReduction() warns when the variances are not comparable", {
  .fitAdd <- .bsvFit(rxode2::ini(
    rxode2::model(.bsvModel, cl <- tcl + eta.cl),
    tcl = 2.7
  ))
  expect_warning(bsvReduction(.fitBase, .fitAdd), "transformed differently.*: eta.cl$")

  .dat <- nlmixr2data::theo_sd
  .fitFewer <- .bsvFit(.bsvModel, .dat[.dat$ID != 1, ])
  expect_warning(.r <- bsvReduction(.fitBase, .fitFewer), "132 and 121")
  expect_equal(.r$deltObjf, rep(NA_real_, 3))
  expect_equal(attr(.r, "pchisqr"), NA_real_)
  expect_output(print(.r), "OFV    : base .* -> fit .* \\(not comparable\\)$")
})

test_that("bsvReduction() compares the between-occasion variability", {
  .dat <- nlmixr2data::theo_md
  .dat$occ <- 1L + (.dat$TIME >= 144)
  .iov <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      iov.ka ~ 0.1 | occ
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + iov.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  .fitIov <- .bsvFit(.iov, .dat)
  .fitIovWt <- .bsvFit(
    rxode2::ini(
      rxode2::model(.iov, v <- exp(tv + eta.v + cov.wt.v * log(WT / 70))),
      cov.wt.v = 1
    ),
    .dat
  )
  .r <- bsvReduction(.fitIov, .fitIovWt)
  expect_equal(.r$level, c("id", "id", "occ"))
  expect_equal(.r$eta, c("eta.cl", "eta.v", "iov.ka"))
  expect_equal(.r$varBase[3], .fitIov$omega$occ[1, 1])
  expect_equal(.r$varFit[3], .fitIovWt$omega$occ[1, 1])

  # a fit without occasions has a matrix instead of a list
  .fitNoIov <- .bsvFit(.bsvModel, .dat)
  .r <- suppressMessages(bsvReduction(.fitIov, .fitNoIov))
  # `logLik()` is right for these fits
  expect_equal(
    attr(.r, "dof"),
    as.integer(attr(logLik(.fitNoIov), "df") - attr(logLik(.fitIov), "df"))
  )
  expect_equal(.r$eta, c("eta.cl", "eta.v"))
})

test_that("bsvReduction() gives NA when the base variance is zero", {
  .cur <- loadNamespace("nlmixr2extra")
  local_mocked_bindings(
    .bsvVariance = function(fit, arg) {
      data.frame(level = "id", eta = c("eta.cl", "eta.v"), var = fit, eval = "exp")
    },
    .fitSummary = function(fit, arg) NULL,
    .fitDiffer = function(base, fit) character(0),
    .fitLrt = function(base, fit) list(deltObjf = -1),
    .package = "nlmixr2extra"
  )
  expect_equal(.cur$bsvReduction(c(1e-13, 0.2), c(0.1, 0.1))$reduction, c(NA, 50))
  expect_equal(.cur$bsvReduction(c(0, 0.2), c(0, 0))$reduction, c(NA, 100))
})

test_that("bsvReduction() needs two fits with shared random effects", {
  expect_error(bsvReduction(1, .fitBase), "'base' needs to be a nlmixr2 fit")
  expect_error(bsvReduction(.fitBase, .bsvModel), "'fit' needs to be a nlmixr2 fit")

  .noEta <- suppressMessages(rxode2::model(.bsvModel, {
    ka <- exp(tka)
    cl <- exp(tcl)
    v <- exp(tv)
  }))
  expect_error(bsvReduction(.fitBase, .bsvFit(.noEta, est = "bobyqa")), "'fit' has no random effects")

  .fitKa <- .bsvFit(rxode2::model(.bsvModel, {
    cl <- exp(tcl)
    v <- exp(tv)
  }))
  .fitCl <- .bsvFit(rxode2::model(.bsvModel, {
    ka <- exp(tka)
    v <- exp(tv)
  }))
  expect_error(bsvReduction(.fitKa, .fitCl), "no random effects in common")
})
