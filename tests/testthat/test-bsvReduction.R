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
  expect_named(.r, c("level", "eta", "varBase", "varFit", "reduction"))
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
  expect_warning(bsvReduction(.fitBase, .fitFewer), "132 and 121")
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
  expect_equal(.r$eta, c("eta.cl", "eta.v"))
})

test_that("bsvReduction() gives NA when the base variance is zero", {
  .cur <- loadNamespace("nlmixr2extra")
  local_mocked_bindings(
    .bsvVariance = function(fit, arg) {
      data.frame(level = "id", eta = c("eta.cl", "eta.v"), var = fit, eval = "exp")
    },
    .package = "nlmixr2extra"
  )
  local_mocked_s3_method("nobs", "numeric", function(object, ...) 10)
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
