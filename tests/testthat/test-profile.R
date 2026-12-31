test_that("profileNlmixr2FitDataEstInitial", {
  # Must have one-row input
  expect_error(
    profileNlmixr2FitDataEstInitial(estimates = data.frame(A = 1:2))
  )

  expect_equal(
    profileNlmixr2FitDataEstInitial(
      estimates = data.frame(A = 1),
      which = "A",
      ofvIncrease = 1.92,
      rseTheta = c(A = 100),
      lower = -100,
      upper = 200
    ),
    c(-0.92, 2.92)
  )
  # Bounds are respected
  expect_equal(
    profileNlmixr2FitDataEstInitial(
      estimates = data.frame(A = 1),
      which = "A",
      ofvIncrease = 1.92,
      rseTheta = c(A = 100),
      lower = 0,
      upper = 200
    ),
    c(sqrt(.Machine$double.eps), 2.92)
  )
})

test_that("profileNlmixr2FitCoreRet", {
  # Variance and covariance is correctly captured
  one.compartment <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv <- fixed(log(31.5))
      eta.ka ~ 0.6
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl)
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  fit <-
    suppressMessages(nlmixr2(
      one.compartment,
      data = nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 100)
    ))
  withoutCov <- profileNlmixr2FitCoreRet(fit, which = "tka")
  expect_s3_class(withoutCov, "data.frame")
  expect_named(withoutCov, expected = c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka"))

  one.compartment <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv <- fixed(log(31.5))
      eta.ka + eta.cl ~ c(0.6, 0.1, 0.2)
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  fit <-
    suppressMessages(nlmixr2(
      one.compartment,
      data = nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 100)
    ))
  withCov <- profileNlmixr2FitCoreRet(fit, which = "tka")
  expect_s3_class(withCov, "data.frame")
  expect_named(
    withCov,
    expected = c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka", "eta.cl", "cov(eta.cl,eta.ka)")
  )
})

test_that("profileFixed", {
  # fix most of the parameters so that it estimates faster
  one.compartment <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv <- fixed(log(31.5))
      eta.ka ~ 0.6
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl)
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  fit <-
    suppressMessages(nlmixr2(
      one.compartment,
      data = nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 100)
    ))

  testFixed <-
    suppressMessages(
      profile(fit, which = data.frame(tka = log(c(1.4, 1.6, 1.8))), method = "fixed")
    )
  expect_s3_class(testFixed, "data.frame")
  expect_named(testFixed, expected = c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka"))
  expect_equal(nrow(testFixed), 3)

  # Fix multiple parameters simultaneously
  testFixedMulti <-
    suppressMessages(
      profile(
        fit,
        which = data.frame(
          tka = log(c(1.4, 1.6, 1.8)),
          tcl = log(c(2.6, 2.7, 2.8))
        ),
        method = "fixed"
      )
    )
  expect_s3_class(testFixedMulti, "data.frame")
  expect_named(testFixedMulti, expected = c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka"))
  expect_equal(nrow(testFixedMulti), 3)
  expect_equal(testFixedMulti$Parameter, rep("tka,tcl", 3))
})

test_that("profile a standard model", {
  one.compartment <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv <- fixed(log(31.5))
      eta.ka ~ 0.6
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl)
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  fit <-
    suppressMessages(nlmixr2(
      one.compartment,
      data = nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 100)
    ))

  # A free theta -- verifies columns including omega and that profile converges
  proftka <- suppressMessages(profile(fit, which = "tka"))
  expect_s3_class(proftka, "data.frame")
  expect_named(proftka, c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka", "profileBound"))

  # Residual error -- verifies parameter columns (convergence not guaranteed at eval.max=100)
  profadd.sd <- suppressMessages(suppressWarnings(profile(fit, which = "add.sd")))
  expect_s3_class(profadd.sd, "data.frame")
  expect_true(all(c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka") %in% names(profadd.sd)))
})

test_that("profile a standard model with correlated etas", {
  one.compartment <- function() {
    ini({
      tka <- log(1.57)
      tcl <- log(2.72)
      tv <- fixed(log(31.5))
      eta.ka ~ 0.6
      eta.cl ~ 0.1
      eta.v ~ 0.2
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  fit <-
    suppressMessages(nlmixr2(
      one.compartment,
      data = nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 100)
    ))

  # A free theta -- verifies all eta columns appear and profile converges
  proftka <- suppressMessages(profile(fit, which = "tka"))
  expect_s3_class(proftka, "data.frame")
  expect_named(
    proftka,
    c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka", "eta.cl", "eta.v", "profileBound")
  )

  # Residual error -- verifies parameter columns (convergence not guaranteed at eval.max=100)
  profadd.sd <- suppressMessages(suppressWarnings(profile(fit, which = "add.sd")))
  expect_s3_class(profadd.sd, "data.frame")
  expect_true(all(
    c("Parameter", "OFV", "tka", "tcl", "tv", "add.sd", "eta.ka", "eta.cl", "eta.v") %in% names(profadd.sd)
  ))
})

test_that("profileLlp() returns the value that achieved the OFV when it is still extrapolating", {
  # A profile that is exactly quadratic, OFV = 100 + ((A - 5) / 0.1)^2, so the
  # bounds are known and no model has to be fit.
  .se <- 0.1
  .ofvIncrease <- qchisq(0.95, df = 1)
  .bound <- .se * sqrt(.ofvIncrease)
  local_mocked_bindings(
    profileFixedSingle = function(fitted, which) {
      data.frame(Parameter = "A", OFV = 100 + ((which$A - 5) / .se)^2, A = which$A)
    }
  )
  .start <- data.frame(Parameter = "A", OFV = 100, A = 5)
  .profile <- function(par, direction, ofvtol = 0.02) {
    .ret <- suppressMessages(optimProfile(
      par = par,
      fitted = NULL,
      optimDf = .start,
      which = "A",
      ofvIncrease = .ofvIncrease,
      direction = direction,
      lower = if (direction > 0) 5 else -Inf,
      upper = if (direction > 0) Inf else 5,
      ofvtol = ofvtol
    ))
    .ret[!is.na(.ret$profileBound), ]
  }

  for (.direction in c(-1, 1)) {
    # just inside the bound, but within the tolerance
    .inside <- 5 + .direction * .bound * 0.999
    .ret <- .profile(.inside, .direction)
    expect_equal(.ret$A, .inside)
    expect_equal(.ret$profileBound, .direction * .ofvIncrease)
    # just outside, the bound is interpolated between two values as before
    .outside <- 5 + .direction * .bound * 1.001
    expect_equal(.profile(.outside, .direction)$A - 5, .direction * .bound, tolerance = 0.01)
  }
})
