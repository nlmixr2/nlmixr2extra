skip_on_cran()

.ciModel <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    eta.cl ~ 0.1
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    linCmt() ~ add(add.sd)
  })
}

.ciQuiet <- function(x) suppressWarnings(suppressMessages(x))

.ciFit <- .ciQuiet(nlmixr2est::nlmixr2(.ciModel, nlmixr2data::theo_sd, "focei", control = list(print = 0)))
.ciPars <- c("tka", "tcl", "tv", "add.sd")

test_that("the first method matches the intervals of the fit", {
  .x <- ciCompare(.ciFit)
  expect_s3_class(.x, "ciCompare")
  expect_equal(.x$parameter, .ciPars)
  expect_equal(unique(.x$method), .ciFit$covMethod)
  .p <- .ciFit$parFixedDf[.ciPars, ]
  expect_equal(.x$estimate, .p[["Back-transformed"]], tolerance = 1e-6)
  expect_equal(.x$lower, .p[["CI Lower"]], tolerance = 1e-4)
  expect_equal(.x$upper, .p[["CI Upper"]], tolerance = 1e-4)
  expect_equal(.x$bias, rep(0, 4))
  expect_equal(.x$widthRatio, rep(1, 4))

  .y <- ciCompare(.ciFit, level = 0.9, which = "tcl", backTransform = FALSE)
  expect_equal(.y$upper - .y$estimate, qnorm(0.95) * unname(.p[["SE"]][2]), tolerance = 1e-4)
  expect_equal(.y$asymmetry, 1)
})

test_that("several covariances are compared without changing the fit", {
  .fit <- .ciFit
  .env <- .fit$env
  .old <- if (exists("covList", .env)) get("covList", .env)
  withr::defer(assign("covList", .old, .env))
  assign("covList", c(.old, list(sir = 4 * .fit$cov, boot9 = 9 * .fit$cov)), .env)
  .method <- .fit$covMethod
  .x <- ciCompare(.fit, "sir", Boot = "boot9", backTransform = FALSE)
  expect_equal(unique(.x$method), c(.method, "sir", "Boot"))
  expect_equal(.x$widthRatio, rep(1:3, 4))
  expect_equal(.x$asymmetry, rep(1, 12))
  expect_equal(.fit$covMethod, .method)
  expect_error(ciCompare(.fit, "nope"), "it has: .*sir")
})

test_that("samples give asymmetric percentile intervals and a bias", {
  # skewed on the estimation scale
  .s <- cbind(tcl = .ciFit$theta[["tcl"]] + qexp(ppoints(2001), 10), other = 1)
  .sir <- structure(data.frame(param = "tcl", estimate = 1), resampledMat = .s, class = c("nlmixr2SIR", "data.frame"))
  .raw <- data.frame(role = "sample", sample = 0:2001, minimization_successful = 1, rbind(1000, .s))
  .raw$minimization_successful[1] <- 0
  .x <- ciCompare(.ciFit, SIR = .sir, matrix = .s, boot = list(results = .raw), which = "tcl", backTransform = FALSE)
  .q <- unname(quantile(.s[, "tcl"], c(0.025, 0.975)))
  for (.i in 2:4) {
    expect_equal(.x$lower[.i], .q[1])
    expect_equal(.x$upper[.i], .q[2])
    expect_equal(.x$bias[.i], 0.1, tolerance = 1e-2)
    expect_gt(.x$asymmetry[.i], 2)
  }
  expect_equal(.x$relBias, 100 * .x$bias / .ciFit$theta[["tcl"]])
  # back-transformed: the mean of the transformed samples
  .y <- ciCompare(.ciFit, SIR = .sir, which = "tcl")
  expect_equal(.y$estimate[2], mean(exp(.s[, "tcl"])))
  expect_equal(.y$upper[2], exp(.q[2]), tolerance = 1e-4)
})

test_that("a bootstrapFit() bootstrap is compared", {
  withr::local_tempdir() |> withr::local_dir()
  .fit <- .ciQuiet(nlmixr2est::nlmixr2(.ciModel, nlmixr2data::theo_sd, "focei", control = list(print = 0)))
  expect_error(ciCompare(.fit, "bootstrap"), "bootstrapFit")
  .method <- .fit$covMethod
  .ciQuiet(bootstrapFit(.fit, nboot = 5))
  .models <- .ciQuiet(bootstrapFit(.fit, nboot = 5, returnType = "modelList"))
  .samples <- t(vapply(.models, function(x) x$parFixedDf[.ciPars, "Estimate"], numeric(4)))
  colnames(.samples) <- .ciPars
  .x <- ciCompare(.fit, "bootstrap", samples = .samples, wald = .method)
  expect_equal(unique(.x$method), c("boot5", "bootstrap", "samples", "wald"))
  .get <- function(m) unlist(.x[.x$method == m, c("estimate", "lower", "upper", "bias")], use.names = FALSE)
  expect_equal(.get("bootstrap"), .get("samples"), tolerance = 1e-3)
})

test_that("profiles are compared", {
  .prof <- data.frame(
    Parameter = "tcl",
    OFV = 1,
    tcl = c(1, 0.8, 1.4),
    profileBound = c(NA, -1, 1) * qchisq(0.95, 1)
  )
  .x <- ciCompare(.ciFit, .prof, which = c("tcl", "tv"), backTransform = FALSE)
  .x <- .x[.x$method == "profile", ]
  expect_equal(.x$parameter, "tcl")
  expect_equal(c(.x$lower, .x$upper), c(0.8, 1.4))
  expect_equal(.x$bias, 0)
  # another level than asked, and only one bound
  expect_warning(.y <- ciCompare(.ciFit, .prof[1:2, ], level = 0.9, which = "tcl"), "level of 0.95")
  expect_equal(nrow(.y), 2)
  expect_equal(.y$lower[2], exp(0.8))
  expect_true(is.na(.y$upper[2]))
  expect_error(ciCompare(.ciFit, .prof[1, 1:3]), "no confidence bounds")
})

test_that("intervals from elsewhere and other fits are compared", {
  .ci <- data.frame(lower = 0.5, upper = 1.5, row.names = "tcl")
  .x <- ciCompare(.ciFit, mine = .ci, .ciFit, as.matrix(.ci), backTransform = FALSE)
  expect_setequal(.x$method, c(.ciFit$covMethod, "mine", paste0("fit (", .ciFit$covMethod, ")"), "method 3"))
  expect_equal(.x$lower[.x$method == "mine"], 0.5)
  expect_equal(.x$bias, rep(0, nrow(.x)))
  expect_error(ciCompare(.ciFit, data.frame(low = 1)), "'lower' and 'upper'")
  expect_error(ciCompare(.ciFit, data.frame(lower = 1, upper = 2)), "row names")
  expect_error(ciCompare(.ciFit, mean), "function")
  expect_error(ciCompare(.ciFit, which = "nope"), "which")
  expect_error(ciCompare(1), "nlmixr2 fit")
})

test_that("bounded and fixed parameters are handled", {
  .f <- .ciModel |>
    rxode2::model(cl <- expit(tcl + eta.cl, 0.1, 9)) |>
    rxode2::ini(tcl = -0.8, tv = fix(3.45)) |>
    .ciQuiet()
  .fit <- .ciQuiet(nlmixr2est::nlmixr2(.f, nlmixr2data::theo_sd, "focei", control = list(print = 0)))
  .x <- ciCompare(.fit)
  expect_false("tv" %in% .x$parameter)
  expect_equal(.x$estimate[.x$parameter == "tcl"], rxode2::expit(.fit$theta[["tcl"]], 0.1, 9))
})

test_that("own back-transformations are used", {
  # not vectorized, decreasing, and not in the global environment
  inv <- function(x) if (x > 0) 1 / x else NA_real_
  .f <- .ciModel |>
    rxode2::ini(tcl = backTransform("inv")) |>
    .ciQuiet()
  .fit <- .ciQuiet(nlmixr2est::nlmixr2(.f, nlmixr2data::theo_sd, "focei", control = list(print = 0)))
  .est <- .fit$theta[["tcl"]]
  .s <- cbind(tcl = .est + c(-0.1, 0, 0.1))
  .x <- ciCompare(
    .fit,
    samples = .s,
    low = data.frame(lower = .est - 0.1, upper = NA, row.names = "tcl"),
    which = "tcl"
  )
  expect_equal(.x$estimate[1], 1 / .est)
  expect_true(all(.x$lower[1:2] < 1 / .est & .x$upper[1:2] > 1 / .est))
  expect_true(is.na(.x$lower[3]))
  expect_equal(.x$upper[3], 1 / (.est - 0.1))
  rm(inv)
  expect_warning(ciCompare(.fit, which = "tcl"), "not found")
})

test_that("mixture proportions have the interval of the fit", {
  .cov <- matrix(0.02, 1, 1, dimnames = list("p1", "p1"))
  .x <- loadNamespace("nlmixr2extra")$.ciWald(c(p1 = 0.9), .cov, 0.95, list(p1 = identity), "p1")
  .half <- qnorm(0.975) * sqrt(0.02) / 0.09
  expect_equal(c(.x$lower, .x$upper), plogis(qlogis(0.9) + c(-1, 1) * .half))
})

test_that("a method without intervals gives a warning", {
  .none <- data.frame(lower = NA_real_, upper = NA_real_, row.names = "tcl")
  expect_warning(.x <- ciCompare(.ciFit, none = .none), "'none' has no intervals")
  expect_equal(nrow(.x), 4)
})

test_that("print() and plot() work", {
  .x <- ciCompare(.ciFit, narrow = data.frame(lower = 0.9, upper = 1.2, row.names = "tcl"))
  expect_output(expect_identical(print(.x), .x), "asymmetry")
  .p <- plot(.x)
  expect_s3_class(.p, "ggplot")
  expect_no_error(ggplot2::ggplotGrob(.p))
})
