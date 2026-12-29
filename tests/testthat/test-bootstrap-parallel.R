skip_on_cran()

.bpModel <- function() {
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

.bpFit <- suppressWarnings(suppressMessages(
  nlmixr2est::nlmixr2(.bpModel, nlmixr2data::theo_sd, "focei", control = list(print = 0, covMethod = ""))
))

# the resamples are identified by their data
.bpDigest <- function(data) digest::digest(as.list(data))

.bpSaved <- function(i) {
  .dir <- list.files(pattern = "^nlmixr2BootstrapCache_")
  vapply(file.path(.dir, paste0("boot_data_", i, ".rds")), function(x) .bpDigest(readRDS(x)), "", USE.NAMES = FALSE)
}

.bpBoot <- function(...) {
  suppressMessages(loadNamespace("nlmixr2extra")$modelBootstrap(.bpFit, ...))
}

# a failed daemon is not noticed otherwise, since this session fits it again
.bpNoRetry <- function(env = parent.frame()) {
  .real <- loadNamespace("nlmixr2extra")$.bootFitParallel
  local_mocked_bindings(
    .bootFitParallel = function(...) {
      .failed <- .real(...)
      expect_length(.failed, 0)
      .failed
    },
    .package = "nlmixr2extra",
    .env = env
  )
}

# fits nothing; the estimate is the resample, and `fail` are the calls that fail
.bpMock <- function(env = parent.frame(), fail = integer(0)) {
  .seen <- new.env()
  .seen$data <- character(0)
  local_mocked_bindings(
    .bootFitOne = function(ui, data, est, control, threads = NULL) {
      .seen$data <- c(.seen$data, .bpDigest(data))
      .k <- length(.seen$data)
      if (.k %in% fail) {
        return(list(fit = NA, model = NA, error = "forced"))
      }
      .m <- matrix(.k, 1, 1, dimnames = list("eta.cl", "eta.cl"))
      .p <- data.frame(Estimate = .k, "Back-transformed" = .k, check.names = FALSE, row.names = "tka")
      list(fit = list(k = .k), model = list(omega = .m, parFixedDf = .p, message = "", warnings = character(0)))
    },
    .package = "nlmixr2extra",
    .env = env
  )
  .seen
}

test_that("a larger nboot fits every resample once", {
  withr::local_tempdir() |> withr::local_dir()
  .seen <- .bpMock()
  .bpBoot(nboot = 5)
  .r <- .bpBoot(nboot = 12)
  expect_equal(.seen$data, .bpSaved(1:12))
  expect_equal(vapply(.r[[1]], function(x) x$parFixedDf$Estimate, 1), 1:12)
  expect_equal(vapply(.r[[2]], function(x) x$k, 1), 1:12)
  # a smaller one uses the first
  expect_equal(vapply(.bpBoot(nboot = 3)[[2]], function(x) x$k, 1), 1:3)
  expect_length(.seen$data, 12)
})

test_that("only missing fits are run again", {
  withr::local_tempdir() |> withr::local_dir()
  .seen <- .bpMock()
  .bpBoot(nboot = 4)
  .dir <- list.files(pattern = "^nlmixr2BootstrapCache_")
  unlink(file.path(.dir, c("fitEnsemble_2.rds", "modelsEnsemble_4.rds")))
  .bpBoot(nboot = 4)
  expect_equal(.seen$data[5:6], .bpSaved(c(2, 4)))
  # stopped before the first fit
  unlink(file.path(.dir, paste0("modelsEnsemble_", 1:4, ".rds")))
  .bpBoot(nboot = 4)
  expect_equal(.seen$data[7:10], .bpSaved(1:4))
  .bpBoot(nboot = 2, restart = TRUE)
  expect_length(list.files(.dir, "^boot_data"), 2)
})

test_that("a failed fit is left out of the summary", {
  withr::local_tempdir() |> withr::local_dir()
  .bpMock(fail = c(1, 3))
  .r <- .bpBoot(nboot = 5)
  expect_equal(.r[[1]][c(1, 3)], list(NA, NA))
  .sum <- loadNamespace("nlmixr2extra")$getBootstrapSummary
  expect_warning(.s <- .sum(.r[[1]]), "2 of 5 bootstrap fits failed")
  expect_equal(.s$nboot, 5)
  expect_equal(.s$nFail, 2)
  expect_equal(.s$parFixedDf$mean[1, 1], mean(c(2, 4, 5)))
  expect_error(.sum(list(NA, NA)), "all of the bootstrap fits failed")
})

test_that("the fits are the same in mirai daemons", {
  withr::local_tempdir() |> withr::local_dir()
  .serial <- withr::with_seed(1, .bpBoot(nboot = 3))[[1]]
  .data <- .bpSaved(1:3)
  .bpNoRetry()
  .parallel <- withr::with_seed(1, .bpBoot(nboot = 3, restart = TRUE, parallel = 2))[[1]]
  expect_equal(.bpSaved(1:3), .data)
  expect_equal(.parallel, .serial, tolerance = 1e-4)
  # the daemons are stopped
  expect_equal(sum(mirai::status()$connections), 0)
})

test_that("daemons that are running are used and left running", {
  withr::local_tempdir() |> withr::local_dir()
  mirai::daemons(1)
  withr::defer(mirai::daemons(0))
  mirai::mirai(.libPaths(.p), .args = list(.p = .libPaths()))[]
  .bpNoRetry()
  .r <- .bpBoot(nboot = 2, parallel = 2)
  expect_false(anyNA(.r[[2]]))
  expect_equal(sum(mirai::status()$connections), 1)
  # they were not used in this session
  expect_equal(mirai::status()$mirai[["completed"]], 3)
})

test_that("a fit that fails in a daemon is tried again in this session", {
  withr::local_tempdir() |> withr::local_dir()
  .pid <- Sys.getpid()
  .real <- loadNamespace("nlmixr2extra")$.bootFitOne
  .fun <- eval(bquote(function(ui, data, est, control, threads = NULL) {
    if (Sys.getpid() != .(.pid)) {
      return(list(fit = NA, model = NA, error = "only in the session"))
    }
    list(fit = list(1), model = list(1))
  }))
  environment(.fun) <- baseenv()
  local_mocked_bindings(.bootFitOne = .fun, .package = "nlmixr2extra")
  .r <- .bpBoot(nboot = 2, parallel = 2)
  expect_equal(.r[[2]], list(list(1), list(1)))
})

test_that("bootstrapFit() has a parallel argument", {
  withr::local_tempdir() |> withr::local_dir()
  .fit <- .bpFit
  .bpNoRetry()
  suppressMessages(bootstrapFit(.fit, nboot = 3, parallel = 2))
  expect_equal(.fit$covMethod, "boot3")
  expect_equal(.fit$bootSummary$nFail, 0)
  expect_error(bootstrapFit(.fit, nboot = 3, parallel = -1), "parallel")
})

test_that("bootplot() uses the objective function of the fit", {
  withr::local_tempdir() |> withr::local_dir()
  .prop <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      linCmt() ~ prop(prop.sd)
    })
  }
  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$EVID != 0 | .dat$DV > 0, ]
  .posthoc <- loadNamespace("nlmixr2extra")$.bootPosthoc
  .objf <- NULL
  for (.est in c("focei", "foce")) {
    .fit <- suppressWarnings(suppressMessages(
      nlmixr2est::nlmixr2(.prop, .dat, .est, control = list(print = 0, covMethod = ""))
    ))
    # its own estimates on its own data
    expect_equal(suppressMessages(.posthoc(.fit, .dat, .est))$objf, .fit$objf, tolerance = 1e-4)
    .objf[.est] <- suppressMessages(.posthoc(.fit, .dat, "focei"))$objf -
      suppressMessages(.posthoc(.fit, .dat, "foce"))$objf
    suppressMessages(bootstrapFit(.fit, nboot = 2, plotHist = TRUE, fitName = .est))
    expect_equal(tolower(.fit$ofvType), .est)
    .saved <- readRDS(list.files(pattern = "^posthoc_1", recursive = TRUE, full.names = TRUE)[1])
    expect_equal(tolower(.saved$ofvType), .est)
    unlink(list.files(pattern = "^nlmixr2BootstrapCache_"), recursive = TRUE)
  }
  # so the type matters for this model
  expect_true(all(abs(.objf) > 1))
})

test_that("bootplot() uses the focei objective function for saem", {
  withr::local_tempdir() |> withr::local_dir()
  .dat <- nlmixr2data::theo_sd
  .fit <- suppressWarnings(suppressMessages(
    nlmixr2est::nlmixr2(.bpModel, .dat, "saem", control = list(print = 0, nBurn = 30, nEm = 30, covMethod = ""))
  ))
  .delta <- function() {
    suppressMessages(bootstrapFit(.fit, nboot = 2, plotHist = TRUE, fitName = "saem"))
    .d <- .fit$env$.bootPlotData$chisq
    .d$deltaofv[as.integer(.d$Distribution) == 2L]
  }
  .first <- .delta()
  expect_equal(tolower(.fit$ofvType), "focei")
  expect_equal(.delta(), .first)
  .post <- list.files(pattern = "^posthoc_", recursive = TRUE, full.names = TRUE)
  expect_equal(sort(vapply(.post, function(f) abs(readRDS(f)$objf - .fit$objf), 1, USE.NAMES = FALSE)), .first)
})

test_that("it stops when all of the daemons die", {
  withr::local_tempdir() |> withr::local_dir()
  .pid <- Sys.getpid()
  .fun <- eval(bquote(function(ui, data, est, control, threads = NULL) {
    if (Sys.getpid() != .(.pid)) {
      tools::pskill(Sys.getpid(), 9L)
    }
    list(fit = list(1), model = list(1))
  }))
  environment(.fun) <- baseenv()
  local_mocked_bindings(.bootFitOne = .fun, .package = "nlmixr2extra")
  setTimeLimit(elapsed = 60, transient = TRUE)
  withr::defer(setTimeLimit())
  expect_error(.bpBoot(nboot = 5, parallel = 2), "call the function again")
  # and it can go on
  expect_length(.bpBoot(nboot = 5)[[2]], 5)
})

test_that("daemons that wait for a connection are not replaced", {
  withr::local_tempdir() |> withr::local_dir()
  mirai::daemons(url = mirai::local_url())
  withr::defer(mirai::daemons(0))
  .url <- mirai::status()$daemons
  .fun <- function(todo, ...) stop("stopped")
  local_mocked_bindings(cli_h1 = .fun, .package = "cli")
  expect_error(
    loadNamespace("nlmixr2extra")$.bootFitParallel(1:2, "x", NULL, "focei", NULL, 2, identity),
    "stopped"
  )
  expect_identical(mirai::status()$daemons, .url)
  expect_true(mirai::daemons_set())
})
