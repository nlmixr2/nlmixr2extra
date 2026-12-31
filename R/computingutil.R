# Function to calculate population standard deviation from group means
#' @param x vector of values to calculate standard deviation.
#' @return population standard deviation
#' @noRd
.sd.p <- function(x) {
  sd(x) * sqrt((length(x) - 1) / length(x))
}

.bootstrapEnv <- new.env(parent = emptyenv())

#' Function to return pop mean, pop std of a given covariate
#'
#' @param data given data frame
#' @param covariate the covariate that needs popmean,stdev
#'
#' @return list containing values of population mean, standard deviation
#' @noRd
.popMeanStd <- function(data, covariate) {
  checkmate::assertDataFrame(data, col.names = "named")
  checkmate::assertCharacter(covariate, len = 1, any.missing = FALSE)

  if (inherits(try(str2lang(covariate)), "try-error")) {
    stop("`varName` must be a valid R expression", call. = FALSE)
  }

  .new <- intersect(names(data), covariate)
  if (length(.new) == 0L) {
    stop("covariate specified not in original dataset", call. = FALSE)
  }

  #extract Individual ID from data frame

  uidCol <- .idColumn(data)
  # mean by groups (Individual)
  groupMeans <- with(data, ave(get(covariate), get(uidCol), FUN = function(x) mean(x, na.rm = TRUE)))
  # pop mean
  popMean <- mean(groupMeans, na.rm = TRUE)
  # pop std
  popStd <- .sd.p(groupMeans)

  .meanStd <- c(popMean, popStd)
  names(.meanStd) <- c("popmean", "popstd")
  .meanStd
}

#' Function to return normalization column of a covariates
#'
#' @param data given a data frame
#' @param covariate the covariate that needs normalization
#'
#' @return data frame with normalized covariate
#' @noRd
.normalizeDf <- function(data, covariate, sub = TRUE) {
  checkmate::assertDataFrame(data, col.names = "named")
  checkmate::assertCharacter(covariate, len = 1, any.missing = FALSE)

  if (inherits(try(str2lang(covariate)), "try-error")) {
    stop("`varName` must be a valid R expression", call. = FALSE)
  }
  .new <- intersect(names(data), covariate)
  if (length(.new) == 0L) {
    stop("covariate specified not in original dataset")
  }

  if (is.factor(data[[covariate]])) {
    data
  } else {
    # Column name for the standardized covariate
    datColNames <- paste0("normalized_", covariate)
    # popMean
    .popMean <- .popMeanStd(data, covariate)[[1]]
    # popStdev
    .popStd <- .popMeanStd(data, covariate)[[2]]
    # add standardized covariate values to the data frame
    data[, datColNames] <- (data[, covariate] - .popMean) / (.popStd)
    data
  }
}

#' Function to return data of normalized covariates
#'
#' @param data a dataframe with covariates to normalize
#' @param covarsVec a list of covariate names (parameters) that need to be estimates
#' @param replace replace the original covariate data with normalized data for easier updated model.
#'
#' @return data frame with all normalized covariates
#' @author Vishal Sarsani
#' @export
#'
#' @examples
#'
#' d <- nlmixr2data::theo_sd
#' d$SEX <-0
#' d$SEX[d$ID<=6] <-1
#'
#' covarsVec <- c("WT")
#'
#' # Normalized covariate (replaced)
#' df1 <- normalizedData(d,covarsVec,replace=TRUE)
#'
#' # Normalized covariate (without replacement)
#' df2 <- normalizedData(d,covarsVec,replace=FALSE)
normalizedData <- function(data, covarsVec, replace = TRUE) {
  checkmate::assert_character(covarsVec)
  .normalizedDFs <- lapply(covarsVec, .normalizeDf, data = data)

  # final data frame of normalized covariates
  if (replace) {
    .dat <- Reduce(merge, .normalizedDFs)
    dropnormPrefix <- function(x) {
      colnames(x) <- gsub("normalized_", "", colnames(x))
      x
    }
    catCheck <- intersect(covarsVec, names(Filter(is.factor, data)))
    .dat <- cbind(.dat[, !names(.dat) %in% covarsVec], subset(.dat, select = catCheck))
    .finalDf <- dropnormPrefix(.dat)
  } else {
    .finalDf <- Reduce(merge, .normalizedDFs)
  }
  .finalDf
}

#' Stratified cross-validation fold generator function, inspired from the caret
#'
#' @param data data frame used in the analysis
#' @param nfold number of k-fold cross validations. Default is 5
#' @param stratVar  Stratification Variable. Default is NULL and ID is used for CV
#' @return return data.frame with the fold column attached
#' @author Vishal Sarsani, caret
#' @export
#'
#' @examples
#' d <- nlmixr2data::theo_sd
#' d$SEX <-0
#' d$SEX[d$ID<=6] <-1
#'
#' covarsVec <- c("WT")
#'
#' # Stratified cross-validation data with CMT
#' df1 <- foldgen(d, nfold=5, stratVar="CMT")
#'
#' # Stratified cross-validation data with ID (individual)
#' df2 <- foldgen(d, nfold=5, stratVar=NULL)
foldgen <- function(data, nfold = 5, stratVar = NULL) {
  # check if data frame
  checkmate::assert_data_frame(data, min.cols = 7)
  # check if user want to stratify on a variable , if not default is on individual
  if (!is.null(stratVar)) {
    checkmate::assertCharacter(stratVar, len = 1, any.missing = FALSE)
    stratCheck <- intersect(names(data), stratVar)
    if (!is.null(stratCheck)) {
      y <- data[, stratCheck]
    } else {
      stop(paste0(stratVar, "not in the data to stratify"), call. = FALSE)
    }
  } else {
    # extract ID column from the data frame
    ID <- .idColumn(data)
    # Extract list of individuals
    y <- unique(data[, ID])
  }
  ## Group based on magnitudes and sample within groups
  if (is.numeric(y)) {
    ## Group the numeric data based on their magnitudes
    ## and sample within those groups.

    ## When the number of samples is low, we may have
    ## issues further slicing the numeric data into
    ## groups. The number of groups will depend on the
    ## ratio of the number of folds to the sample size.
    ## At most, we will use quantiles. If the sample
    ## is too small, we just do regular unstratified
    ## CV
    cuts <- floor(length(y) / nfold)
    if (cuts < 2) {
      cuts <- 2
    }
    if (cuts > 5) {
      cuts <- 5
    }
    y <- cut(y, unique(quantile(y, probs = seq(0, 1, length = cuts), na.rm = TRUE)), include.lowest = TRUE)
  }

  if (nfold < length(y)) {
    ## reset levels so that the possible levels and
    ## the levels in the vector are the same
    y <- factor(as.character(y))
    numInClass <- table(y)
    foldVector <- vector(mode = "integer", length(y))

    ## For each class, balance the fold allocation as far
    ## as possible, then resample the remainder.
    ## The final assignment of folds is also randomized.
    for (i in seq_along(numInClass)) {
      ## create a vector of integers from 1:k as many times as possible without
      ## going over the number of samples in the class. Note that if the number
      ## of samples in a class is less than k, nothing is producd here.
      seqVector <- rep(1:nfold, numInClass[i] %/% nfold)
      ## add enough random integers to get  length(seqVector) == numInClass[i]
      if (numInClass[i] %% nfold > 0) {
        seqVector <- c(seqVector, sample(1:nfold, numInClass[i] %% nfold))
      }
      ## shuffle the integers for fold assignment and assign to this classes's data
      foldVector[which(y == dimnames(numInClass)$y[i])] <- sample(seqVector)
    }
  } else {
    foldVector <- seq(along = y)
  }

  out <- split(seq(along = y), foldVector)
  names(out) <- paste("Fold", gsub(" ", "0", format(seq(along = out))), sep = "")
  out <- foldVector

  if (!is.null(stratVar)) {
    out <- cbind(data, fold = out)
  } else {
    indv <- unique(data[, ID])
    out <- merge(data, cbind(ID = indv, fold = out))
  }
  out
}

#' Sample from uniform distribution by optim
#'
#' @param xvec A vector of min,max values . Ex:c(10,20)
#' @param N Desired number of values
#' @param medValue  Desired Median
#' @param floorT boolean indicating whether to round up
#'
#' @return Samples with approx desired median.
#' @author Vishal Sarsani
#' @export
#'
#' @examples
#' # Simulate 1000 creatine clearance values with median of 71.7 within range of c(6.7,140)
#' creatCl <- optimUnisampling(xvec=c(6.7,140), N=1000, medValue = 71.7, floorT=FALSE)
optimUnisampling <- function(xvec, N = 1000, medValue, floorT = TRUE) {
  #Function to calculate distance between sampling median and desired
  fun <- function(xvec, N = 1000) {
    xmin <- xvec[1]
    xmax <- xvec[2]
    if (floorT) {
      x <- floor(stats::runif(N, xmin, xmax))
    } else {
      x <- stats::runif(N, xmin, xmax)
    }
    xdist <- (median(x) - medValue)^2
    xdist
  }
  # Optimization
  xr <- stats::optim(xvec, fun)
  xrmin <- xr$par[[1]]
  xrmax <- xr$par[[2]]
  sampled <- stats::runif(N, min = xr$par[[1]], max = xr$par[[2]])
  if (xrmin == xvec[1] && xrmax == xvec[2] && floorT) {
    return(floor(sampled))
  } else if (xrmin == xvec[1] && xrmax == xvec[2]) {
    return(sampled)
  }
  optimUnisampling(xvec, N = N, medValue, floorT = floorT)
}

#' Format confidence bounds for a variable into bracketed notation using string formatting
#'
#' @param var a list of values for the varaible
#' @param confLower the lower bounds for each of the values
#' @param confUpper the upper bounds for each of the values
#' @param sigdig the number of significant digits
#' @author Vipul Mann
#' @noRd
addConfboundsToVar <- function(var, confLower, confUpper, sigdig = 3) {
  res <- lapply(seq_along(var), function(idx) {
    paste0(
      signif(var[idx], sigdig),
      " (",
      signif(confLower[idx], sigdig),
      ", ",
      signif(confUpper[idx], sigdig),
      ")"
    )
  })
  unlist(res)
}

#' Bootstrap nlmixr2 fit
#'
#' Bootstrap input dataset and rerun the model to get confidence bounds and aggregated parameters
#'
#' @param fit the nlmixr2 fit object
#' @param nboot an integer giving the number of bootstrapped models to
#'   be fit; default value is 200
#' @param nSampIndiv an integer specifying the number of samples in
#'   each bootstrapped sample; default is the number of unique
#'   subjects in the original dataset
#' @param stratVar Variable in the original dataset to stratify on;
#'   This is useful to distinguish between sparse and full sampling
#'   and other features you may wish to keep distinct in your
#'   bootstrap
#' @param pvalues a vector of pvalues indicating the probability of
#'   each subject to get selected; default value is NULL implying that
#'   probability of each subject is the same
#' @param restart a boolean that indicates if a previous session has
#'   to be restarted; default value is FALSE
#' @param fitName Name of fit to be saved (by default the variable
#'   name supplied to fit)
#' @param stdErrType This gives the standard error type for the
#'   updated standard errors; The current possibilities are: `"perc"`
#'   which gives the standard errors by percentiles (default), `"sd"`
#'   which gives the standard errors by the using the normal
#'   approximation of the mean with standard devaition, or `"se"`
#'   which uses the normal approximation with standard errors
#'   calculated with `nSampIndiv`
#' @param ci Confidence interval level to calculate.  Default is 0.95
#'   for a 95 percent confidence interval
#' @param plotHist A boolean indicating if a histogram plot to assess
#'   how well the bootstrap is doing.  By default this is turned off
#'   (`FALSE`)
#' @param pvalues a vector of pvalues indicating the probability of
#'   each subject to get selected; default value is `NULL` implying
#'   that probability of each subject is the same
#' @param restart A boolean to discard the saved bootstrap and start again.
#'   By default this is `FALSE`, which resumes an interrupted or incomplete
#'   bootstrap
#' @param fitName is the fit name that is used for the name of the
#'   boostrap files.  By default it is the fit provided though it
#'   could be something else.
#'
#' @param returnType this describes the return type
#'
#' - `model` this is the default and returns an updated model boostrapped
#'   confidence intervals and standard errors updated in the estimates.
#'
#' - `fitList` this returns the list of the full fits from the bootstrap.
#'
#' - `modelList` this returns the model list (which abbreviates the
#'    parameters and messages) used for the bootstrap summary
#'    statistics.
#'
#' @param parallel Integer; number of `mirai` daemons (worker processes) that
#'   fit the resamples.  With `0` (the default) or `1` they are fitted one after
#'   another in this session.  See the "Parallel estimation" section.
#'
#' @section Parallel estimation:
#'
#' With `parallel` above 1, every daemon fits one resample at a time, and the
#' threads of `rxode2::getRxThreads()` are divided over the daemons.  A daemon
#' starts its next fit while this session saves the last one.  Each daemon first
#' needs a few seconds to start and to load the model, so this does not help with
#' few resamples of a model that is fitted quickly.
#'
#' As in `rxode2`, `mirai` daemons that are already running are used as they are
#' and left running, also when there are more or fewer than `parallel`.  They can
#' be on another computer.  Otherwise they are started for this call, which takes
#' a few seconds, and stopped at the end.
#'
#' The resamples are drawn in this session before they are fitted, so they do not
#' depend on `parallel`.  A fit that fails in a daemon is tried again in this
#' session, since a daemon does not have everything that was defined here, like
#' the R functions that a model uses.  Daemons that you start yourself need the same
#' versions of the packages, and the library paths of this session
#' (`mirai::everywhere(.libPaths(p), p = .libPaths())`).
#'
#' @section Resuming and failed fits:
#'
#' Every resample and its fit are saved in a directory in the working
#' directory.  A later call with the same fit only fits the resamples that are
#' missing, whether the earlier one was interrupted or had a smaller `nboot`.
#'
#' A fit that fails is saved as `NA` and is left out of the summary, with a
#' warning.
#'
#' @author Vipul Mann, Matthew Fidler
#' @return Nothing, called for the side effects; The original fit is
#'   updated with the bootstrap confidence bands
#' @export
#' @examples
#' \dontrun{
#'
#' oneCmt <- function() {
#'   ini({
#'     tka <- 0.45; label("Ka")
#'     tcl <- 1; label("Cl")
#'     tv <- 3.45; label("V")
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
#' fit <- nlmixr2(oneCmt, nlmixr2data::theo_sd, est = "saem", control = list(print = 0))
#'
#' withr::with_tempdir({ # Run example in temp dir
#'
#' bootstrapFit(fit, nboot = 5, restart = TRUE) # overwrites any of the existing data or model files
#' bootstrapFit(fit, nboot = 7) # resumes fitting using the stored data and model files
#'
#' # Note this resumes because the total number of bootstrap samples is not 10
#'
#' bootstrapFit(fit, nboot=10)
#'
#' # Note the boostrap standard error and variance/covariance matrix is retained.
#' # If you wish to switch back you can change the covariance matrix by
#'
#' nlmixr2est::setCov(fit, "linFim")
#'
#' # And change it back again
#'
#' nlmixr2est::setCov(fit, "boot10")
#'
#' # This change will affect any simulations with uncertainty in their parameters
#'
#' # You may also do a chi-square diagnostic plot check for the bootstrap with
#' bootplot(fit)
#' })
#' }
bootstrapFit <- function(
  fit,
  nboot = 200,
  nSampIndiv,
  stratVar,
  stdErrType = c("perc", "sd", "se"),
  ci = 0.95,
  pvalues = NULL,
  restart = FALSE,
  plotHist = FALSE,
  fitName = as.character(substitute(fit)),
  returnType = c("model", "fitList", "modelList"),
  parallel = 0L
) {
  ## event bus: internal fits are silent; one event on exit (see rxEvents.R)
  force(fit)
  .evFit <- fit # the input, even if the driver reassigns `fit`
  .extraEventEnter()
  .evCall <- sys.call()
  on.exit(.extraEventExit(returnValue(), .evFit, .evCall, "bootstrap", "bootstrapFit"), add = TRUE)
  stdErrType <- match.arg(stdErrType)
  returnType <- match.arg(returnType)
  checkmate::assertIntegerish(parallel, lower = 0, len = 1, any.missing = FALSE)
  checkmate::assertNumeric(ci, lower = 0, upper = 1, len = 1, any.missing = FALSE, null.ok = FALSE)

  if (missing(stratVar)) {
    performStrat <- FALSE
  } else {
    if (!(stratVar %in% colnames(nlme::getData(fit)))) {
      cli::cli_alert_danger("{stratVar} not in data")
      stop("aborting ...stratifying variable not in data", call. = FALSE)
    }
    performStrat <- TRUE
  }

  if (is.null(fit$bootstrapMd5)) {
    bootstrapMd5 <- fit$md5
    assign("bootstrapMd5", bootstrapMd5, envir = fit$env)
  }

  if (performStrat) {
    resBootstrap <-
      modelBootstrap(
        fit,
        nboot = nboot,
        nSampIndiv = nSampIndiv,
        stratVar = stratVar,
        pvalues = pvalues,
        restart = restart,
        fitName = fitName,
        parallel = parallel,
        fits = returnType == "fitList"
      ) # multiple models

    modelsList <- resBootstrap[[1]]
    fitList <- resBootstrap[[2]]
  } else {
    resBootstrap <-
      modelBootstrap(
        fit,
        nboot = nboot,
        nSampIndiv = nSampIndiv,
        pvalues = pvalues,
        restart = restart,
        fitName = fitName,
        parallel = parallel,
        fits = returnType == "fitList"
      ) # multiple models
    modelsList <- resBootstrap[[1]]
    fitList <- resBootstrap[[2]]
  }

  if (returnType == "fitList") {
    return(fitList)
  } else if (returnType == "modelList") {
    return(modelsList)
  }

  bootSummary <-
    getBootstrapSummary(modelsList, ci = ci, stdErrType = stdErrType) # aggregate values/summary

  # modify the fit object
  nrws <- nrow(bootSummary$parFixedDf$mean)
  sigdig <- fit$control$sigdigTable

  newParFixedDf <- fit$parFixedDf
  newParFixed <- fit$parFixed

  # Add Estimate_boot
  est <- unname(bootSummary$parFixedDf$mean[1:nrws, 1])
  cLower <- unname(bootSummary$parFixedDf$confLower[1:nrws, 1])
  cUpper <- unname(bootSummary$parFixedDf$confUpper[1:nrws, 1])
  estEst <- est

  estimateBoot <- addConfboundsToVar(est, cLower, cUpper, sigdig)

  # Add SE_boot
  seBoot <- unname(bootSummary$parFixedDf$stdDev[1:nrws, 1])

  # Add Back-transformed
  est <- unname(bootSummary$parFixedDf$mean[1:nrws, 2])
  cLowerBT <- unname(bootSummary$parFixedDf$confLower[1:nrws, 2])
  cUpperBT <- unname(bootSummary$parFixedDf$confUpper[1:nrws, 2])
  backTransformed <-
    addConfboundsToVar(est, cLowerBT, cUpperBT, sigdig)
  estBT <- est

  newParFixedDf["Bootstrap Estimate"] <- estEst
  newParFixedDf["Bootstrap SE"] <- seBoot
  newParFixedDf["Bootstrap %RSE"] <- seBoot / estEst * 100
  newParFixedDf["Bootstrap CI Lower"] <- cLowerBT
  newParFixedDf["Bootstrap CI Upper"] <- cUpperBT
  newParFixedDf["Bootstrap Back-transformed"] <- estBT

  newParFixed["Bootstrap Estimate"] <- estimateBoot
  newParFixed["Bootstrap SE"] <- signif(seBoot, sigdig)
  newParFixed["Bootstrap %RSE"] <-
    signif(seBoot / estEst * 100, sigdig)
  .w <- which(regexpr("^Bootstrap +Back[-]transformed", names(newParFixed)) != -1)
  if (length(.w) >= 1) {
    newParFixed <- newParFixed[, -.w]
  }
  newParFixed[sprintf("Bootstrap Back-transformed(%s%%CI)", ci * 100)] <-
    backTransformed

  # compute bias
  bootParams <- bootSummary$parFixedDf$mean
  origParams <- data.frame(list(
    "Estimate" = fit$parFixedDf$Estimate,
    "Back-transformed" = fit$parFixedDf$`Back-transformed`
  ))
  bootstrapBiasParfixed <- abs(origParams - bootParams)
  bootstrapBiasOmega <- abs(fit$omega - bootSummary$omega$mean)

  assign("bootBiasParfixed", bootstrapBiasParfixed, envir = fit$env)
  assign("bootBiasOmega", bootstrapBiasOmega, envir = fit$env)

  assign("bootCovMatrix", bootSummary$omega$covMatrix, envir = fit$env)
  assign("bootCorMatrix", bootSummary$omega$corMatrix, envir = fit$env)
  assign("parFixedDf", newParFixedDf, envir = fit$env)
  assign("parFixed", newParFixed, envir = fit$env)
  assign("bootOmegaSummary", bootSummary$omega, envir = fit$env)
  assign("bootSummary", bootSummary, envir = fit$env)

  # plot histogram
  if (plotHist) {
    # compute delta objf values for each of the models
    origData <- nlme::getData(fit)

    if (is.null(fit$bootstrapMd5)) {
      bootstrapMd5 <- fit$md5
      assign("bootstrapMd5", bootstrapMd5, envir = fit$env)
    }

    # already exists
    output_dir <- paste0("nlmixr2BootstrapCache_", fitName, "_", fit$bootstrapMd5)

    deltOBJFloaded <- NULL
    deltOBJF <- NULL
    rxode2::rxProgress(length(modelsList))
    cli::cli_h1("Loading/Calculating \u0394 Objective function")
    # The bootstrap estimates need the same type of objective function as the fit.
    # Other methods, like saem, can have a type before they have the value.
    if (!identical(fit$est, "foce")) {
      nlmixr2est::setOfv(fit, "focei")
    }
    .objf <- fit$objf
    .ofvType <- tolower(fit$ofvType)
    deltOBJF <- lapply(seq_along(modelsList), function(i) {
      x <- readRDS(file.path(output_dir, paste0("fitEnsemble_", i, ".rds")))
      if (.bootFailed(x)) {
        return(NA_real_)
      }
      .path <- file.path(output_dir, paste0("posthoc_", i, ".rds"))
      xPosthoc <- if (file.exists(.path)) readRDS(.path)
      # one saved by an earlier version can have another objective function
      if (!is.null(xPosthoc) && identical(tolower(xPosthoc$ofvType), .ofvType)) {
        rxode2::rxTick()
      } else {
        rxode2::rxProgressStop()
        ## rxode2::rxProgressAbort("Starting to posthoc estimates")
        .msg <- paste0(gettext("Running bootstrap estimates on original data for model index: "), i)
        cli::cli_h1(.msg)
        xPosthoc <- .bootPosthoc(x, origData, .ofvType)
        .bootSave(xPosthoc, .path)
      }
      xPosthoc$objf - .objf
    })
    rxode2::rxProgressStop()

    .deltaO <- sort(abs(unlist(deltOBJF)))

    .deltaN <- length(.deltaO)

    if (.deltaN < 2L) {
      warning("at least 2 bootstrap fits need to work for the plot of the objective function", call. = FALSE)
    } else {
      .df <- length(fit$ini$est)

      .chisq <- rbind(
        data.frame(
          deltaofv = qchisq(seq(0, 0.99, 0.01), df = .df),
          quantiles = seq(0, 0.99, 0.01),
          Distribution = 1L,
          stringsAsFactors = FALSE
        ),
        data.frame(
          deltaofv = .deltaO,
          quantiles = seq(.deltaN) / .deltaN,
          Distribution = 2L,
          stringsAsFactors = FALSE
        )
      )

      .fdelta <- approxfun(seq(.deltaN) / .deltaN, .deltaO)

      .df2 <- round(mean(.deltaO, na.rm = TRUE))

      .dfD <- data.frame(
        label = paste(c("df\u2248", "df="), c(.df2, .df)),
        Distribution = c(2L, 1L),
        quantiles = 0.7,
        deltaofv = c(.fdelta(0.7), qchisq(0.7, df = .df))
      )

      .dfD$Distribution <- factor(
        .dfD$Distribution,
        c(1L, 2L),
        c("Reference distribution", "\u0394 objective function")
      )

      .chisq$Distribution <- factor(
        .chisq$Distribution,
        c(1L, 2L),
        c("Reference distribution", "\u0394 objective function")
      )
      .dataList <- list(
        dfD = .dfD,
        chisq = .chisq,
        deltaN = .deltaN,
        df2 = .df2
      )
      assign(".bootPlotData", .dataList, envir = fit$env)
    }
  }
  ## Update covariance estimate
  .nm <- names(fit$theta)[!fit$foceiSkipCov[seq_along(fit$theta)]]
  .nm <- .nm[.nm %in% dimnames(fit$bootSummary$omega$covMatrixCombined)[[1]], drop = FALSE]
  if (length(.nm) == 0) {
    stop("No parameters to update covariance matrix", call. = FALSE)
  }
  # drop = FALSE so a single retained parameter stays a 1x1 matrix for setCov()
  .cov <- fit$bootSummary$omega$covMatrixCombined[.nm, .nm, drop = FALSE]
  .setCov(fit, covMethod = .cov)
  assign("covMethod", paste0("boot", fit$bootSummary$nboot), fit$env)
  invisible(fit)
}

#' Draw a bootstrap sample of unique ids
#'
#' Uses `sample.int()` on the id positions instead of `sample()` on the
#' ids themselves; `sample(x)` treats a length one numeric `x` as
#' `seq_len(x)`, which would silently invent ids for a stratum that
#' holds a single subject.
#'
#' @param uids vector of unique ids to sample from
#' @param size number of ids to draw (with replacement)
#' @param prob optional selection probabilities, aligned with `uids`
#' @return a vector of `size` ids drawn from `uids`
#' @noRd
.sampleUid <- function(uids, size, prob = NULL) {
  uids[sample.int(length(uids), size = size, replace = TRUE, prob = prob)]
}

#' Split a bootstrap sample size across strata
#'
#' Allocates `nsamp` subjects proportionally to the number of subjects
#' in each stratum using the largest remainder method, so the strata
#' sizes always add up to exactly `nsamp`.
#'
#' @param nUid integer vector of the number of subjects in each stratum
#' @param nsamp total number of subjects to draw
#' @return an integer vector, the same length as `nUid`, summing to `nsamp`
#' @noRd
.stratSampleSize <- function(nUid, nsamp) {
  .exact <- nsamp * nUid / sum(nUid)
  .n <- floor(.exact)
  .left <- nsamp - sum(.n)
  if (.left > 0) {
    .extra <- order(.exact - .n, decreasing = TRUE)[seq_len(.left)]
    .n[.extra] <- .n[.extra] + 1
  }
  as.integer(.n)
}

#' Subset selection probabilities to the subjects of one stratum
#'
#' @param pvalues selection probabilities for `allUid`, or `NULL`
#' @param allUid every unique id in the full dataset, in `pvalues` order
#' @param uids the unique ids belonging to this stratum
#' @return the probabilities for `uids`, or `NULL` when `pvalues` is `NULL`
#' @noRd
.stratProb <- function(pvalues, allUid, uids) {
  if (is.null(pvalues)) {
    return(NULL)
  }
  pvalues[match(uids, allUid)]
}

#' Perform bootstrap-sampling from a given dataframe
#'
#' @param data the original dataframe object to sample from for bootstrapping
#'
#' @param nsamp an integer specifying the number of samples in each
#'   bootstrapped sample; default is the number of unique subjects in
#'   the original dataset
#'
#' @param uid_colname a string representing the unique ID of each
#'   subject in the data; default values is 'ID'
#'
#' @param pvalues a vector of pvalues indicating the probability of
#'   each subject to get selected; default value is NULL implying that
#'   probability of each subject is the same
#'
#' @return returns a bootstrap sampled dataframe object
#' @author Vipul Mann, Matthew Fidler
#'
#' @examples
#' sampling(data)
#' sampling(data, 10)
#' @noRd
sampling <- function(data, nsamp = NULL, uid_colname, pvalues = NULL, performStrat = FALSE, stratVar) {
  checkmate::assert_data_frame(data)

  # resolve the id column first; `nsamp` defaults to the number of
  # subjects, and `data[, uid_colname]` with a missing `uid_colname`
  # quietly selects every column instead
  if (missing(uid_colname)) {
    # search the dataframe for a column name of 'ID'
    colNames <- colnames(data)
    colNamesLower <- tolower(colNames)
    if ("id" %in% colNamesLower) {
      uid_colname <- colNames[match("id", colNamesLower)]
    } else {
      uid_colname <- "ID"
    }
  } else {
    checkmate::assert_character(uid_colname, len = 1, any.missing = FALSE)
  }
  checkmate::assert_choice(uid_colname, colnames(data))

  # [[ rather than [, so a tibble yields a vector and not a one column tibble
  idCol <- data[[uid_colname]]
  allUid <- unique(idCol)

  if (is.null(nsamp)) {
    nsamp <- length(allUid)
  }

  checkmate::assert_integerish(nsamp, lower = 2, len = 1, any.missing = FALSE)

  if (performStrat) {
    if (missing(stratVar)) {
      print("stratVar is required for stratifying")
      stop("aborting... stratVar not specified", call. = FALSE)
    }
    checkmate::assert_choice(stratVar, colnames(data))
  }

  if (!is.null(pvalues)) {
    checkmate::assert_numeric(pvalues, len = length(allUid), lower = 0, any.missing = FALSE)
  }

  # a single counter shared by every stratum; restarting it per stratum
  # would hand the same new id to subjects from different strata
  .env <- new.env(parent = emptyenv())
  .env$new_id <- 1
  # original ids in the order of the new ids, so a resample can be identified
  .env$ids <- NULL

  # the rows of each subject, so a draw is a lookup instead of a scan
  uidRows <- split(seq_len(nrow(data)), idCol)

  # populate a dataframe from the sampled uids, giving each draw a new id
  .sliceUid <- function(uids_samp) {
    .env$ids <- c(.env$ids, uids_samp)
    do.call(
      rbind,
      lapply(uids_samp, function(u) {
        data_slice <- data[uidRows[[as.character(u)]], , drop = FALSE]

        data_slice[[uid_colname]] <-
          .env$new_id # assign a new ID to the sliced dataframe
        .env$new_id <- .env$new_id + 1
        data_slice
      })
    )
  }

  if (performStrat) {
    stratCol <- as.character(data[[stratVar]])

    # a bootstrap draws whole subjects, so each subject belongs to one
    # stratum; a stratVar that changes within a subject would otherwise
    # split that subject's records between strata
    if (any(vapply(split(stratCol, idCol), function(x) length(unique(x)) > 1, logical(1)))) {
      warning(
        "'",
        stratVar,
        "' is not constant within every subject; each subject is ",
        "stratified by its first value",
        call. = FALSE
      )
    }
    uidStrat <- stratCol[match(allUid, idCol)]

    # %in% rather than == so a NA stratum keeps its own subjects
    stratLevels <- unique(uidStrat)
    stratUid <- lapply(stratLevels, function(x) allUid[uidStrat %in% x])

    # allocate on the number of subjects per stratum, not the number of
    # observations, so subjects with more records are not over-weighted
    stratN <- .stratSampleSize(lengths(stratUid), nsamp)

    sampledDataSubsets <- lapply(seq_along(stratUid), function(i) {
      uids <- stratUid[[i]]
      uids_samp <- .sampleUid(uids, size = stratN[[i]], prob = .stratProb(pvalues, allUid, uids))
      .sliceUid(uids_samp)
    })
    .ret <- do.call("rbind", sampledDataSubsets)
  } else {
    .ret <- .sliceUid(.sampleUid(allUid, size = nsamp, prob = pvalues))
  }
  attr(.ret, "bootIds") <- .env$ids
  .ret
}

#' Fitting multiple bootstrapped models without aggregaion; called by the function bootstrapFit()
#'
#' @param fit the nlmixr2 fit object
#' @param nboot an integer giving the number of bootstrapped models to be fit; default value is 100
#' @param nSampIndiv an integer specifying the number of samples in each bootstrapped sample;
#'   default is the number of unique subjects in the original dataset
#' @param pvalues a vector of pvalues indicating the probability of each subject to get selected;
#'   default value is NULL implying that probability of each subject is the same
#' @param restart a boolean that indicates if a previous session has to be restarted; default value is FALSE
#'
#' @param parallel number of `mirai` daemons
#' @param fits should the full fits be read and returned?
#'
#' @return a list with the summaries and the fits of the bootstrapped models, both in the order of the resamples; a
#'   failed fit is `NA` in both
#' @author Vipul Mann, Matthew Fidler
#' @examples
#' modelBootstrap(fit)
#' modelBootstrap(fit, 5)
#' modelBootstrap(fit, 5, 20)
#' @noRd
modelBootstrap <- function(
  fit,
  nboot = 100,
  nSampIndiv = NULL,
  stratVar,
  pvalues = NULL,
  restart = FALSE,
  fitName = "fit",
  parallel = 0L,
  fits = TRUE
) {
  nlmixr2est::assertNlmixrFit(fit)
  if (missing(stratVar)) {
    performStrat <- FALSE
    stratVar <- NULL
  } else {
    performStrat <- TRUE
  }

  data <- nlme::getData(fit)

  .w <- tolower(names(data)) == "id"
  uidCol <- names(data)[.w]

  checkmate::assert_integerish(nboot, len = 1, any.missing = FALSE, lower = 1)

  if (missing(nSampIndiv)) {
    nSampIndiv <- length(unique(data[, uidCol]))
  } else {
    checkmate::assert_integerish(
      nSampIndiv,
      len = 1,
      any.missing = FALSE,
      lower = 2
    )
  }

  # infer the ID column from data
  colNames <- names(data)
  colNamesLower <- tolower(colNames)
  if ("id" %in% colNamesLower) {
    uid_colname <- colNames[which("id" %in% colNamesLower)]
  } else {
    stop("cannot find the 'ID' column! aborting ...", call. = FALSE)
  }

  ui <- fit$finalUiEnv
  fitMeth <- getFitMethod(fit)

  if (is.null(fit$bootstrapMd5)) {
    bootstrapMd5 <- fit$md5
    assign("bootstrapMd5", bootstrapMd5, envir = fit$env)
  }
  .parentMd5 <- fit$bootstrapMd5

  output_dir <-
    paste0("nlmixr2BootstrapCache_", fitName, "_", fit$bootstrapMd5) # a new directory with this name will be created

  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  } else if (dir.exists(output_dir) && restart == TRUE) {
    unlink(output_dir, recursive = TRUE, force = TRUE) # unlink any of the previous directories
    dir.create(output_dir) # create a fresh directory
  }

  # Everything is matched by the number of the resample.  A parallel run that is
  # interrupted can leave gaps, and list.files() has 10 before 2.
  .idx <- seq_len(nboot)
  .dataFile <- .bootFile(output_dir, "boot_data", .idx)
  .modelFile <- .bootFile(output_dir, "modelsEnsemble", .idx)
  .fitFile <- .bootFile(output_dir, "fitEnsemble", .idx)

  .new <- which(!file.exists(.dataFile))
  if (length(.new) < nboot) {
    cli::cli_alert_success("resuming bootstrap data sampling using data at {paste0('./', output_dir)}")
  }
  for (.i in .new) {
    .bootSave(
      sampling(
        data,
        nsamp = nSampIndiv,
        uid_colname = uidCol,
        pvalues = pvalues,
        performStrat = performStrat,
        stratVar = stratVar
      ),
      .dataFile[.i]
    )
  }
  # a fit of a resample that was drawn again is not the fit of this resample
  unlink(c(.modelFile[.new], .fitFile[.new], .bootFile(output_dir, "posthoc", .new)))

  .todo <- which(!(file.exists(.modelFile) & file.exists(.fitFile)))
  if (length(.todo) < nboot) {
    cli::cli_alert_success(
      "resuming bootstrap model fitting: {nboot - length(.todo)} of {nboot} models are already saved"
    )
  }

  # get control settings for the 'fit' object and save computation effort by not computing the tables
  .ctl <- .bootDropSource(setQuietFastControl(fit$control))
  ui <- .bootDropSourceUi(ui)

  .save <- function(i, res) {
    # the fit first, so that a saved summary always has its fit
    .bootSave(res$fit, .fitFile[i])
    .bootSave(res$model, .modelFile[i])
  }
  if (parallel > 1L && length(.todo) > 1L) {
    .todo <- .bootFitParallel(.todo, .dataFile, ui, fitMeth, .ctl, parallel, .save, .parentMd5)
  }
  for (.i in .todo) {
    cli::cli_h1(paste0("Running nlmixr2 for model index: ", .i))
    .d <- readRDS(.dataFile[.i])
    .res <- .bootFitOne(ui, .d, fitMeth, .ctl, resample = .bootResample(.d, .parentMd5, .i))
    if (!is.null(.res$error)) {
      message("error fitting the model")
      message(.res$error)
      message("storing the models as NA ...")
    }
    .save(.i, .res)
  }

  .missing <- which(!(file.exists(.modelFile) & file.exists(.fitFile)))
  if (length(.missing) > 0L) {
    stop(
      length(.missing),
      " of the bootstrap fits stopped before they finished, for example because of too little memory; ",
      "call the function again to run only these, with a lower 'parallel' if needed",
      call. = FALSE
    )
  }

  modelsEnsemble <- lapply(.modelFile, readRDS)
  # A failed fit could be saved with the summary of the fit before it.  A fit is
  # large (tens of MB in memory), so only the files that can be an NA are read.
  .small <- which(file.size(.fitFile) < 1000)
  .small <- .small[vapply(.fitFile[.small], function(f) .bootFailed(readRDS(f)), logical(1))]
  modelsEnsemble[.small] <- list(NA)
  fitEnsemble <- if (fits) lapply(.fitFile, readRDS)
  list(modelsEnsemble, fitEnsemble)
}

#' File names of the saved bootstrap
#' @param dir directory of the saved bootstrap
#' @param what "boot_data", "modelsEnsemble" or "fitEnsemble"
#' @param i number of the resample
#' @return path
#' @noRd
.bootFile <- function(dir, what, i) {
  file.path(dir, paste0(what, "_", i, ".rds"))
}

#' Save a file so that it is either complete or absent
#' @param object object to save, or the content of an RDS file as raw bytes
#' @param file file name
#' @return nothing, called for the side effect
#' @noRd
.bootSave <- function(object, file) {
  .tmp <- paste0(file, ".tmp")
  if (is.raw(object)) {
    writeBin(object, .tmp)
  } else {
    saveRDS(object, file = .tmp)
  }
  file.rename(.tmp, file)
  invisible()
}

#' Did this bootstrap fit (or its summary) fail?
#' @param x fit or summary of a fit
#' @return `TRUE` for the `NA` that is saved for a failed fit
#' @noRd
.bootFailed <- function(x) {
  is.atomic(x) && length(x) <= 1L
}

#' Evaluate the estimates of a fit on other data
#' @param fit fit with the estimates
#' @param data data
#' @param ofvType type of the objective function, "foce" or "focei"
#' @return posthoc fit without the tables
#' @noRd
.bootPosthoc <- function(fit, data, ofvType) {
  nlmixr2(
    fit,
    data = data,
    est = "posthoc",
    control = nlmixr2est::posthocControl(
      calcTables = FALSE,
      print = 0,
      compress = FALSE,
      # without this, posthoc uses the FOCE objective function
      interaction = ofvType == "focei"
    )
  )
}

#' Drop the source text of the functions in a list
#'
#' With packages that are installed with their source text, like by 'renv' from
#' GitHub, one function of nlmixr2est carries the text of the whole package: tens
#' of MB in every fit that is saved or sent to a daemon.
#' @param x list, like a control
#' @return `x` with the same functions
#' @noRd
.bootDropSource <- function(x) {
  for (.n in names(x)) {
    if (is.function(x[[.n]]) && !is.primitive(x[[.n]]) && !is.null(attr(x[[.n]], "srcref"))) {
      x[[.n]] <- utils::removeSource(x[[.n]])
    }
  }
  x
}

#' Drop the source text of the control that is saved in a model
#' @param ui model
#' @return a copy of the model, or `ui` itself when it has no control
#' @noRd
.bootDropSourceUi <- function(ui) {
  .env <- rxode2::rxUiDecompress(ui)
  if (!is.environment(.env) || !is.list(.env$control)) {
    return(ui)
  }
  .ret <- list2env(as.list.environment(.env, all.names = TRUE), parent = parent.env(.env))
  attributes(.ret) <- attributes(.env)
  .ret$control <- .bootDropSource(.ret$control)
  .ret
}

#' Fit one resample
#'
#' This is also run in the `mirai` daemons, which could have another version of
#' this package, so it cannot use other functions of this package.
#' @param ui model
#' @param data resampled data
#' @param est estimation method
#' @param control control for the estimation method
#' @param threads number of threads to use, `NULL` to leave it as it is
#' @param resample info on the resample, from `.bootResample()`, or `NULL`
#' @return list with `fit` (the content of an RDS file with the fit, since
#'   compressing a fit can take longer than fitting it), `model` (its summary) and
#'   `error`; the first two are `NA` when there is an error
#' @noRd
.bootFitOne <- function(ui, data, est, control, threads = NULL, resample = NULL) {
  if (!is.null(threads)) {
    .old <- rxode2::getRxThreads()
    rxode2::setRxThreads(threads)
    on.exit(rxode2::setRxThreads(.old))
  }
  tryCatch(
    {
      .fit <- suppressWarnings(nlmixr2est::nlmixr2(ui, data, est = est, control = control))
      if (!is.null(resample)) {
        assign("bootstrapResample", resample, envir = .fit$env)
      }
      .file <- tempfile(fileext = ".rds")
      on.exit(unlink(.file), add = TRUE)
      saveRDS(.fit, .file)
      list(
        fit = readBin(.file, "raw", file.size(.file)),
        model = list(
          omega = .fit$omega,
          parFixedDf = .fit$parFixedDf[, c("Estimate", "Back-transformed")],
          message = .fit$message,
          warnings = .fit$warnings
        )
      )
    },
    error = function(e) {
      list(fit = NA, model = NA, error = conditionMessage(e))
    }
  )
}

#' Info on a resample that is saved with its fit
#' @param data resampled data, with the original ids in `bootIds`
#' @param parentMd5 md5 of the fit that was resampled
#' @param i number of the resample
#' @return list with `parentMd5`, `index` and `ids`
#' @noRd
.bootResample <- function(data, parentMd5, i) {
  list(parentMd5 = parentMd5, index = i, ids = attr(data, "bootIds"))
}

#' Fit resamples in mirai daemons
#'
#' @param todo numbers of the resamples to fit
#' @param dataFile file names of all the resamples
#' @param ui,est,control model, estimation method and its control
#' @param parallel number of daemons to start when there are none
#' @param save function with the number of the resample and its result; it is
#'   called in this session as soon as a fit is ready
#' @param parentMd5 md5 of the fit that was resampled, see `.bootResample()`
#' @return numbers of the resamples that failed, to try again in this session.
#'   Those that were lost with their daemon are not included.
#' @noRd
.bootFitParallel <- function(todo, dataFile, ui, est, control, parallel, save, parentMd5 = NULL) {
  .own <- !mirai::daemons_set()
  nDaemons <- sum(mirai::status()$connections)
  if (.own) {
    nDaemons <- min(parallel, length(todo))
    mirai::daemons(nDaemons)
    # new R sessions do not have the library paths of this session
    .lib <- mirai::everywhere(.libPaths(.paths), .args = list(.paths = .libPaths()), .min = nDaemons)[]
    if (any(vapply(.lib, inherits, logical(1), what = "errorValue"))) {
      warning("could not set the library paths of the mirai daemons", call. = FALSE)
    }
    on.exit(mirai::daemons(0), add = TRUE)
  }
  cli::cli_h1("Running nlmixr2 for {length(todo)} models with {nDaemons} daemon{?s}")
  .args <- list(
    .f = .bootFitOne,
    .ui = ui,
    .est = est,
    .control = control,
    .threads = max(1L, as.integer(rxode2::getRxThreads() %/% max(1L, nDaemons)))
  )
  .tasks <- lapply(todo, function(.i) {
    .d <- readRDS(dataFile[.i])
    mirai::mirai(
      .f(.ui, .data, .est, .control, .threads, .resample),
      .args = c(.args, list(.data = .d, .resample = .bootResample(.d, parentMd5, .i)))
    )
  })
  # when interrupted, with daemons that keep running
  on.exit(lapply(.tasks[.open], mirai::stop_mirai), add = TRUE, after = FALSE)
  .open <- seq_along(todo)
  .failed <- integer(0)
  while (length(.open) > 0L) {
    .ready <- .open[!vapply(.tasks[.open], mirai::unresolved, logical(1))]
    if (length(.ready) == 0L) {
      # all of them died, and nothing starts them again
      if (.own && sum(mirai::status()$connections) == 0L) {
        # a result could have arrived just before
        if (!any(!vapply(.tasks[.open], mirai::unresolved, logical(1)))) {
          break
        }
        next
      }
      Sys.sleep(0.05)
      next
    }
    for (.j in .ready) {
      .res <- .tasks[[.j]]$data
      .tasks[.j] <- list(NULL)
      .open <- setdiff(.open, .j)
      if (is.list(.res) && is.null(.res$error)) {
        save(todo[.j], .res)
        cli::cli_alert_success("model index {todo[.j]} ({length(todo) - length(.open)}/{length(todo)})")
      } else if (is.list(.res) || inherits(.res, "miraiError")) {
        .failed <- c(.failed, todo[.j])
        why <- if (is.list(.res)) .res$error else conditionMessage(.res)
        cli::cli_alert_warning("model index {todo[.j]} failed, will be tried again in this session: {why}")
      }
    }
  }
  sort(.failed)
}

#' Get the nlmixr2 method used for fitting the model
#'
#' @param fit the nlmixr2 fit object
#'
#' @return returns a string representing the method used by nlmixr2 for fitting the given model
#'
#' @author Vipul Mann, Matthew Fidler
#' @examples
#' getFitMethod(fit)
#' @noRd
getFitMethod <- function(fit) {
  if (!(inherits(fit, "nlmixr2FitCore"))) {
    stop("'fit' needs to be a nlmixr2 fit", call. = FALSE)
  }
  fit$est
}

#' Extract all the relevant variables from a set of bootstrapped models
#'
#' @param fitlist a list of lists containing information on the multiple bootstrapped models;
#'   similar to the output of modelsBootstrap() function
#' @param id a character representing the variable of interest: OBJF, AIC, omega, parFixedDf, method, message, warnings
#'
#' @return returns a vector or list across of the variable of interest from all the fits/bootstrapped models
#'
#' @author Vipul Mann, Matthew Fidler
#' @examples
#' extractVars(fitlist, 1) # returns a vector of OBJF values
#' extractVars(fitlist, 4) # returns a list of dataframes containing parFixedDf values
#' @noRd
extractVars <- function(fitlist, id = "method") {
  if (id == "method") {
    # no lapply for 'method'
    unlist(unname(fitlist[[1]][id]))
  } else {
    # if id not equal to 'method'
    res <- lapply(fitlist, function(x) {
      x[[id]]
    })

    if (
      !(id == "omega" ||
        id == "parFixedDf")
    ) {
      # check if all message strings are empty
      if (id == "message") {
        prev <- TRUE
        for (i in seq_along(res)) {
          status <- (res[[i]] == "") && prev
          prev <- status
        }
        if (status == TRUE) {
          ""
        } else {
          # if non-empty 'message'
          unlist(res)
        }
      } else {
        # if id does not equal 'message'
        unlist(res)
      }
    } else {
      # if id equals 'omega' or 'parFixedDf
      res
    }
  }
}

#' Reshape a quantile-array slice into a parameter-by-bound matrix
#'
#' `apply(x, 1:2, quantile)` returns an array with dimensions
#' `nQuantLevel x nPar x nBound`.  Selecting one quantile level with
#' `quants[k, , ]` collapses to a vector when there is a single parameter
#' (`nPar == 1`), which then breaks the 2-D subscripting in [bootstrapFit()].
#' Force the slice back to the intended matrix, taking the row count and
#' dimnames from `template` (the matching matrix of bootstrap means).
#'
#' @param quants 3-D array produced by `apply(..., 1:2, quantile)`
#' @param k quantile-level index selecting the first dimension
#' @param template matrix with the desired final shape and dimnames
#' @return a matrix with the same dimensions as `template`
#' @noRd
.bootstrapQuantSlice <- function(quants, k, template) {
  matrix(quants[k, , ], nrow = nrow(template), dimnames = dimnames(template))
}

#' Correlation matrix from a bootstrap covariance matrix
#'
#' Wraps `cov2cor()` but tolerates zero-variance entries (a parameter that did
#' not vary across the bootstrap) and stores the standard deviations on the
#' diagonal, matching the convention used by the bootstrap omega summary.
#'
#' @param covMatrix a covariance matrix
#' @return a correlation matrix with the standard deviations on the diagonal
#' @noRd
.bootstrapCombinedCor <- function(covMatrix) {
  w <- which(diag(covMatrix) == 0)
  if (length(w) > 0) {
    d <- dim(covMatrix)[1]
    corMatrix <- matrix(0, d, d)
    corMatrix[-w, -w] <- cov2cor(covMatrix[-w, -w])
  } else {
    corMatrix <- cov2cor(covMatrix)
  }
  diag(corMatrix) <- sqrt(diag(covMatrix))
  dimnames(corMatrix) <- dimnames(covMatrix)
  corMatrix
}

#' Summarize the bootstrapped fits/models
#'
#' @param fitList a list of lists containing information on the multiple bootstrapped models;
#'   similar to the output of modelsBootstrap() function
#' @return returns aggregated quantities (mean, median, standard deviation, and variance) as a list
#'   for all the quantities
#' @author Vipul Mann, Matthew Fidler
#' @inheritParams bootstrapFit
#' @examples
#' getBootstrapSummary(fitlist)
#' @noRd
getBootstrapSummary <- function(fitList, ci = 0.95, stdErrType = "perc") {
  checkmate::assertNumeric(ci, len = 1, lower = 0, upper = 1, any.missing = FALSE, null.ok = FALSE)

  .nboot <- length(fitList)
  fitList <- fitList[!vapply(fitList, .bootFailed, logical(1))]
  .nFail <- .nboot - length(fitList)
  if (length(fitList) == 0L) {
    stop("all of the bootstrap fits failed", call. = FALSE)
  }
  if (.nFail > 0L) {
    warning(.nFail, " of ", .nboot, " bootstrap fits failed and are not in the summary", call. = FALSE)
  }

  quantLevels <-
    c(0.5, (1 - ci) / 2, 1 - (1 - ci) / 2) # median, (1-ci)/2, 1-(1-ci)/2

  varIds <-
    names(fitList[[1]]) # number of different variables present in fitlist
  summaryList <- lapply(varIds, function(id) {
    # if (!(id %in% c("omega", "parFixedDf", "method", "message", "warnings"))) {
    #   varVec <- extractVars(fitList, id)
    #   mn <- mean(varVec)
    #   median <- median(varVec)
    #   sd <- sd(varVec)
    #
    #   c(
    #     mean = mn,
    #     median = median,
    #     stdDev = sd
    #   )
    # }
    if (id == "omega") {
      # omega estimates
      omegaMatlist <- extractVars(fitList, id)
      if (is.null(omegaMatlist[[1]]) || nrow(omegaMatlist[[1]]) == 0L) {
        # A model with no random effects has no omega to summarize.  Build the
        # combined covariance from the fixed-effect bootstrap estimates alone so
        # that bootstrapFit() can still update the covariance matrix.
        parFixedlist <- extractVars(fitList, id = "parFixedDf")
        parFixedlistVec <- do.call(
          "rbind",
          lapply(parFixedlist, function(x) {
            ret <- x$Estimate
            if (is.null(names(ret))) {
              ret <- stats::setNames(ret, rownames(x))
            }
            ret
          })
        )
        covMatrix <- cov(parFixedlistVec)
        return(list(
          mean = omegaMatlist[[1]],
          median = omegaMatlist[[1]],
          stdDev = omegaMatlist[[1]],
          confLower = omegaMatlist[[1]],
          confUpper = omegaMatlist[[1]],
          covMatrixCombined = covMatrix,
          corMatrixCombined = .bootstrapCombinedCor(covMatrix)
        ))
      }
      # simplify2array() collapses a list of 1x1 omega matrices (a single
      # random effect) into a plain vector, which breaks the apply(, 1:2, )
      # calls below; build the nEta x nEta x nboot array explicitly so a
      # single-eta model is handled the same as the multi-eta case.
      .nEta <- nrow(omegaMatlist[[1]])
      varVec <- array(
        unlist(omegaMatlist),
        dim = c(.nEta, .nEta, length(omegaMatlist)),
        dimnames = list(rownames(omegaMatlist[[1]]), colnames(omegaMatlist[[1]]), NULL)
      )
      mn <- apply(varVec, 1:2, mean, na.rm = TRUE)
      sd <- apply(varVec, 1:2, sd, na.rm = TRUE)

      quants <- apply(varVec, 1:2, function(x) {
        unname(quantile(x, quantLevels, na.rm = TRUE))
      })
      # quants[k, , ] would drop to a vector for a single random effect; keep
      # the nEta x nEta matrix shape (see .bootstrapQuantSlice)
      median <- .bootstrapQuantSlice(quants, 1, mn)
      confLower <- .bootstrapQuantSlice(quants, 2, mn)
      confUpper <- .bootstrapQuantSlice(quants, 3, mn)

      if (stdErrType != "perc") {
        confLower <- mn + qnorm(quantLevels[[2]]) * sd
        confUpper <- mn + qnorm(quantLevels[[3]]) * sd
      }

      # computing the covariance and correlation matrices
      # =======================================================
      parFixedOmegaBootVec <- list()
      parFixedlist <- extractVars(fitList, id = "parFixedDf")
      parFixedlistVec <- lapply(parFixedlist, function(x) {
        ret <- x$Estimate
        if (is.null(names(ret))) {
          ret <- stats::setNames(ret, rownames(x))
        }
        ret
      })
      parFixedlistVec <- do.call("rbind", parFixedlistVec)

      omgVecBoot <- list()
      omegaIdx <- seq_along(omegaMatlist)

      omgVecBoot <- lapply(omegaIdx, function(idx) {
        omgMat <- omegaMatlist[[idx]]
        omgVec <- omgMat[lower.tri(omgMat, TRUE)]
        omgVecBoot[[idx]] <- omgVec
      })
      omgVecBoot <- do.call("rbind", omgVecBoot)

      idxName <- 1
      namesList <- list()
      for (nam1 in colnames(omegaMatlist[[1]])) {
        for (nam2 in colnames(omegaMatlist[[1]])) {
          if (nam1 == nam2) {
            if (!(nam1 %in% namesList)) {
              namesList[idxName] <- nam1
              idxName <- idxName + 1
            }
          } else {
            nam <- paste0("(", nam1, ",", nam2, ")")
            namRev <- paste0("(", nam2, ",", nam1, ")")
            if (!(nam %in% namesList || namRev %in% namesList)) {
              namesList[idxName] <- nam
              idxName <- idxName + 1
            }
          }
        }
      }
      colnames(omgVecBoot) <- namesList

      .w <- which(vapply(
        namesList,
        function(x) {
          !all(omgVecBoot[, x] == 0)
        },
        logical(1),
        USE.NAMES = FALSE
      ))
      # drop = FALSE so a single retained omega entry stays a 1-column matrix
      omgVecBoot <- omgVecBoot[, .w, drop = FALSE]

      parFixedOmegaCombined <- cbind(parFixedlistVec, omgVecBoot)

      covMatrix <- cov(parFixedOmegaCombined)
      corMatrix <- .bootstrapCombinedCor(covMatrix)
      lst <- list(
        mean = mn,
        median = median,
        stdDev = sd,
        confLower = confLower,
        confUpper = confUpper,
        covMatrixCombined = covMatrix,
        corMatrixCombined = corMatrix
      )
    } else if (id == "parFixedDf") {
      # parameter estimates (dataframe)
      varVec <- extractVars(fitList, id)
      mn <-
        apply(simplify2array(lapply(varVec, as.matrix)), 1:2, mean, na.rm = TRUE)
      sd <-
        apply(simplify2array(lapply(varVec, as.matrix)), 1:2, sd, na.rm = TRUE)

      quants <-
        apply(simplify2array(lapply(varVec, as.matrix)), 1:2, function(x) {
          unname(quantile(x, quantLevels, na.rm = TRUE))
        })

      # quants[k, , ] would drop to a vector for a model with a single
      # population parameter; keep the nPar x 2 matrix shape so the downstream
      # subscripting in bootstrapFit() works (see .bootstrapQuantSlice)
      median <- .bootstrapQuantSlice(quants, 1, mn)
      confLower <- .bootstrapQuantSlice(quants, 2, mn)
      confUpper <- .bootstrapQuantSlice(quants, 3, mn)

      if (stdErrType != "perc") {
        confLower <- mn + qnorm(quantLevels[[2]]) * sd
        confUpper <- mn + qnorm(quantLevels[[3]]) * sd
      }

      lst <- list(
        mean = mn,
        median = median,
        stdDev = sd,
        confLower = confLower,
        confUpper = confUpper
      )
    } else {
      # if id equals method, message, or warning
      extractVars(fitList, id)
    }
  })

  names(summaryList) <- varIds
  # the number asked for, also when some failed, since it names the covariance
  summaryList$nboot <- .nboot
  summaryList$nFail <- .nFail
  summaryList$ci <- ci
  summaryList$warnings <- unique(summaryList$warnings)
  summaryList$message <- unique(summaryList$message)
  class(summaryList) <- "nlmixr2BoostrapSummary"
  summaryList
}

#' @export
print.nlmixr2BoostrapSummary <- function(x, ..., sigdig = NULL) {
  if (is.null(sigdig)) {
    if (any(names(x) == "sigdig")) {
      sigdig <- x$sigdig
    } else {
      sigdig <- 3
    }
  }

  # objf <- x$objf
  # aic <- x$aic
  message <- x$message
  warnings <- x$warnings

  omega <- x$omega
  parFixedDf <- x$parFixedDf

  nboot <- x$nboot
  cli::cli_h1(
    cli::col_red(
      "Summary of the bootstrap models (nboot: {nboot})"
    )
  )
  cli::cli_li(cli::col_magenta(
    cli::style_bold(
      "Omega matrices: mean, median, standard deviation, and confidence bousnds"
    ),
    cli::col_yellow(" (summary$omega)")
  ))

  lapply(seq_along(omega), function(x) {
    # a model with no random effects has empty (NULL) omega summaries; skip them
    if (is.null(omega[[x]]) || length(omega[[x]]) == 0L) {
      return(invisible())
    }
    cli::cli_text(cli::col_green(paste0("$", names(omega)[x])))
    print(signif(omega[[x]], sigdig))
  })

  cli::cli_li(cli::col_magenta(
    cli::style_bold(
      "Estimated parameters: mean, median, standard deviation, and confidence bounds"
    ),
    cli::col_yellow(" (summary$parFixedDf)")
  ))
  lapply(seq_along(parFixedDf), function(x) {
    cli::cli_text(cli::col_yellow(paste0("$", names(parFixedDf)[x])))
    print(signif(parFixedDf[[x]], sigdig))
  })

  cli::cli_li(cli::cli_text(
    cli::bg_yellow(cli::style_bold("Messages")),
    cli::col_yellow(" (summary$message)")
  ))
  print(message)

  cli::cli_li(cli::cli_text(
    cli::bg_red(cli::style_bold(cli::col_white("Warnings"))),
    cli::col_yellow(" (summary$warnings)")
  ))
  print(warnings)

  cli::cli_h1("end")
  invisible(x)
}

#' Assign a set of variables to the nlmixr2 fit environment
#'
#' @param namedVars a named list of variables that need to be assigned to the given environment
#' @param fitobject the nlmixr2 fit object that contains its environment information
#' @noRd
#'
assignToEnv <- function(namedVars, fitobject) {
  if (!inherits(fitobject, "nlmixr2FitCore")) {
    stop("'fit' needs to be a nlmixr2 fit", call. = FALSE)
  }

  if (is.null(names(namedVars))) {
    stop("'namedVars needs to be a named list", call. = FALSE)
  }

  if (length(namedVars) != length(names(namedVars))) {
    stop("'namedVars does not have all the elements named", call. = FALSE)
  }
  env <- fitobject$env
  lapply(names(namedVars), function(x) {
    assign(x, namedVars[[x]], envir = env)
  })
}

# nolint start: line_length_linter.
#' @title Produce delta objective function for boostrap
#'
#' @param x fit object
#' @param ... other parameters
#' @return Fit traceplot or nothing.
#' @author Vipul Mann,  Matthew L. Fidler
#' @references
#' R Niebecker,  MO Karlsson. (2013)
#' *Are datasets for NLME models large enough for a bootstrap to provide reliable parameter uncertainty distributions?*
#' PAGE 2013.
#' <https://www.page-meeting.org/Abstracts/are-datasets-for-nlme-models-large-enough-for-a-bootstrap-to-provide-reliable-parameter-uncertainty-distributions/>
#' @export
bootplot <- function(x, ...) {
  ## event bus: internal fits are silent; one event on exit (see rxEvents.R)
  force(x)
  .evFit <- x # the input, even if the driver reassigns `x`
  .extraEventEnter()
  .evCall <- sys.call()
  on.exit(.extraEventExit(returnValue(), .evFit, .evCall, "bootplot", "bootplot"), add = TRUE)
  UseMethod("bootplot")
}
# nolint end

#' @rdname bootplot
#' @export
#' @importFrom ggplot2 .data
bootplot.nlmixr2FitCore <- function(x, ...) {
  .fitName <- as.character(substitute(x))
  if (inherits(x, "nlmixr2FitCore")) {
    if (exists("bootSummary", x$env) && (!exists(".bootPlotData", x$env))) {
      bootstrapFit(x, x$bootSummary$nboot, plotHist = TRUE, fitName = .fitName)
    }
    if (exists(".bootPlotData", x$env)) {
      if (x$bootSummary$nboot - max(0L, x$bootSummary$nFail) != x$env$.bootPlotData$deltaN) {
        bootstrapFit(x, x$bootSummary$nboot, plotHist = TRUE, fitName = .fitName)
      }
      .bootPlotData <- x$env$.bootPlotData
      .markdown <- .bootplotMarkdown()
      .plotData(
        .bootplotFigure(
          title = .bootplotTitle(
            deltaN = .bootPlotData$deltaN,
            df2 = .bootPlotData$df2,
            nPar = length(x$ini$est),
            markdown = .markdown
          ),
          markdown = .markdown
        ),
        .bootplotData(.bootPlotData$chisq, .bootPlotData$dfD)
      )
    } else {
      stop("this nlmixr2 object does not include boostrap distribution statics for comparison", call. = FALSE)
    }
  } else {
    stop("this is not a nlmixr2 object", call. = FALSE)
  }
}

#' Plot data for `bootplot()`
#'
#' The distribution curves and their df labels in one data frame; each layer
#' selects its rows at build time (`.bootplotCurves()`, `.bootplotLabels()`),
#' so the figure stores no separate data for its layers.
#'
#' @param chisq reference and bootstrap Delta objective function curves
#' @param dfD df label positions, with a `label` column
#' @return `chisq` (with `label` set to `NA`) followed by `dfD`
#' @noRd
.bootplotData <- function(chisq, dfD) {
  chisq$label <- NA_character_
  rbind(chisq, dfD)
}

#' Layer data for the `bootplot()` curves
#'
#' @param data plot data from `.bootplotData()`
#' @return the curve rows of `data` (those without a label)
#' @noRd
.bootplotCurves <- function(data) {
  data[is.na(data$label), ]
}

#' Layer data for the `bootplot()` df labels
#'
#' @inheritParams .bootplotCurves
#' @return the label rows of `data`
#' @noRd
.bootplotLabels <- function(data) {
  data[!is.na(data$label), ]
}

#' `bootplot()` figure, without its data
#'
#' @param title plot title from `.bootplotTitle()`
#' @param markdown the title is 'ggtext' markdown colored like the curves, in
#'   place of the legend
#' @return ggplot without data; see `.plotData()`
#' @noRd
.bootplotFigure <- function(title, markdown) {
  ggplot2::ggplot(mapping = ggplot2::aes(.data$quantiles, .data$deltaofv, color = .data$Distribution)) +
    ggplot2::geom_line(data = .bootplotCurves) +
    ggplot2::ylab("\u0394 objective function") +
    ggplot2::geom_text(data = .bootplotLabels, ggplot2::aes(label = .data$label), hjust = 0) +
    ggplot2::xlab("Distribution quantiles") +
    ggplot2::scale_color_manual(values = c("red", "blue")) +
    rxode2::rxTheme() +
    ggplot2::theme(legend.position = "bottom", legend.box = "horizontal") +
    list(
      if (markdown) ggplot2::theme(plot.title = ggtext::element_markdown(), legend.position = "none"),
      ggplot2::labs(
        title = title,
        caption = "\u0394 objective function curve should be on or below the reference distribution curve"
      )
    )
}

#' Title of the `bootplot()` figure
#'
#' @param deltaN number of bootstrap models with a Delta objective function
#' @param df2 degrees of freedom matching the bootstrap Delta objective
#'   function
#' @param nPar degrees of freedom of the reference chi-squared distribution
#' @param markdown 'ggtext' markdown title colored like the curves
#' @return the title
#' @noRd
.bootplotTitle <- function(deltaN, df2, nPar, markdown) {
  if (markdown) {
    paste0(
      'Bootstrap <span style="color:blue; opacity: 0.2;">\u0394 objective function (',
      deltaN,
      " models, df\u2248",
      df2,
      ')</span> vs <span style="color:red; opacity: 0.2;">reference \u03C7\u00B2(df=',
      nPar,
      ")</style>"
    )
  } else {
    paste0("Distribution of \u0394 objective function values for ", deltaN, " df=", df2, " models")
  }
}

#' Whether `bootplot()` can use a 'ggtext' markdown title
#'
#' A function of its own so that the plain-title figure can be tested.
#'
#' @return `TRUE` when 'ggtext' is installed
#' @noRd
.bootplotMarkdown <- function() {
  requireNamespace("ggtext", quietly = TRUE)
}
