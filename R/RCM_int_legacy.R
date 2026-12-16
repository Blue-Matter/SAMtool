
#' @importFrom pbapply pblapply pbMap
#' @importFrom parallel clusterMap clusterEvalQ
.RCMInternalLegacy <- function(OM, RCMdata, condition = "catch", selectivity = "logistic", s_selectivity = "B", LWT = list(),
                               comp_like = c("multinomial", "lognormal", "mvlogistic", "dirmult1", "dirmult2"), prior = list(),
                               max_F = 3, cores = 1L, integrate = FALSE, mean_fit = FALSE, drop_nonconv = FALSE,
                               drop_highF = FALSE,
                               control = list(iter.max = 2e+05, eval.max = 4e+05), 
                               start = list(), map = list(), silent = FALSE, ...) {
  
  dots <- list(...) # can be vul_par, ivul_par, log_rec_dev, log_early_rec_dev, map_vul_par, map_ivul_par, map_log_rec_dev, map_log_early_rec_dev, rescale, plusgroup, resample, OMeff, fix_dome
  if (!is.null(dots$maxF)) max_F <- dots$maxF
  if (!is.null(dots$resample) && dots$resample && !requireNamespace("mvtnorm", quietly = TRUE)) {
    cli::cli_abort("Found argument: resample = TRUE. Please install the mvtnorm package.") # Re-sample covariance matrix
  }
  
  # Check for obsolete parameters
  if (!is.null(dots$vul_par)) cli::cli_abort("Specify vul_par via start$vul_par")
  if (!is.null(dots$ivul_par)) cli::cli_abort("Specify ivul_par via start$vul_par")
  if (!is.null(dots$log_rec_dev)) cli::cli_abort("Specify log_rec_dev via start$log_rec_dev")
  if (!is.null(dots$log_early_rec_dev)) cli::cli_abort("Specify log_early_rec_dev via start$log_early_rec_dev")
  
  if (!is.null(dots$map_vul_par)) cli::cli_abort("Specify map_vul_par via map$vul_par")
  if (!is.null(dots$map_ivul_par)) cli::cli_abort("Specify map_ivul_par via map$ivul_par")
  if (!is.null(dots$map_log_rec_dev)) cli::cli_abort("Specify map_log_rec_dev via map$log_rec_dev")
  if (!is.null(dots$map_log_early_rec_dev)) cli::cli_abort("Specify map_log_early_rec_dev via map$log_early_rec_dev")
  
  if (!is.null(dots$map_s_vul_par)) cli::cli_abort("Pass map argument of index selectivity parameters via map$ivul_par")
  if (!is.null(dots$s_vul_par)) cli::cli_abort("Pass index selectivity parameters via start$ivul_par")
  
  if (!is.null(dots$fix_dome) && dots$fix_dome) { # Obsolete
    .MsgAlert("{.arg fix_dome} is obsolete. Recommend using the {.arg map} argument in RCM.", type = "warning")
    if (is.null(map$vul_par)) .MsgAlert("{.arg fix_dome} is ignored. Use map$vul_par to fix the dome parameter.", type = "warning")
  }
  
  # Get OM inputs
  .MsgAlert("Getting biological parameters from operating model.", type = "info", silent = silent)
  if (inherits(OM, "OM")) {
    set.seed(OM@seed)
    suppressMessages({
      StockPars <- MSEtool::SampleStockPars(OM, msg = FALSE)
      FleetPars <- MSEtool::SampleFleetPars(OM, msg = FALSE)
    })
    nsim <- OM@nsim
  } else {
    cli::cli_abort("{.fun .RCMInternalLegacy} only supports legacy OM objects.")
  }
  
  # Create RCMcontrol to organize biological inputs list
  if (length(RCMdata@Chist)) {
    if (is.vector(RCMdata@Chist)) {
      nfleet <- 1
    } else {
      nfleet <- ncol(RCMdata@Chist)
    }
  } else if (length(RCMdata@Ehist)) {
    if (is.vector(RCMdata@Ehist)) {
      nfleet <- 1
    } else {
      nfleet <- ncol(RCMdata@Ehist)
    }
  } else {
    cli::cli_abort("Can not determine number of fleets from RCMdata object")
  }
  
  if (length(RCMdata@Index)) {
    if (is.vector(RCMdata@Index)) {
      nsurvey <- 1
    } else {
      nsurvey <- ncol(RCMdata@Index)
    }
  } else {
    nsurvey <- 0
  }
  
  LengthBins <- .RCMdataLengthBins(RCMdata)
  lbin <- LengthBins$lbin
  lbinmid <- LengthBins$lbinmid
  nlbin <- LengthBins$nlbin
  if (!nlbin && length(StockPars$CAL_binsmid)) { # No length data: use OM length bins (needed for length-based selectivity)
    lbin <- StockPars$CAL_bins
    lbinmid <- StockPars$CAL_binsmid
    nlbin <- length(lbinmid)
  }
  RCMcontrol <- new(
    "RCMcontrol",
    nyears = OM@nyears,
    CurrentYr = OM@CurrentYr,
    nfleet = nfleet,
    nsurvey = nsurvey,
    minage = 0L,
    maxage = OM@maxage,
    nage = OM@maxage + 1,
    plusgroup = if (!is.null(dots$plusgroup)) as.logical(dots$plusgroup) else TRUE,
    nlbin = nlbin,
    lbin = lbin,
    lbinmid = lbinmid,
    condition = match.arg(condition, choices = c("catch", "catch2", "effort"), several.ok = TRUE),
    sel_block = RCMdata@sel_block,
    selectivity = selectivity,
    s_selectivity = s_selectivity,
    SR_type = OM@SRrel,
    comp_like = match.arg(comp_like),
    LWT = LWT,
    start = start,
    vul_transform = if (!is.null(dots$vul_transform)) dots$vul_transform else TRUE,
    map = map,
    prior = prior,
    max_F = max_F, # Can be a matrix year x fleet
    nlminb_control = control,
    random = if (integrate) c("log_early_rec_dev", "log_rec_dev") else NULL,
    scale = if (!is.null(dots$rescale)) {
      dots$rescale
    } else if (any(RCMdata@Chist > 0, na.rm = TRUE)) {
      1/mean(RCMdata@Chist, na.rm = TRUE)
    } else {
      1
    },
    n_itF = if (!is.null(dots$n_itF)) dots$n_itF else 3L,
    f_name = paste("Fleet", seq_len(nfleet)),
    s_name = if (nsurvey > 0) paste("Index", seq_len(nsurvey)) else character(0),
    check = TRUE,
    silent = silent
  )
  
  # Check RCMdata
  RCMdata <- CheckRCMdata(
    RCMdata, nyears = RCMcontrol@nyears, nage = RCMcontrol@nage, nfleet = RCMcontrol@nfleet, 
    condition = RCMcontrol@condition, nsurvey = RCMcontrol@nsurvey, nlbin = RCMcontrol@nlbin, silent = silent
  )
  
  # Settings to convert RCM output to OM
  RCMconvert <- new(
    "RCMconvert",
    nsim = OM@nsim,
    proyears = OM@proyears,
    drop_nonconv = drop_nonconv,
    drop_highF = drop_highF,
    resample = if (!is.null(dots$resample)) dots$resample else FALSE
  )
  
  # Fit model
  if (cores > 1) {
    .cl <- parallel::makeCluster(as.integer(cores))
    on.exit(parallel::stopCluster(.cl))
    parallel::clusterEvalQ(.cl, suppressMessages(library(SAMtool))) # Workers need the TMB DLL
  } else {
    .cl <- NULL
  }
  .lapply <- function(X, FUN, ...) {
    if (silent) {
      if (is.null(.cl)) base::lapply(X, FUN, ...) else parallel::parLapply(.cl, X, FUN, ...)
    } else {
      pbapply::pblapply(X, FUN, ..., cl = .cl)
    }
  }
  
  # Test for identical sims
  IdenticalSims <- CheckRCMIdenticalSimsLegacy(StockPars, FleetPars, RCMdata, RCMcontrol, dots)
  if (IdenticalSims) {
    .MsgAlert("All {nsim} replicates in operating model are identical. Fitting RCM once.", type = "info", silent = silent)
    
    RCMbio <- .MakeRCMbioLegacyOM(x = 1, StockPars, FleetPars, RCMcontrol@nyears)
    MeanFitOutput <- FitRCM(RCMdata, RCMbio, RCMcontrol)
    
    if (MeanFitOutput@report$conv) {
      if (RCMconvert@resample) { # Re-sample covariance matrix
        .MsgAlert("Sampling covariance matrix for nsim = {nsim} replicates...", type = "info", silent = silent)
        MVNsamps <- mvtnorm::rmvnorm(nsim, MeanFitOutput@opt$par, MeanFitOutput@SD$cov.fixed, checkSymmetry = FALSE)
        RCMReport <- .lapply(
          seq_len(nsim), .GenerateRCMReportSamples, samps = MVNsamps, obj = MeanFitOutput@obj, conv = MeanFitOutput@report$conv
        )
      } else {
        .MsgAlert("Model converged and will be replicated for all simulations.", type = "info", silent = silent)
        RCMReport <- list(MeanFitOutput@report) 
      }
    } else {
      .MsgAlert("Model did not converge. Returning the mean-fit model for evaluation.", type = "warning")
      if (RCMconvert@resample) .MsgAlert("Could not sample covariance matrix.", type = "warning")
      RCMReport <- list(MeanFitOutput@report)
    }
    
    RCMFits <- list(MeanFitOutput) # Length 1
    conv <- rep(MeanFitOutput@report$conv, nsim)
    
  } else {
    .MsgAlert("Fitting model ({nsim} simulations) ...", type = "info", silent = silent)
    
    RCMbioList <- lapply(seq_len(nsim), .MakeRCMbioLegacyOM, StockPars = StockPars, FleetPars = FleetPars, nyears = RCMcontrol@nyears)
    .FitRCMStochastic <- function(RCMbio, RCMdata, RCMcontrol) FitRCM(RCMdata, RCMbio, RCMcontrol)
    
    if (is.null(dots$OMeff) || !dots$OMeff) {
      
      RCMFits <- .lapply(X = RCMbioList, .FitRCMStochastic, RCMdata = RCMdata, RCMcontrol = RCMcontrol)
      
    } else if (dots$OMeff) { # Legacy feature
      
      RCMdataList <- lapply(seq_len(nsim), function(x) {
        RCMdataE <- RCMdata
        RCMdataE@Ehist <- matrix(FleetPars$Find[x, seq_len(RCMcontrol@nyears)], RCMcontrol@nyears, RCMcontrol@nfleet)
        return(RCMdataE)
      })
      .map <- function(f, ...) {
        if (cores > 1) {
          parallel::clusterMap(cl = .cl, fun = f, ...)
        } else if (silent) {
          Map(f, ...)
        } else {
          pbapply::pbMap(f, ...)
        }
      }
      RCMFits <- .map(.FitRCMStochastic, RCMbio = RCMbioList, RCMdata = RCMdataList, MoreArgs = list(RCMcontrol = RCMcontrol))
    }
    
    if (mean_fit) { ### Fit to life history means if mean_fit = TRUE
      .MsgAlert("Generating additional model fit from mean values of parameters in the operating model...", type = "info", silent = silent)
      
      RCMbioMean <- .MakeRCMbioLegacyOM(x = seq_len(nsim), StockPars, FleetPars, RCMcontrol@nyears)
      MeanFitOutput <- FitRCM(RCMdata, RCMbioMean, RCMcontrol)
      
      if (!MeanFitOutput@report$conv) .MsgAlert("Mean fit model did not converge.", type = "warning")
    } else {
      MeanFitOutput <- list()
    }
    
    conv <- vapply(RCMFits, function(x) x@report$conv, logical(1))
    if (RCMconvert@resample) {
      .MsgAlert("Sampling covariance matrix once for each replicate...", type = "info", silent = silent)
      if (any(!conv)) .MsgAlert("(will not sample non-converged simulations)", type = "info", silent = silent)
      
      .ResampleRCMStochastic <- function(RCMFit) {
        if (RCMFit@report$conv) {
          samps <- mvtnorm::rmvnorm(1, RCMFit@opt$par, RCMFit@SD$cov.fixed, checkSymmetry = FALSE)
          .GenerateRCMReportSamples(1, samps = samps, obj = RCMFit@obj, conv = RCMFit@report$conv)
        } else {
          RCMFit@report
        }
      }
      RCMReport <- .lapply(RCMFits, .ResampleRCMStochastic)
    } else {
      RCMReport <- lapply(RCMFits, slot, "report")
    }
  }
  
  highF <- vapply(RCMReport, function(x) any(x$F >= RCMcontrol@max_F, na.rm = TRUE), logical(1))
  if (length(highF) == 1 && highF) {
    .MsgAlert("Model had F on the upper boundary.", type = "warning")
  } else if (sum(highF)) {
    .MsgAlert("{sum(highF)} of {nsim} model fits ({round(100 * mean(highF), 2)}%) had F on the upper boundary.", type = "warning")
  }
  
  NaF <- vapply(RCMReport, function(x) any(is.na(x$F) | is.infinite(x$F)), logical(1))
  if (length(NaF) == 1 && NaF) {
    .MsgAlert("Model had F with NA's", type = "warning")
  } else if (sum(NaF)) {
    .MsgAlert("{sum(NaF)} of {nsim} model fits ({round(100 * mean(NaF), 2)}%) had F with NA's", type = "warning")
  }
  
  keep <- !logical(OM@nsim) # Keep all simulations
  if (length(RCMFits) > 1) {
    if (!sum(conv)) {
      .MsgAlert("Non-converged for all iterations. Returning all for evaluation.", type = "warning", silent = silent)
    } else if (sum(conv) < nsim) {
      .MsgAlert("Non-converged iteration(s): {.val {which(!conv)}}", type = "warning", silent = silent)
      if (RCMconvert@drop_nonconv) {
        .MsgAlert("Non-converged iterations will be removed.", type = "info", silent = silent)
        keep <- conv & !NaF
      }
    }
    if (any(highF) && RCMconvert@drop_highF) {
      if (sum(keep & !highF)) {
        keep <- keep & !highF
        .MsgAlert("High F iterations will be removed.", type = "info", silent = silent)
      }
    }
  }
  
  ### Get parameters to update OM
  newOM <- RCMUpdateLegacyOM(
    OM, RCMReport, StockPars, obj_data = RCMFits[[1]]@obj$env$data, proyears = RCMconvert@proyears, nsim = RCMconvert@nsim, silent = silent
  )
  
  ### Output S4 object
  output <- new(
    "RCModel", 
    OM = MSEtool::SubCpars(newOM$OM, keep), 
    SSB = newOM$RCM_val$SSB[keep, , drop = FALSE], 
    NAA = newOM$RCM_val$NAA[keep, , , drop = FALSE], 
    CAA = newOM$RCM_val$CAA[keep, , , , drop = FALSE], 
    mean_fit = MeanFitOutput, 
    conv = conv[keep], 
    data = RCMdata
  )
  if (!is.null(newOM$RCM_val$CAL)) output@CAL = newOM$RCM_val$CAL[keep, , , , drop = FALSE] 
  
  if (length(RCMReport) > 1) {
    output@report <- RCMReport[keep]
  } else {
    output@report <- RCMReport # Identical sims, a single report applies to all simulations
  }
  output@config <- list(drop_sim = which(!keep), RCMcontrol = RCMcontrol, RCMconvert = RCMconvert)
  
  if (sum(RCMdata@Chist > 0, na.rm = TRUE) || RCMcontrol@nsurvey > 0) {
    output@OM@cpars$Data <- RCMdata2LegacyData(RCMdata, RCMcontrol, report = output@report, silent = silent)
    if (length(output@OM@cpars$Data@AddInd)) { # Ensure index beta = 1
      output@OM@cpars$AddIbeta <- matrix(1, nsim, RCMcontrol@nsurvey)
    }
  }
  
  # Check whether observed catches match predicted
  if (!silent && any(RCMcontrol@condition == "catch2")) .CheckRCMPredictedCatch(RCMReport, RCMdata, RCMcontrol)
  
  .MsgAlert("Complete.", type = "success", silent = silent)
  return(output)
}

RCMdata2LegacyData <- function(RCMdata, RCMcontrol, report, silent = FALSE) {
  nyears <- RCMcontrol@nyears
  nfleet <- RCMcontrol@nfleet
  nsurvey <- RCMcontrol@nsurvey
  s_sel <- .AssignRCMSelectivityInteger(RCMcontrol@s_selectivity, nfleet, silent = TRUE)
  
  .MsgAlert("Adding some RCMdata inputs into OM@cpars$Data:", type = "info", silent = silent)
  real_Data <- new("Data")
  real_Data@Year <- seq(RCMcontrol@CurrentYr - nyears + 1, RCMcontrol@CurrentYr)
  real_Data@LHYear <- max(real_Data@Year)
  real_Data@MaxAge <- RCMcontrol@maxage
  if (sum(RCMdata@Chist > 0, na.rm = TRUE) && all(!is.na(RCMdata@Chist))) {
    real_Data@Cat <- matrix(rowSums(RCMdata@Chist, na.rm = TRUE), 1, nyears)
    real_Data@CV_Cat <- sqrt(exp((rowSums(RCMdata@C_sd * RCMdata@Chist)/rowSums(RCMdata@Chist))^2 - 1)) %>% 
      matrix(1, nyears)
    
    .MsgAlert("Historical catch data added to OM@cpars$Data@Cat.", type = "info", silent = silent)
    if (nfleet > 1) .MsgAlert("Annual catch CV is a weighted average by fleet-specific catches.", type = "info", silent = silent)
  }
  if (nfleet == 1) {
    if (sum(RCMdata@CAA, na.rm = TRUE)) {
      real_Data@CAA <- aperm(RCMdata@CAA, c(3, 1, 2))
      .MsgAlert("Age comps added to OM@cpars$Data@CAA (nfleet = 1).", type = "info", silent = silent)
    }
    if (sum(RCMdata@CAL, na.rm = TRUE)) {
      real_Data@CAL <- aperm(RCMdata@CAL, c(3, 1, 2))
      real_Data@CAL_mids <- RCMcontrol@lbinmid
      real_Data@CAL_bins <- RCMcontrol@lbin
      .MsgAlert("Length comps added to OM@cpars$Data@CAL (nfleet = 1).", type = "info", silent = silent)
    }
  }
  if (.hasSlot(real_Data, "AddInd") && nsurvey > 0) {
    real_Data@AddInd <- array(
      RCMdata@Index, c(nyears, nsurvey, 1),
      dimnames = list(real_Data@Year, colnames(RCMdata@Index), 1)
    ) %>%
      aperm(perm = c(3, 2, 1))
    real_Data@CV_AddInd <- array(sqrt(exp(RCMdata@I_sd^2) - 1), c(nyears, nsurvey, 1)) %>%
      aperm(perm = c(3, 2, 1))
    
    # Note: does not accommodate indices mirrored to fleet when nfleet > 1 and fleet has time-varying sel
    real_Data@AddIndType <- vapply(s_sel, process_AddIndType, numeric(1), nfleet = nfleet)
    real_Data@AddIndV <- sapply(
      seq_len(nsurvey), process_AddIndV, report = report, s_sel = s_sel,
      n_age = RCMcontrol@nage, nfleet = nfleet, nyears = nyears,
      simplify = "array"
    ) %>%
      aperm(c(1, 3, 2))
    real_Data@AddIunits <- RCMdata@I_units
    
    .MsgAlert("Historical indices added to OM@cpars$Data@AddInd.", type = "info", silent = silent)
  }
  
  return(real_Data)
}

# Get parameters from RCM data and report list
RCMUpdateLegacyOM <- function(OM, report, StockPars = NULL, obj_data, proyears, nsim = length(report), silent = FALSE) {
  
  nage <- obj_data$max_age - obj_data$min_age + 1
  nyears <- obj_data$n_y
  RCM_val <- .RCMUpdateLegacyOMInternal(report, obj_data, proyears, nsim)
  use_prior <- obj_data$use_prior
  SR_type <- obj_data$SR_type
  
  .MsgAlert("Updating operating model:", type = "info", silent = silent)
  
  ### R0
  OM@cpars$R0 <- RCM_val$R0
  .MsgAlert("Range of unfished age-0 recruitment (OM@cpars$R0): {paste(round(range(OM@cpars$R0), 2), collapse = \" - \")}", type = "info", silent = silent)
  
  ### Depletion and init D - init D is only reported, OM setup for initD by adjusting rec devs
  .MsgAlert("Range of initial spawning depletion: {paste(round(range(RCM_val$initD), 2), collapse = \" - \")}", type = "info", silent = silent)
  
  OM@cpars$D <- RCM_val$D
  .MsgAlert("Range of spawning depletion (OM@cpars$D): {paste(round(range(OM@cpars$D), 2), collapse = \" - \")}", type = "info", silent = silent)
  
  ### Selectivity and F
  ### Find
  OM@isRel <- FALSE
  OM@cpars$V <- RCM_val$V
  OM@cpars$Find <- RCM_val$Find
  
  ### Max F
  OM@maxF <- max(OM@cpars$Find, obj_data$max_F)
  .MsgAlert("Updating OM@maxF = {round(OM@maxF, 3)}", type = "info", silent = silent)
  
  OM@cpars$qs <- rep(1, nsim)
  if (!silent) {
    .MsgAlert("Historical F set with OM@cpars$Find and OM@cpars$qs.", type = "info")
    .MsgAlert("Annual selectivity at age set in OM@cpars$V. Projection period uses selectivity of last historical year.", type = "info")
  }
  
  Eff <- apply(OM@cpars$Find, 2, range)
  OM@EffLower <- Eff[1, ]
  OM@EffUpper <- Eff[2, ]
  if (length(OM@EffYears) != nyears) OM@EffYears <- seq_len(nyears)
  if (length(OM@Esd) == 0 && is.null(OM@cpars$Esd)) OM@Esd <- c(0, 0)
  
  if (obj_data$nlbin > 0) {
    OM@cpars$CAL_bins <- obj_data$lbin
    OM@cpars$CAL_binsmid <- obj_data$lbinmid
    .MsgAlert("RCMdata length bins will be added to OM.", type = "info", silent = silent)
    if (!is.null(RCM_val$SLarray)) {
      OM@cpars$SLarray <- RCM_val$SLarray
      .MsgAlert("Annual selectivity at length set in OM@cpars$SLarray (used to simulate length data).", type = "info", silent = silent)
    }
  }
  
  ### Rec devs
  OM@cpars$Perr <- RCM_val$procsd
  .MsgAlert("Recruitment standard deviation set in OM@cpars$Perr: {paste(round(range(OM@cpars$Perr), 2), collapse = \" - \")}", type = "info", silent = silent)
  
  if (!is.null(StockPars$Perr_y)) {
    Perr_y <- StockPars$Perr_y
  } else {
    Perr_y <- matrix(1, nsim, nage-1+nyears+proyears)
  }
  Perr_y[, seq_len(nage-1)] <- RCM_val$early_Perr
  Perr_y[, nage-1 + seq_len(nyears)] <- RCM_val$Perr
  .MsgAlert("Historical recruitment deviations set in OM@cpars$Perr_y.", type = "info", silent = silent)
  
  # Resample future recruitment with autocorrelation
  OM@cpars$AC <- RCM_val$AC
  OM@AC <- range(RCM_val$AC)
  if (any(obj_data$est_rec_dev > 0) || any(obj_data$est_early_rec_dev > 0)) {
    .MsgAlert("Range of recruitment autocorrelation OM@AC: {paste(round(range(OM@AC), 2), collapse = \" - \")}", type = "info", silent = silent)
    
    OM@cpars$Perr_y <- RCM_sample_future_dev(
      obj_data$est_rec_dev, RCM_val$procsd, RCM_val$AC, 
      RCM_val$log_rec_dev, Perr_y, nage-1, nyears, proyears, silent = silent
    )
    .MsgAlert("Future recruitment deviations in OM@cpars$Perr_y sampled with autocorrelation.", type = "info", silent = silent)
  } else {
    # No sampling because we fixed rec devs in RCM
    OM@cpars$Perr_y <- Perr_y
  }
  
  ### Mesnil-Rochet stock recruit relationship
  if (SR_type == "Mesnil-Rochet" && !is.null(RCM_val$MRRmax)) {
    SRRfun <- function(SB, SRRpars) {
      MesnilRochet_SR(x = SB, Shinge = SRRpars$MRhinge, Rmax = SRRpars$MRRmax, gamma = SRRpars$MRgamma)
    }
    SRRpars <- data.frame(MRRmax = RCM_val$MRRmax, MRhinge = RCM_val$MRhinge, MRgamma = RCM_val$MRgamma)
    
    relRfun <- function(SSBpR, SRRpars) {
      MesnilRochet_SR(x = SSBpR, Shinge = SRRpars$MRhinge, Rmax = SRRpars$MRRmax, gamma = SRRpars$MRgamma,
                      isSB = FALSE)
    }
    SPRcrashfun <- function(SSBpR0, SRRpars) {
      MesnilRochet_SPRcrash(SSBpR0, Shinge = SRRpars$MRhinge, Rmax = SRRpars$MRRmax, gamma = SRRpars$MRgamma)
    }
    
    OM@cpars$SRR <- list(SRRfun = SRRfun, SRRpars = SRRpars, relRfun = relRfun, SPRcrashfun = SPRcrashfun)
    .MsgAlert("Mesnil-Rochet stock recruitment relationship specified in OM@cpars$SRR.", type = "info", silent = silent)
  }
  
  ### Assign OM variables that were used in the RCM to the output
  if (!is.null(StockPars$Len_age)) OM@cpars$Len_age <- StockPars$Len_age
  if (!is.null(StockPars$Linf)) OM@cpars$Linf <- StockPars$Linf
  if (!is.null(StockPars$K)) OM@cpars$K <- StockPars$K
  if (!is.null(StockPars$t0)) OM@cpars$t0 <- StockPars$t0
  if (!is.null(StockPars$LenCV)) OM@cpars$LenCV <- StockPars$LenCV
  if (!is.null(StockPars$LatASD)) OM@cpars$LatASD <- StockPars$LatASD
  if (!is.null(StockPars$Wt_age)) OM@cpars$Wt_age <- StockPars$Wt_age
  if (!is.null(StockPars$Mat_age)) OM@cpars$Mat_age <- StockPars$Mat_age
  
  if (!is.null(StockPars$ageMarray)) OM@cpars$ageMarray <- StockPars$ageMarray
  if (!is.null(StockPars$age95array)) OM@cpars$age95array <- StockPars$age95array
  
  if (!is.null(StockPars$L50array)) OM@cpars$L50array <- StockPars$L50array
  if (!is.null(StockPars$L95array)) OM@cpars$L95array <- StockPars$L95array
  
  if (!is.null(StockPars$Fec_Age) && !identical(StockPars$Mat_age * StockPars$Wt_age, StockPars$Fec_Age)) {
    OM@cpars$Fec_age <- StockPars$Fec_Age
  }
  
  if (SR_type != "Mesnil-Rochet") {
    if (use_prior["h"]) {
      OM@cpars$hs <- RCM_val$h
    } else if (!is.null(StockPars$hs)) {
      OM@cpars$hs <- StockPars$hs
    }
  }
  
  if (use_prior["log_M"]) {
    OM@cpars$M_ageArray <- array(RCM_val$Mest, c(nsim, nage, nyears + proyears))
  } else if (!is.null(StockPars$M_ageArray)) {
    OM@cpars$M_ageArray <- StockPars$M_ageArray
  }
  .MsgAlert("Growth, maturity, natural mortality, and stock recruit parameters from RCM are set in OM@cpars.", type = "info", silent = silent)
  
  if (!obj_data$plusgroup) {
    OM@cpars$plusgroup <- 0L
    .MsgAlert("No plus group was used in RCM.", type = "info", silent = silent)
  }
  return(list(OM = OM, RCM_val = RCM_val))
}

.RCMUpdateLegacyOMInternal <- function(report, obj_data, proyears, nsim = length(report)) {
  nyears <- obj_data$n_y
  nage <- obj_data$max_age - obj_data$min_age + 1
  out <- list()
  
  out$R0 <- vapply(report, getElement, numeric(1), "R0")
  out$initD <- vapply(report, function(x) x$E[1]/x$E0_SR, numeric(1))
  out$D <- vapply(report, function(x) x$E[length(x$E)-1]/x$E0_SR, numeric(1))
  
  make_F <- function(x) { # Extra step to avoid apical F = 0
    apicalF <- x$F
    apicalF[apicalF < 1e-4] <- 1e-4
    F_at_age <- lapply(1:ncol(apicalF), function(xx) apicalF[, xx] * x$vul[1:nyears, , xx]) %>% 
      simplify2array() %>% apply(1:2, sum)
    return(F_at_age)
  }
  F_matrix <- lapply(report, make_F)
  apical_F <- lapply(F_matrix, function(x) apply(x, 1, max))
  
  out$V <- Map("/", e1 = F_matrix, e2 = apical_F) %>% 
    sapply(expand_V_matrix, nyears = nyears, proyears = proyears, simplify = "array") %>% 
    aperm(3:1)
  out$Find <- do.call(rbind, apical_F)
  
  if (!is.null(report[[1]]$vul_len) && all(!is.na(report[[1]]$vul_len))) {
    out$SLarray <- lapply(report, make_SL, sel_block = obj_data$sel_block[1:nyears, , drop = FALSE]) %>% 
      sapply(expand_V_matrix, nyears = nyears, proyears = proyears, simplify = "array") %>% 
      aperm(3:1)
  }
  
  out$procsd <- vapply(report, getElement, numeric(1), "tau")
  
  make_Perr <- function(x, obj_data) {
    bias_corr <- ifelse(obj_data$est_rec_dev, exp(-0.5 * obj_data$pbc_recdev * x$tau^2), 1)
    res <- exp(x$log_rec_dev) * bias_corr
    res[1] <- res[1] * x$R_eq/x$R0
    return(res)
  }
  out$Perr <- vapply(report, make_Perr, numeric(nyears), obj_data = obj_data) %>% t()
  
  make_early_Perr <- function(x, plusgroup) {
    M <- x$M[1, ]
    NPR_unfished <- calc_NPR(exp(-M), length(M), plusgroup)
    #NPR_unfished <- x$NPR_unfished[1, ]
    res <- x$R_eq * x$NPR_equilibrium / x$R0 / NPR_unfished
    bias_corr <- ifelse(obj_data$est_early_rec_dev, exp(-0.5 * obj_data$pbc_early_recdev * x$tau^2), 1)
    early_dev <- exp(x$log_early_rec_dev) * bias_corr
    out <- res[-1] * early_dev
    return(rev(out))
  }
  out$early_Perr <- vapply(report, make_early_Perr, numeric(nage-1), plusgroup = obj_data$plusgroup) %>% t()
  
  out$log_rec_dev <- vapply(report, getElement, numeric(nyears), "log_rec_dev") %>% t()
  
  if (!all(out$log_rec_dev == 0)) {
    out$AC <- apply(out$log_rec_dev, 1, function(x) {
      out <- acf(x, lag.max = 1, plot = FALSE)$acf[2]
      ifelse(is.na(out), 0, out)
    })
  } else {
    out$AC <- rep(0, length(report))
  }
  
  out$h <- vapply(report, getElement, numeric(1), "h")
  out$Mest <- vapply(report, function(x) ifelse(is.null(x$Mest), NA_real_, x$Mest), numeric(1))
  
  out$SSB <- vapply(report, getElement, numeric(nyears + 1), "E") %>% t()
  out$NAA <- sapply(report, getElement, "N", simplify = "array") %>% aperm(c(3, 1, 2))
  out$CAA <- sapply(report, getElement, "CAApred", simplify = "array") %>% aperm(c(4, 1:3))
  if (!is.null(report[[1]]$CALpred)) {
    out$CAL <- sapply(report, getElement, "CALpred", simplify = "array") %>% aperm(c(4, 1:3))
  }
  
  # Mesnil Rochet parameters
  if (!is.null(report[[1]]$MR_SRR)) {
    out$MRRmax <- vapply(report, getElement, numeric(1), "MRRmax") 
    out$MRhinge <- vapply(report, getElement, numeric(1), "MRhinge") 
    out$MRgamma <- vapply(report, getElement, numeric(1), "MRgamma") 
  }
  
  if (length(report) == 1) {
    lapply(out, function(x) {
      if (is.array(x)) {
        dx <- dim(x)
        ldx <- length(dx)
        array(x, dim = c(dx[-1], nsim)) %>% aperm(c(ldx, 2:ldx - 1))
      } else {
        replicate(nsim, x)
      }
    })
  } else {
    out
  }
}
