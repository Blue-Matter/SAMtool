



RCMSingleFitLegacy <- function(StockPars, RCMdata, condition = "catch", selectivity = "logistic", s_selectivity = "B", LWT = list(),
                               comp_like = c("multinomial", "lognormal", "mvlogistic", "dirmult1", "dirmult2"), prior = list(),
                               max_F = 3, integrate = FALSE,
                               control = list(iter.max = 2e+05, eval.max = 4e+05), 
                               start = list(), map = list(), silent = FALSE, ...) {
  
  dots <- list(...)
  
  # Check maxage
  if (length(RCMdata@CAA)) {
    if (is.matrix(RCMdata@CAA)) {
      maxage <- ncol(RCMdata@CAA) - 1
    } else if (is.array(RCMdata@CAA)) {
      maxage <- dim(RCMdata@CAA)[2] - 1 
    }
    maxage <- maxage
    .MsgAlert("Assuming maximum age in model is {maxage}", type = "info", silent = silent)
  } else if (is.null(RCMdata@Misc$maxage)) {
    cli::cli_abort("No fishery catch at age found to identify maximum age. Specify maxage in RCMdata@Misc$maxage.")
  } else {
    maxage <- RCMdata@Misc$maxage
  }
  
  if (is.null(RCMdata@Misc$minage)) {
    minage <- 0
  } else {
    minage <- RCMdata@Misc$minage
  }
  .MsgAlert("Assuming minimum age in model is {minage}", type = "info", silent = silent)
  
  nage <- maxage - minage + 1
  
  nyears <- if (is.vector(RCMdata@Chist)) length(RCMdata@Chist) else nrow(RCMdata@Chist)
  if (is.null(RCMdata@Misc$CurrentYr)) {
    CurrentYr <- nyears
    .MsgAlert("Specify the last historical year in RCMdata@Misc$CurrentYr.", type = "info", silent = silent)
  } else {
    CurrentYr <- RCMdata@Misc$CurrentYr
  }
  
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
  RCMcontrol <- new(
    "RCMcontrol",
    nyears = nyears,
    CurrentYr = CurrentYr,
    nfleet = nfleet,
    nsurvey = nsurvey,
    minage = minage,
    maxage = maxage,
    nage = nage,
    plusgroup = if (!is.null(dots$plusgroup)) as.logical(dots$plusgroup) else TRUE,
    nlbin = nlbin,
    lbin = lbin,
    lbinmid = lbinmid,
    condition = match.arg(condition, choices = c("catch", "catch2", "effort"), several.ok = TRUE),
    sel_block = RCMdata@sel_block,
    selectivity = selectivity,
    s_selectivity = s_selectivity,
    SR_type = StockPars$SRrel,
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
    n_itF = if (!is.null(dots$n_itF)) dots$n_itF else 3L
  )
  RCMcontrol <- .CheckRCMcontrol(RCMcontrol, silent = silent)
  
  RCMdata <- CheckRCMdata(
    RCMdata, nyears = nyears, nage = nage, nfleet = nfleet, 
    condition = RCMcontrol@condition, nsurvey = nsurvey, nlbin = nlbin, silent = silent
  )
  
  RCMinput <- .MakeRCMinputLegacySingleFit(StockPars, nage, nyears)
  
  .MsgAlert("Fittig model..", silent = silent)
  Fit <- FitRCM(RCMdata, RCMinput, RCMcontrol)
  conv <- Fit@report$conv
  
  highF <- any(Fit@report$F >= RCMcontrol@max_F, na.rm = TRUE)
  if (highF) .MsgAlert("Model had F on the upper boundary.", type = "warning")
  
  NaF <- any(is.na(Fit@report$F) | is.infinite(Fit@report$F))
  if (NaF) .MsgAlert("Model had F with NA's", type = "warning")
  
  ### Output S4 object
  output <- new(
    "RCModel", 
    OM = new("OM"), 
    SSB = matrix(Fit@report$E, 1, nyears+1), 
    NAA = array(Fit@report$N, c(1, nyears+1, nage)),
    CAA = array(Fit@report$CAApred, c(1, nyears, nage, nfleet)), 
    mean_fit = Fit, 
    conv = conv,
    data = RCMdata,
    config = list(drop_sim = integer(0), RCMcontrol = RCMcontrol)
  )
  if (!is.null(Fit@report$CALpred)) output@CAL <- array(Fit@report$CALpred, c(1, dim(Fit@report$CALpred)))
  
  # Check whether observed catches match predicted
  if (!silent && any(RCMcontrol@condition == "catch2")) .CheckRCMPredictedCatch(list(Fit@report), RCMdata, RCMcontrol)
  
  .MsgAlert("Complete.", type = "success", silent = silent)
  
  return(output)
}

.MakeRCMinputLegacySingleFit <- function(StockPars, nage, nyears) {
  
  numerics <- c("SRrel", "R0", "Linf", "spawn_time_frac", "hs", "procsd", "ageMarray")
  sapply(numerics, function(i) if (!length(StockPars[[i]])) cli::cli_abort("Need StockPars${i} (numeric)"))
  
  # Needs to be transposed for backwards compatibility
  matrices <- c("Len_age", "LatASD", "Wt_age", "Mat_age", "Fec_Age", "M_ageArray")
  sapply(matrices, function(i) {
    j <- StockPars[[i]]
    if (!is.matrix(j)) cli::cli_abort("StockPars[[{i}]] should be a matrix")
    if (ncol(j) < nyears) cli::cli_abort("Need {nyears} columns for StockPars[[{i}]]")
    if (nrow(j) != nage) cli::cli_abort("Need {nage} rows for StockPars[[{i}]]")
  })
  
  RCMinput <- new(
    "RCMinput",
    h = StockPars$hs,
    R0 = StockPars$R0,
    sigmaR = StockPars$procsd,
    Linf = StockPars$Linf,
    AgeMaturity = min(nyears - 1, ceiling(StockPars$ageMarray)),
    SpawnTimeFrac = StockPars$spawn_time_frac,
    M = t(StockPars$M_ageArray[, seq_len(nyears)]),
    WtAge = t(StockPars$Wt_age[, seq_len(nyears)]),
    MatAge = t(StockPars$Mat_age[, seq_len(nyears)]),
    LenAge = t(StockPars$Len_age[, seq_len(nyears)]),
    LatASD = t(StockPars$LatASD[, seq_len(nyears)]),
    FecAge = t(StockPars$Fec_Age[, seq_len(nyears)]),
    LFS = 0.5 * StockPars$Linf,
    L5 = 0.25 * StockPars$Linf,
    Vmaxlen = 0.5
  )
  return(RCMinput)
}
