

.RCMInternal <- function(x, RCMcontrol, silent = FALSE, ...) {
  if (inherits(x, "data")) {
    RCMcontrol <- .UpdateRCMcontrol(RCMcontrol, data = x, Stock = 1, silent)
    RCMdata <- .data2RCMdata(x, RCMcontrol@condition)
    RCMdata <- CheckRCMdata(
      RCMdata, RCMcontrol@nyears, RCMcontrol@nage, RCMcontrol@nfleet, 
      RCMcontrol@condition, RCMcontrol@nsurvey, RCMcontrol@nlbin, silent
    )
    RCMinput <- .data2RCMinput(x)
  }
  
  Fit <- FitRCM(RCMdata, RCMinput, RCMcontrol, silent)
  return(Fit)
}

.UpdateRCMcontrol <- function(RCMcontrol, data, Stock = 1, silent = FALSE) {
  
  if (!length(RCMcontrol@nyears)) RCMcontrol@nyears <- length(Years(data))
  if (!length(RCMcontrol@CurrentYr)) RCMcontrol@CurrentYr <- YearLH(data)
  
  if (!length(RCMcontrol@nfleet)) {
    Land <- Landings(data) %>% Value()
    if (is.null(Land)) cli::cli_abort("No Landings in {.arg data} to identify nfleet")
    RCMcontrol@nfleet <- dim(Land)[2]
  }
  
  if (!length(RCMcontrol@nsurvey)) {
    .CPUE <- CPUE(data) %>% Value()
    .Survey <- Survey(data) %>% Value()
    nCPUE <- if (is.null(.CPUE)) 0 else ncol(.CPUE)
    nSurvey <- if (is.null(.Survey)) 0 else ncol(.Survey)
    RCMcontrol@nsurvey <- sum(nCPUE, nSurvey)
    .MsgAlert("{nCPUE} CPUE series and {nSurvey} indices of abundance found.", silent = silent)
  }
  
  if (!length(RCMcontrol@minage)) {
    RCMcontrol@minage <- Ages(data)[[Stock]]@MinAge
    if (!length(RCMcontrol@minage)) cli::cli_abort("No Ages in {.arg data} to identify minimum age")
  }
  if (!length(RCMcontrol@maxage)) {
    RCMcontrol@maxage <- Ages(data)[[Stock]]@MaxAge
    if (!length(RCMcontrol@maxage)) cli::cli_abort("No Ages in {.arg data} to identify maximum age")
  }
  if (!length(RCMcontrol@nage)) RCMcontrol@nage <- RCMcontrol@maxage - RCMcontrol@minage + 1
  if (!length(RCMcontrol@plusgroup)) {
    RCMcontrol@plusgroup <- Ages(data)[[Stock]]@PlusGroup
    if (!length(RCMcontrol@plusgroup)) cli::cli_abort("No Ages in {.arg data} to identify whether maximum age is a plusgroup")
  }
  if (!length(RCMcontrol@nlbin)) RCMcontrol@nlbin <- LandingsAtSize(data) %>% Classes() %>% length()
  
  if (RCMcontrol@nlbin > 0 && !length(RCMcontrol@lbinmid) && !length(RCMcontrol@lbin)) {
    lbin_left <- LandingsAtSize(data) %>% Classes()
    bin_width <- diff(lbin_left)
    RCMcontrol@lbinmid <- lbin_left + 0.5 * c(bin_width, bin_width[length(bin_width)])
    RCMcontrol@lbin <- c(lbin_left, lbin_left[length(lbin_left)] + bin_width[length(bin_width)])
  }
  
  RCMcontrol@SR_type <- LifeHistory(data) %>% SRR() %>% .SRRelCode()
  
  return(CheckRCMcontrol(RCMcontrol, silent))
}

.LifeHistoryMatrix <- function(x, nage, Year) {
  nyears <- length(Year)
  if (is.vector(x) && length(x) == nage) {
    out <- matrix(x, nyears, nage, byrow = TRUE)
  } else {
    cli::cli_abort("Currently cannot convert time-varying life history")
    Y <- as.numeric(colnames(x))
  }
  return(out)
}

.data2RCMinput <- function(data, Stock = 1) {
  RCMinput <- new("RCMinput")
  
  LH <- LifeHistory(data)[[Stock]]
  SR <- SRR(LH)
  
  RCMinput@h <- .SRRSteepness(SR)
  RCMinput@R0 <- R0(SR) %>% as.numeric()
  RCMinput@sigmaR <- SD(SR) %>% as.numeric()
  RCMinput@SpawnTimeFrac <- SpawnTimeFrac(SR)
  
  M <- NaturalMortality(LH)
  WtAge <- Weight(LH)
  MatAge <- Maturity(LH)
  FecAge <- Fecundity(LH)
  LenAge <- Length(LH)
  
  Year <- Years(data)
  nage <- Ages(data)[[Stock]] %>% Classes() %>% length()
  
  RCMinput@M <- .LifeHistoryMatrix(MeanAtAge(M)[1, , ], nage, Year)
  RCMinput@WtAge <- .LifeHistoryMatrix(MeanAtAge(WtAge)[1, , ], nage, Year)
  RCMinput@MatAge <- .LifeHistoryMatrix(MeanAtAge(MatAge)[1, , ], nage, Year)
  RCMinput@FecAge <- .LifeHistoryMatrix(MeanAtAge(FecAge)[1, , ], nage, Year)
  RCMinput@LenAge <- .LifeHistoryMatrix(MeanAtAge(LenAge)[1, , ], nage, Year)
  RCMinput@LatASD <- RCMinput@LenAge * .LifeHistoryMatrix(CVatAge(LenAge)[1, , ], nage, Year) 
  if (LenAge@Dist != "normal") .MsgAlert("RCM assumes CV of length-at-age is normal", type = "warning")
  
  return(RCMinput)
}

# Length bins: RCMdata@length_bin can be either the midpoints (equal bin widths only) or the boundaries (length nlbin + 1)
.RCMdataLengthBins <- function(RCMdata) {
  .nbin <- function(x) {
    if (length(x) && sum(x, na.rm = TRUE) > 0) {
      if (is.matrix(x)) ncol(x) else dim(x)[2]
    } else {
      0
    }
  }
  nbin_data <- max(.nbin(RCMdata@CAL), .nbin(RCMdata@IAL))
  lb <- RCMdata@length_bin
  
  if (!length(lb)) {
    if (nbin_data > 0) cli::cli_abort("Length compositions found. Provide the length bins in RCMdata@length_bin.")
    return(list(lbin = numeric(0), lbinmid = numeric(0), nlbin = 0))
  }
  if (nbin_data == 0) nbin_data <- length(lb) # No length comps (e.g., mean length only), assume midpoints
  
  if (length(lb) == nbin_data) { # Midpoints
    binWidth <- unique(round(diff(lb), 8))
    if (length(binWidth) != 1) {
      cli::cli_abort("Uneven length bins detected. Provide RCMdata@length_bin as a vector of {nbin_data + 1} bin boundaries.")
    }
    lbinmid <- lb
    lbin <- c(lb - 0.5 * binWidth, max(lb) + 0.5 * binWidth)
  } else if (length(lb) == nbin_data + 1) { # Boundaries
    lbin <- lb
    lbinmid <- 0.5 * (lb[-1] + lb[-length(lb)])
  } else {
    cli::cli_abort("length(RCMdata@length_bin) should be equal to the number of length bins ({nbin_data}, midpoints) or {nbin_data + 1} (boundaries).")
  }
  list(lbin = lbin, lbinmid = lbinmid, nlbin = length(lbinmid))
}

.CheckRCMPredictedCatch <- function(RCMReport, RCMdata, RCMcontrol) {
  CatchCheckFn <- function(report) {
    if (report$conv) {
      catch_diff <- report$Cpred/RCMdata@Chist - 1
      catch_diff <- catch_diff[, RCMcontrol@condition == "catch2"]
      flag <- max(abs(catch_diff), na.rm = TRUE) > 0.01 || any(is.na(report$Cpred))
    } else {
      flag <- FALSE
    }
    return(flag)
  }
  CatchCheck <- vapply(RCMReport, CatchCheckFn, logical(1))
  if (any(CatchCheck)) {
    .MsgAlert("Predicted catch deviates from observed catch by more than 1% in simulations: {.val {which(CatchCheck)}}", type = "warning")
  }
  invisible(CatchCheck)
}

.GenerateRCMReportSamples <- function(x, samps, obj, conv) {
  report <- obj$report(samps[x, ]) %>% .RCMPosthocUpdate(obj, par = samps[x, ])
  report$conv <- conv
  return(report)
}

RCM_sample_future_dev <- function(est_rec_dev, procsd, AC, log_rec_dev, Perr_y, maxage, nyears, proyears, silent = FALSE) {
  if (any(!est_rec_dev)) { # Sample historical rec devs for OM for most recent years
    yr_fixed_rec_dev <- which(!est_rec_dev)
    if (any(yr_fixed_rec_dev > sum(est_rec_dev))) {
      yr_hist_sample <- yr_fixed_rec_dev[yr_fixed_rec_dev > sum(est_rec_dev)] %>% min()
      nyears <- length(est_rec_dev)
      samp_hist <- Map(dev_AC, AC = AC, stdev = procsd, 
                       chain_start = log_rec_dev[, yr_hist_sample - 1],
                       MoreArgs = list(n = length(yr_hist_sample:nyears), mu = 1))
      log_rec_dev[, yr_hist_sample:nyears] <- do.call(rbind, samp_hist)
      
      Perr_y[, (maxage + yr_hist_sample):(maxage + nyears)] <- exp(log_rec_dev[, yr_hist_sample:nyears])
      .MsgAlert("Historical recruitment deviations sampled with autocorrelation starting in year {yr_hist_sample} out of OM@nyears = {nyears}", type = "info", silent = silent)
    }
  }
  samp_proj <- Map(dev_AC, AC = AC, stdev = procsd, 
                   chain_start = log_rec_dev[, nyears],
                   MoreArgs = list(n = proyears, mu = 1))
  
  Perr_y[, maxage + nyears + 1:proyears] <- exp(do.call(rbind, samp_proj))
  return(Perr_y)
}

process_AddIndType <- function(s_sel, nfleet) {
  if (s_sel == -3) { # SSB
    return(2)
  } else if (s_sel %in% c(-6, -5, -4, -2, -1, 0)) { # B (see SAMtool::int_s_sel for codes)
    return(1)
  } else if (s_sel > 0) { # Fleet
    return(ifelse(nfleet > 1, 1, 3))
  } else {
    cli::cli_abort("process_AddIndType() cannot process s_sel code = {s_sel}")
  }
}

process_AddIndV <- function(sur, report, s_sel, n_age, nfleet, nyears) { # Return a matrix of nsim x nages
  sel_B_SB <- s_sel[sur] %in% c(-3, -4) # -4 = B, -3 = SSB, coordinate with process_AddIndType() and Data@AddIndType
  sel_VB <- s_sel[sur] == 1 && nfleet == 1
  if (sel_B_SB || sel_VB) { # single-fleet VB
    out <- matrix(1, length(report), n_age)
  } else { # custom sel or multi-fleet
    out <- do.call(rbind, lapply(report, function(x) x$ivul[nyears, , sur]))
  }
  return(out)
}

#' @importFrom pbapply pbsapply
RCM_retro <- function(x, nyr = 5, y, cores = 1) {
  if (!length(x@mean_fit)) cli::cli_abort("Re-run RCM() with argument `mean_fit = TRUE`")
  
  data <- x@mean_fit@obj$env$data
  n_y <- data$n_y
  
  if (missing(y)) y <- seq(0, nyr)
  n_ret <- length(y)
    
  if (data$nfleet > 1) {
    retro_ts <- array(NA, dim = c(n_ret, n_y + 1, data$nfleet + 4))
    TS_var <- c(paste("Fleet", 1:data$nfleet, "F"), "Apical F", "SSB", "SSB_SSB0", "R")
  } else {
    retro_ts <- array(NA, dim = c(n_ret, n_y + 1, 4))
    TS_var <- c("Apical F", "SSB", "SSB_SSB0", "R")
  }
  dimnames(retro_ts) <- list(Peel = y, Year = (x@OM@CurrentYr - n_y):x@OM@CurrentYr + 1, Var = TS_var)
  
  new_args <- lapply(n_y - y, RCM_retro_subset, 
                     data = data, 
                     params = clean_tmb_parameters(x@mean_fit@obj), 
                     map = x@mean_fit@obj$env$map)
  lapply_fn <- function(i, new_args, x, n_y) {
    obj2 <- MakeADFun(data = new_args[[i]]$data, parameters = new_args[[i]]$params, map = new_args[[i]]$map,
                      random = x@mean_fit@obj$env$random, DLL = "SAMtool", silent = TRUE)
    if (any(new_args[[i]]$data$condition == 1L)) {
      if (any(is.na(obj2$report(obj2$par)$F)) || any(is.infinite(obj2$report(obj2$par)$F))) {
        for(ii in 1:10) {
          obj2$par["R0x"] <- 0.5 + obj2$par["R0x"]
          if (all(!is.na(obj2$report(obj2$par)$F)) && all(!is.infinite(obj2$report(obj2$par)$F))) break
        }
      }
    }
    mod <- optimize_TMB_model(obj2, control = list(iter.max = 2e+05, eval.max = 4e+05))
    opt2 <- mod[[1]]
    SD <- mod[[2]]
    
    if (!is.character(opt2)) {
      report <- obj2$report(obj2$env$last.par.best) %>% .RCMPosthocUpdate(obj2)
      
      y_NA <- n_y - nrow(report$F) + 1
      FMort <- rbind(report$F, matrix(NA, y_NA, ncol(report$F)))
      if (data$nfleet > 1) FMort <- cbind(FMort, apply(report$F_at_age, 1, max, na.rm = TRUE) %>% c(rep(NA, y_NA)))
      
      SSB <- c(report$E, rep(NA, y_NA - 1))
      SSB_SSB0 <- SSB/report$E0_SR
      R <- c(report$R, rep(NA, y_NA - 1))
      
      retro_ts[i, , ] <<- cbind(FMort, SSB, SSB_SSB0, R)
      
      return(SD$pdHess)
    }
    return(FALSE)
  }
  
  if (cores > 1) {
    .cl <- parallel::makeCluster(as.integer(cores))
    on.exit(parallel::stopCluster(.cl))
  }
  
  conv <- pbsapply(seq_along(y), lapply_fn, new_args = new_args, x = x, n_y = n_y,
                   cl = if (cores > 1) .cl else NULL)
  if (any(!conv)) .MsgAlert("Peels that did not converge: {.val {y[!conv]}}", type = "warning")
  
  retro <- new("retro", Model = "RCM", Name = x@OM@Name, TS_var = TS_var, TS = retro_ts)
  if (data$nfleet > 1) {  
    attr(retro, "TS_lab") <- c(paste("Fishing mortality of Fleet", 1:data$nfleet), "Apical F",
                               "Spawning biomass", "Spawning depletion", "Recruitment")
  } else {  
    attr(retro, "TS_lab") <- c(paste("Fishing mortality of Fleet", 1:data$nfleet),
                               "Spawning biomass", "Spawning depletion", "Recruitment")
  }
  return(retro)
}


RCM_retro_subset <- function(yr, data, params, map) {
  data_out <- structure(data, check.passed = NULL)
  params_out <- params
  
  if (yr < data$n_y) {
    ##### Data object
    mat <- c(
      "C_hist", "E_hist", "I_hist", "sigma_I", "sigma_C", "CAA_n", "CAL_n", "IAA_n", "IAL_n", "msize", "M_data",
      "len_age", "wt", "mat", "sel_block", "SD_LAA", "fec", "max_F", "I_delta"
    )
    mat_ind <- match(mat, names(data_out))
    data_out[mat_ind] <- lapply(data_out[mat_ind], function(x) x[1:yr, , drop = FALSE]) # n_y rows in RCM.hpp
    
    arr <- c("C_wt", "I_wt")
    arr_ind <- match(arr, names(data_out))
    data_out[arr_ind] <- lapply(data_out[arr_ind], function(x) x[1:yr, , , drop = FALSE])
    
    data_out$pbc_recdev <- data_out$pbc_recdev[1:yr]
    
    # Update nsel_block, n_y
    data_out$nsel_block <- data_out$sel_block %>% as.vector() %>% unique() %>% length()
    data_out$n_y <- yr
    
    # Array 1:yr first index
    arr <- c("CAA_hist", "CAL_hist", "IAA_hist", "IAL_hist")
    arr_ind <- match(arr, names(data_out))
    data_out[arr_ind] <- lapply(data_out[arr_ind], function(x) x[1:yr, , , drop = FALSE])
    
    # Vector 1:yr
    data_out$est_rec_dev <- data_out$est_rec_dev[1:yr]
    
    ##### Parameters
    # Update rec devs
    params_out$log_rec_dev <- params_out$log_rec_dev[1:yr]
    if (!is.null(map$log_rec_dev)) map$log_rec_dev <- map$log_rec_dev[1:yr] %>% factor()
    
    # Update F
    if (any(data_out$condition == 0L)) { # catch
      params_out$log_F_dev <- params_out$log_F_dev[1:yr, , drop = FALSE]
      
      if (any(data_out$yind_F + 1 > yr)) {
        data_out$yind_F <- as.integer(0.5 * yr)
        params_out$log_F_dev[data_out$yind_F + 1, ] <- params$log_F_dev[data$yind_F + 1, ]
      }
      
      if (!is.matrix(map$log_F_dev)) { # For newer versions of TMB (> 1.9.4 ?)
        map$log_F_dev <- map$log_F_dev %>%
          as.integer() %>%
          matrix(data$n_y, data$nfleet)
      } 
      map$log_F_dev <- map$log_F_dev[1:yr, , drop = FALSE] %>% factor()
    }
    
    ## Update nsel block if needed
    if (data$nsel_block > data_out$nsel_block) {
      sel_block_ind <- data_out$sel_block %>% as.vector() %>% unique()
      params_out$vul_par <- params_out$vul_par[, sel_block_ind, drop = FALSE]
      if (!is.null(map$vul_par)) map$vul_par <- map$vul_par[, sel_block_ind, drop = FALSE] %>% factor()
    }
  }
  
  return(list(data = data_out, params = params_out, map = map))
}

#' @importFrom abind abind
profile_likelihood_RCM <- function(x, cores = 1, ...) {
  dots <- list(...)
  if (!length(x@mean_fit)) cli::cli_abort("No model found. Re-run RCM with mean_fit = TRUE.")
  
  if (is.list(x@config) && !is.null(x@config$RCMcontrol)) {
    LWT <- x@config$RCMcontrol@LWT
  } else {
    cli::cli_abort("Cannot find likelihood weights from model fit.")
  }
  
  new_args <- list(data = x@mean_fit@obj$env$data,
                   params = clean_tmb_parameters(x@mean_fit@obj),
                   map = x@mean_fit@obj$env$map,
                   random = x@mean_fit@obj$env$random)
  
  if (!is.null(dots$D)) {
    if (length(dots) > 1) .MsgAlert("Only doing depletion profile...", type = "info")
    if (!requireNamespace("reshape2", quietly = TRUE)) {
      cli::cli_abort("Please install the reshape2 package to run this profile.")
    }
    profile_grid <- expand.grid(D = dots$D)
    
    # Create a dummy index = depletion
    n_y <- new_args$data$n_y
    n_age <- new_args$data$max_age - new_args$data$min_age + 1
    new_args$data$IAA_hist <- abind::abind(new_args$data$IAA_hist, 
                                           array(NA, c(n_y, n_age, 1)), 
                                           along = 3)
    new_args$data$IAL_hist <- abind::abind(new_args$data$IAL_hist, 
                                           array(NA, c(n_y, length(new_args$data$lbinmid), 1)), 
                                           along = 3)
    new_args$data$IAA_n <- cbind(new_args$data$IAA_n, rep(0, n_y))
    new_args$data$IAL_n <- cbind(new_args$data$IAL_n, rep(0, n_y))
    new_args$data$nsurvey <- new_args$data$nsurvey + 1
    
    new_args$data$ivul_type <- c(new_args$data$ivul_type, -3)
    new_args$data$abs_I <- c(new_args$data$abs_I, 0)
    new_args$data$I_units <- c(new_args$data$I_units, 1) 
    new_args$data$I_wt <- abind::abind(new_args$data$I_wt, new_args$data$wt[1:n_y, , drop = FALSE], along = 3)
    new_args$data$I_delta <- cbind(new_args$data$I_delta, rep(new_args$data$spawn_time_frac, n_y))
    new_args$data$est_ivul <- cbind(new_args$data$est_ivul, rep(0L, nrow(new_args$data$est_ivul)))
    new_args$data$est_q <- c(new_args$data$est_q, 0L)
    new_args$data$LWT_index <- rbind(new_args$data$LWT_index, rep(1, 3))
    
    new_args$data$use_prior <- c(new_args$data$use_prior, 0)
    new_args$data$prior_dist <- rbind(new_args$data$prior_dist, rep(NA_real_, 2))
    
    new_args$params$ivul_par <- cbind(new_args$params$ivul_par, rep(0, nrow(new_args$params$ivul_par)))
    if (!is.null(new_args$map$ivul_par)) {
      new_args$map$ivul_par <- factor(c(new_args$map$ivul_par, rep(NA, nrow(new_args$params$ivul_par))))
    }
    new_args$params$log_q <- c(new_args$params$log_q, 0)
    if (!is.null(new_args$map$log_q)) new_args$map$log_q <- factor(c(new_args$map$log_q, NA))
    new_args$params$log_compi <- rbind(new_args$params$log_compi, c(0, 0))
    if (!is.null(new_args$map$log_compi)) {
      new_args$map$log_compi <- matrix(as.integer(new_args$map$log_compi), nrow(new_args$params$log_compi) - 1, 2) %>%
        rbind(c(NA, NA)) %>% factor()
    }
    
    LWT$Index <- c(LWT$Index, 1)
    LWT$IAA <- c(LWT$IAA, 1)
    LWT$IAL <- c(LWT$IAL, 1)
    
    profile_fn <- function(i, new_args, x) { # Add new survey of SSB depletion
      SSB_index <- SSB_Isd <- rep(NA_real_, n_y)
      SSB_index[1] <- 1
      SSB_index[n_y] <- profile_grid$D[i]
      SSB_Isd[c(1, n_y)] <- 0.01
      
      new_args$data$I_hist <- cbind(new_args$data$I_hist, SSB_index)
      new_args$data$sigma_I <- cbind(new_args$data$sigma_I, SSB_Isd)
      
      obj2 <- MakeADFun(data = new_args$data, parameters = new_args$params, map = new_args$map,
                        random = x@mean_fit@obj$env$random, DLL = "SAMtool", silent = TRUE)
      mod <- optimize_TMB_model(obj2, control = list(iter.max = 2e+05, eval.max = 4e+05), do_sd = FALSE)
      report <- obj2$report(obj2$env$last.par.best)
      RCM_get_likelihoods(report, LWT = LWT, f_name = paste0("Fleet_", 1:new_args$data$nfleet),
                          s_name = paste0("Index_", 1:(new_args$data$nsurvey-1)) %>% c("SSB_depletion"))
    }
    
  } else {
    
    valid_par <- c("R0", "h", "MRRmax", "MRgamma")
    if (all(!names(dots) %in% valid_par)) cli::cli_abort("No valid parameters found for profiling.")
    
    profile_par <- valid_par[valid_par %in% names(dots)]
    profile_grid <- do.call(expand.grid, dots[profile_par])
    
    profile_fn <- function(i, new_args, x) {
      
      if (new_args$data$SR_type %in% c("BH", "Ricker")) {
        
        if ("R0" %in% profile_par) {
          new_args$params$R0x <- log(profile_grid$R0[i]  * new_args$data$rescale)
          new_args$map$R0x <- factor(NA)
        }
        if ("h" %in% profile_par) {
          new_args$map$transformed_h <- factor(NA)
          if (new_args$data$SR_type == "BH") {
            new_args$params$transformed_h <- logit((profile_grid$h[i] - 0.2)/0.8)
          } else if (new_args$data$SR_type == "Ricker") {
            new_args$params$transformed_h <- log(profile_grid$h[i] - 0.2)
          }
        }
      } else if (new_args$data$SR_type == "Mesnil-Rochet") {
        if ("MRRmax" %in% profile_par) {
          new_args$map$R0x <- factor(NA)
          new_args$params$R0x <- log(profile_grid$MRRmax[i]  * new_args$data$rescale)
        }
        if ("MRgamma" %in% profile_par) {
          new_args$map$MR_SRR[2] <- factor(NA)
          new_args$params$MR_SRR[2] <- log(profile_grid$MRgamma[i])
        }
      }
      
      obj2 <- MakeADFun(data = new_args$data, parameters = new_args$params, map = new_args$map,
                        random = new_args$random, DLL = "SAMtool", silent = TRUE)
      
      mod <- optimize_TMB_model(obj2, control = list(iter.max = 2e+05, eval.max = 4e+05), do_sd = FALSE)
      report <- obj2$report(obj2$env$last.par.best)
      RCM_get_likelihoods(report, LWT = LWT, f_name = paste0("Fleet_", 1:new_args$data$nfleet),
                          s_name = paste0("Index_", 1:new_args$data$nsurvey))
    }
    
  }
  
  if (cores > 1) {
    .cl <- parallel::makeCluster(as.integer(cores))
    on.exit(parallel::stopCluster(.cl))
  }
  
  do_profile <- pblapply(1:nrow(profile_grid), profile_fn, new_args = new_args, x = x,
                         cl = if (cores > 1) .cl else NULL)
  
  profile_grid$nll <- vapply(do_profile, function(xx) xx[[1]][1, 1], numeric(1))
  
  prof <- sapply(do_profile, RCM_nll_profile_summary) %>% t()
  prof_out <- apply(prof, 2, sum) %>% as.logical()
  
  profile_grid <- cbind(profile_grid, prof[, prof_out] %>% as.data.frame())
  
  if (!is.null(dots$D)) {
    MLE <- x@mean_fit@report$E[n_y]/x@mean_fit@report$E0_SR
  } else {
    MLE <- vapply(profile_par, function(xx) getElement(x@mean_fit@report, xx), numeric(1))
  }
  
  output <- new("prof", Model = "RCM", Par = profile_par, MLE = MLE, grid = profile_grid)
  return(output)
}

#' @importFrom dplyr select starts_with
RCM_nll_profile_summary <- function(x) { # Summary table of RCM likelihoods for each data-gear combination
  
  if (!requireNamespace("reshape2", quietly = TRUE)) {
    cli::cli_abort("Please install the reshape2 package.")
  }
  
  nll_fleet <- x[[2]][-nrow(x[[2]]), ] %>% select(starts_with("Fleet"))
  nll_fleet$Data <- rownames(nll_fleet)
  nll_fleet <- reshape2::melt(nll_fleet, id.var = "Data", value.var = "nll")
  
  nll_index <- x[[4]][-nrow(x[[4]]), ] %>% select(starts_with("Index"))
  nll_index$Data <- rownames(nll_index)
  nll_index <- reshape2::melt(nll_index, id.var = "Data", value.var = "nll")
  
  nll <- rbind(nll_fleet, nll_index)
  nll$Name <- paste(nll$variable, nll$Data)
  
  c(nll$value, x[[1]][c(2, 5, 6), 1]) %>% 
    structure(names = paste(nll$variable, nll$Data) %>% c("Recruitment Deviations", "Penalty", "Prior"))
}


expand_V_matrix <- function(x, nyears, proyears) {
  y <- matrix(x[nyears, ], proyears, ncol(x), byrow = TRUE)
  rbind(x, y)
}

make_SL <- function(x, sel_block, f = 1:ncol(x$F)) {
  apicalF <- x$F
  apicalF[apicalF < 1e-4] <- 1e-4
  
  F_at_length <- lapply(f, function(xx) {
    sel_block_f <- sel_block[, xx]
    apicalF[, xx] * t(x$vul_len[, sel_block_f])
  }) %>% 
    simplify2array() %>% 
    apply(1:2, sum)
  SL <- apply(F_at_length, 1, function(xx) xx/max(xx)) %>% t() # year x bin
  return(SL)
}
