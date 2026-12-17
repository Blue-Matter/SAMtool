
.MakeRCMParametersMap <- function(RCMcontrol, RCMbio, RCMdata) {
  
  nyears <- RCMcontrol@nyears
  nfleet <- RCMcontrol@nfleet
  maxage <- RCMcontrol@maxage
  nage <- RCMcontrol@nage
  nsurvey <- RCMcontrol@nsurvey
  
  start <- RCMcontrol@start
  map <- RCMcontrol@map
  vul_transform <- RCMcontrol@vul_transform
  Linf <- RCMbio@Linf
  SR_type <- .RCMSR_type(RCMcontrol@SR_type)
  
  ## Fishery selectivity from operating model ----
  
  # Check for functional selectivity functions (dome or logistic)
  sel_check_age <- RCMcontrol@selectivity %in% c("logistic_age", "dome_age")
  sel_check_len <- RCMcontrol@selectivity %in% c("logistic_length", "dome_length")
  sel_check <- sel_check_age | sel_check_len
  sel_free <- RCMcontrol@selectivity == "free"
  sel_freeAMAK <- RCMcontrol@selectivity %in% c("free", "AMAK")
  nsel_block <- length(RCMcontrol@selectivity)
  
  if (is.null(start$vul_par)) {
    if (any(sel_freeAMAK)) {
      cli::cli_abort("Some fleet selectivity specified to be free parameters. Provide start$vul_par matrix to RCM.")
    }
    start$vul_par <- matrix(c(RCMbio@LFS, RCMbio@L5, RCMbio@Vmaxlen), 3, nsel_block)
    start$vul_par[1, sel_check_age] <- 0.5 * maxage
    start$vul_par[2, sel_check_age] <- 0.25 * maxage
  }
  if (ncol(start$vul_par) != nsel_block) {
    cli::cli_abort("start$vul_par needs to be a matrix with {nsel_block} columns")
  }
  if (any(sel_freeAMAK) && nrow(start$vul_par) != nage) {
    cli::cli_abort("start$vul_par needs to be a matrix with {nage} rows")
  }
  
  if (vul_transform && any(sel_check)) {  # Parametric sel
    start$vul_par[2, sel_check] <- log(start$vul_par[1, sel_check] - start$vul_par[2, sel_check])
    
    start$vul_par[1, sel_check_len] <- logit(start$vul_par[1, sel_check_len]/Linf)
    start$vul_par[1, sel_check_age] <- logit(start$vul_par[1, sel_check_age]/maxage)
    
    start$vul_par[3, grepl("dome", RCMcontrol@selectivity)] <- logit(start$vul_par[3, grepl("dome", RCMcontrol@selectivity)])
  }
  
  if (is.null(map$vul_par)) {
    if (any(sel_freeAMAK)) cli::cli_abort("Some (fleet) selectivity specified to be free parameters. Provide map$vul_par matrix to RCM.")
    map$vul_par <- matrix(0, 3, nsel_block)
    map$vul_par[3, grepl("logistic", RCMcontrol@selectivity)] <- NA # Fix third parameter for logistic sel
    
    for (f in seq_len(nfleet)) {
      if (!any(RCMdata@CAA[, , f] > 0, na.rm = TRUE) && !any(RCMdata@CAL[, , f] > 0, na.rm = TRUE)) {
        map$vul_par[, unique(RCMcontrol@sel_block[, f])] <- NA # Fix sel if no comp data
      }
    }
    if (any(!is.na(map$vul_par))) map$vul_par[!is.na(map$vul_par)] <- seq_len(sum(!is.na(map$vul_par)))
  }
  if (ncol(map$vul_par) != nsel_block) {
    cli::cli_abort("{.arg map$vul_par} needs to be a matrix with {nsel_block} columns")
  }
  
  if (any(sel_freeAMAK)) { # Free parameters, convert start matrix to logit space
    if (nrow(map$vul_par) != nage) cli::cli_abort("map$vul_par needs to be a matrix with nage rows")
  }
  
  if (any(sel_free) && vul_transform) {
    if (any(start$vul_par[, sel_free] < 0 | start$vul_par[, sel_free] > 1)) {
      cli::cli_abort("There are free selectivity parameters in start$vul_par that are less than zero or greater than one.")
    }
    test_est <- !is.na(map$vul_par[, sel_free])
    start$vul_par[, sel_free][!test_est] <- logit(start$vul_par[, sel_free][!test_est], soft_bounds = FALSE)
    start$vul_par[, sel_free][test_est] <- logit(start$vul_par[, sel_free][test_est], soft_bounds = TRUE)
  }
  
  ## Index selectivity ----
  # Check for function selectivity (dome/logistic)
  nsurvey <- RCMcontrol@nsurvey
  if (nsurvey > 0) {
    sel_check_age <- RCMcontrol@s_selectivity %in% c("logistic_age", "dome_age")
    sel_check_len <- RCMcontrol@s_selectivity %in% c("logistic_length", "dome_length")
    sel_check <- sel_check_age | sel_check_len
    sel_free <- RCMcontrol@s_selectivity == "free"
    sel_mirror <- !sel_check & !sel_free
    
    if (is.null(start$ivul_par)) {
      if (any(sel_free)) cli::cli_abort("Some survey selectivity (s_selectivity) specified to be free parameters. Provide start$ivul_par matrix to RCM.")
      start$ivul_par <- matrix(c(RCMbio@LFS, RCMbio@L5, RCMbio@Vmaxlen), 3, RCMcontrol@nsurvey)
      
      start$ivul_par[1, sel_check_age] <- 0.5 * maxage
      start$ivul_par[2, sel_check_age] <- 0.25 * maxage
    }
    if (ncol(start$ivul_par) != nsurvey) cli::cli_abort("start$ivul_par needs to be a matrix with {nsurvey} columns.")
    if (any(sel_free) && nrow(start$ivul_par) != nage) {
      cli::cli_abort("start$ivul_par needs to be a matrix with {nage} rows.")
    }
    
    if (vul_transform && any(sel_check)) { # Parametric sel
      start$ivul_par[2, sel_check] <- log(start$ivul_par[1, sel_check] - start$ivul_par[2, sel_check])
      
      start$ivul_par[1, sel_check_len] <- logit(start$ivul_par[1, sel_check_len]/Linf)
      start$ivul_par[1, sel_check_age] <- logit(start$ivul_par[1, sel_check_age]/maxage)
      
      sel_dome <- grepl("dome", RCMcontrol@s_selectivity)
      start$ivul_par[3, sel_dome] <- logit(start$ivul_par[3, sel_dome])
    }
    
    if (is.null(map$ivul_par)) {
      if (any(sel_free)) cli::cli_abort("Some s_selectivity specified to be free parameters. Provide map$ivul_par matrix to RCM.")
      map$ivul_par <- matrix(0, 3, nsurvey)
      map$ivul_par[3, grepl("logistic", RCMcontrol@s_selectivity)] <- NA # if logistic
      for (s in seq_len(nsurvey)) {
        noComp <- !any(RCMdata@IAA[, , s] > 0, na.rm = TRUE) && !any(RCMdata@IAL[, , s] > 0, na.rm = TRUE)
        mirrorFleet <- !is.na(suppressWarnings(as.integer(RCMcontrol@s_selectivity[s])))
        if (RCMcontrol@s_selectivity[s] %in% c("free", "B", "SB") || noComp || mirrorFleet) map$ivul_par[, s] <- NA
      }
      if (any(!is.na(map$ivul_par))) map$ivul_par[!is.na(map$ivul_par)] <- seq_len(sum(!is.na(map$ivul_par)))
    }
    if (ncol(map$ivul_par) != nsurvey) cli::cli_abort("map$ivul_par needs to be a matrix with {nsurvey} columns.")
    
    if (any(sel_free)) { # Free parameters, convert start matrix to logit space
      if (nrow(map$ivul_par) != nage) cli::cli_abort("map$ivul_par needs to be a matrix with {nage} rows.")
      
      if (vul_transform) {
        if (any(start$ivul_par[, sel_free] < 0 | start$ivul_par[, sel_free] > 1)) {
          cli::cli_abort("There are free selectivity parameters in start$ivul_par that are less than zero or greater than one.")
        }
        test_est <- !is.na(map$ivul_par[, sel_free])
        
        start$ivul_par[, sel_free][!test_est] <- logit(start$ivul_par[, sel_free][!test_est], soft_bounds = FALSE)
        start$ivul_par[, sel_free][test_est] <- logit(start$ivul_par[, sel_free][test_est], soft_bounds = TRUE)
      }
    }
  } else {
    start$ivul_par <- matrix(0, 3, nsurvey)
    map$ivul_par <- matrix(NA, 3, nsurvey)
  }
  
  if (is.null(start$log_early_rec_dev)) start$log_early_rec_dev <- rep(0, nage - 1)
  if (length(start$log_early_rec_dev) != nage - 1) cli::cli_abort("start$log_early_rec_dev is not a vector of length {nage-1}")
  
  if (is.null(start$log_rec_dev)) start$log_rec_dev <- rep(0, nyears)
  if (length(start$log_rec_dev) != nyears) cli::cli_abort("start$log_rec_dev is not a vector of length {nyears}")
  
  ## Mesnil Rochet parameters ----
  if (is.null(start$MR_SRR)) start$MR_SRR <- c(0.8, 0.001)
  if (length(start$MR_SRR) != 2) cli::cli_abort("start$MR_SRR needs to be a length 2 vector.")
  
  ## Index q ----
  # can be either estimated by TMB or analytically calculated - see map argument later
  if (is.null(start$q)) start$q <- rep(1, nsurvey)
  if (length(start$q) != nsurvey) cli::cli_abort("start$q needs to be a length {nsurvey} vector.")
  
  ## Full parameter list ----
  TMB_params <- list(
    R0x = log(RCMbio@R0 * RCMcontrol@scale),
    transformed_h = switch(
      SR_type,
      "BH" = logit((RCMbio@h - 0.2)/0.8),
      "Ricker" = log(RCMbio@h - 0.2),
      "Mesnil-Rochet" = 0
    ),
    MR_SRR = c(logit(start$MR_SRR[1]), log(start$MR_SRR[2])), # Shinge/S0, gamma 
    log_M = log(mean(RCMbio@M[nyears, ])),
    vul_par = start$vul_par,
    ivul_par = start$ivul_par,
    log_q_effort = rep(log(0.1), nfleet), 
    log_F_dev = matrix(0, nyears, nfleet),
    log_F_equilibrium = rep(log(0.05), nfleet),
    log_CV_msize = log(RCMdata@MS_cv),
    log_tau = log(RCMbio@sigmaR),
    log_early_rec_dev = start$log_early_rec_dev, 
    log_rec_dev = start$log_rec_dev,
    log_compf = matrix(0, nfleet, 2),
    log_compi = matrix(0, nsurvey, 2),
    log_q = log(start$q)
  )
  
  if (any(RCMcontrol@condition == "catch")) {
    TMB_params$log_F_dev[as.integer(0.5 * nyears) + 1, RCMcontrol@condition == "catch"] <- log(0.5 * exp(TMB_params$log_M))
  }
  
  ## Map list (to fix parameters) ----
  map_out <- list()
  
  if (all(RCMcontrol@condition == "effort") && !sum(RCMdata@Chist, na.rm = TRUE) && is.null(RCMcontrol@prior$R0)) {
    map_out$R0x <- factor(NA) # Fix if condition on effort, no catches, and no prior on R0
  }
  if (SR_type == "Mesnil-Rochet" || is.null(RCMcontrol@prior$h)) map_out$transformed_h <- factor(NA)
  if (SR_type == "Mesnil-Rochet") {
    if (is.null(map$MR_SRR)) map$MR_SRR <- c(1, NA)  # Estimates Ehinge/E0, fixes gamma = 0.001 --> hockey-stick
    map_out$MR_SRR <- factor(map$MR_SRR)
  } else {
    map_out$MR_SRR <- factor(c(NA, NA))
  }
  
  if (is.null(RCMcontrol@prior$M)) map_out$log_M <- factor(NA)
  
  map_out$log_tau <- factor(NA)
  map_out$vul_par <- factor(map$vul_par)
  map_out$ivul_par <- factor(map$ivul_par)
  
  # Helper: returns a factor that estimates the TRUE elements of a logical vector/matrix
  .map_est <- function(est) {
    m <- rep(NA_integer_, length(est))
    m[which(est)] <- seq_len(sum(est))
    factor(m)
  }
  
  map_out$log_F_equilibrium <- .map_est(grepl("catch", RCMcontrol@condition) & RCMdata@C_eq > 0)
  map_out$log_q_effort <- .map_est(RCMcontrol@condition == "effort")
  map_out$log_F_dev <- .map_est(matrix(RCMcontrol@condition == "catch", nyears, nfleet, byrow = TRUE))
  
  map_out$log_CV_msize <- factor(rep(NA, nfleet))
  
  if (is.null(map$log_early_rec_dev)) {
    map_out$log_early_rec_dev <- factor(rep(NA, nage-1))
  } else {
    map_out$log_early_rec_dev <- factor(map$log_early_rec_dev)
    if (length(map_out$log_early_rec_dev) != nage - 1) {
      cli::cli_abort("map$log_early_rec_dev needs to be a vector of length {nage - 1}")
    }
  }
  
  if (is.null(map$log_rec_dev)) {
    map_out$log_rec_dev <- factor(1:nyears)
  } else {
    map_out$log_rec_dev <- factor(map$log_rec_dev)
    if (length(map_out$log_rec_dev) != nyears) {
      cli::cli_abort("map$log_rec_dev needs to be a vector of length {nyears}")
    }
  }
  
  LWT <- RCMcontrol@LWT
  is_dirmult <- RCMcontrol@comp_like %in% c("dirmult1", "dirmult2")
  map_out$log_compf <- local({
    est <- matrix(FALSE, nfleet, 2)
    if (is_dirmult) {
      est[, 1] <- vapply(seq_len(nfleet), function(f) LWT$CAA[f] > 0 && sum(RCMdata@CAA_ESS[, f], na.rm = TRUE) > 0, logical(1))
      est[, 2] <- vapply(seq_len(nfleet), function(f) LWT$CAL[f] > 0 && sum(RCMdata@CAL_ESS[, f], na.rm = TRUE) > 0, logical(1))
    }
    .map_est(est)
  })
  
  map_out$log_compi <- local({
    est <- matrix(FALSE, nsurvey, 2)
    if (is_dirmult && nsurvey > 0) {
      est[, 1] <- vapply(seq_len(nsurvey), function(s) LWT$IAA[s] > 0 && sum(RCMdata@IAA_ESS[, s], na.rm = TRUE) > 0, logical(1))
      est[, 2] <- vapply(seq_len(nsurvey), function(s) LWT$IAL[s] > 0 && sum(RCMdata@IAL_ESS[, s], na.rm = TRUE) > 0, logical(1))
    }
    .map_est(est)
  })
  
  # If q is not estimated, it is solved analytically - can still fix it to 1 in RCMdata@abs_I
  if (is.null(map$q)) map$q <- rep(NA, nsurvey)
  if (length(map$q) != nsurvey) cli::cli_abort("map$q must be length {nsurvey}")
  map_out$log_q <- factor(map$q)
  
  invisible(list(params = TMB_params, map = map_out))
}

.MakeRCMDataTMB <- function(RCMdata, RCMcontrol, RCMbio, parameters, map) {
  
  nyears <- RCMcontrol@nyears
  nfleet <- RCMcontrol@nfleet
  nage <- RCMcontrol@nage
  nsurvey <- RCMcontrol@nsurvey
  nlbin <- RCMcontrol@nlbin
  
  # Convert comp data to proportions, then add 1e-8 to zeros
  .tiny_comp_array <- function(x, nbin, n3) {
    if (nbin > 0 && n3 > 0) {
      apply(x, c(1, 3), tiny_comp) %>% array(c(nbin, nyears, n3)) %>% aperm(c(2, 1, 3))
    } else {
      array(0, c(nyears, nbin, n3))
    }
  }
  CAA <- .tiny_comp_array(RCMdata@CAA, nage, nfleet)
  CAL <- .tiny_comp_array(RCMdata@CAL, nlbin, nfleet)
  
  IAA <- .tiny_comp_array(RCMdata@IAA, nage, nsurvey)
  IAL <- .tiny_comp_array(RCMdata@IAL, nlbin, nsurvey)
  
  # Likelihood weights
  LWT <- RCMcontrol@LWT
  LWT_fleet <- cbind(LWT$Chist, LWT$C_eq, LWT$CAA, LWT$CAL, LWT$MS)
  LWT_index <- cbind(LWT$Index, LWT$IAA, LWT$IAL)
  
  if (.hasSlot(RCMdata, "C_wt") && length(RCMdata@C_wt)) {
    C_wt <- RCMdata@C_wt
  } else {
    C_wt <- array(RCMbio@WtAge, c(nyears, nage, nfleet))
  }
  
  if (.hasSlot(RCMdata, "I_wt") && length(RCMdata@I_wt)) {
    I_wt <- RCMdata@I_wt
  } else {
    I_wt <- array(RCMbio@WtAge, c(nyears, nage, nsurvey))
  }
  
  prior <- .UpdateRCMPrior4TMB(RCMcontrol@prior, RCMcontrol@nsurvey, RCMcontrol@SR_type, silent = TRUE)
  
  sel_block <- RCMcontrol@sel_block
  storage.mode(sel_block) <- "integer"
  nsel_block <- length(unique(as.vector(sel_block)))
  
  pbc_rec_dev <- if (length(RCMcontrol@pbc_rec_dev)) RCMcontrol@pbc_rec_dev else 1
  pbc_early_rec_dev <- if (length(RCMcontrol@pbc_early_rec_dev)) RCMcontrol@pbc_early_rec_dev else 1
  if (length(pbc_rec_dev) == 1) pbc_rec_dev <- rep(pbc_rec_dev, nyears)
  if (length(pbc_early_rec_dev) == 1) pbc_early_rec_dev <- rep(pbc_early_rec_dev, nage - 1)
  if (length(pbc_rec_dev) != nyears) cli::cli_abort("RCMcontrol@pbc_rec_dev should be length {nyears}")
  if (length(pbc_early_rec_dev) != nage - 1) cli::cli_abort("RCMcontrol@pbc_early_rec_dev should be length {nage - 1}")
  
  # 0 = fixed parameter: no bias correction, no contribution to likelihood
  # 1 = estimated parameter, not previous duplicated: potential bias correction, contribute to likelihood
  # 2 = estimated parameter, but duplicated: potential bias correction, no contribution to likelihood
  .est_dev <- function(m, n) {
    if (is.null(m)) return(rep(1L, n))
    ifelse(is.na(m), 0L, ifelse(duplicated(m), 2L, 1L))
  }
  .est_sel <- function(m, par) {
    if (is.null(m)) return(array(1L, dim(par)))
    array(ifelse(is.na(m) | duplicated(m), 0L, 1L), dim(par))
  }
  
  TMB_data <- list(
    model = "RCM", C_hist = RCMdata@Chist, C_eq = RCMdata@C_eq, C_wt = C_wt,
    sigma_C = RCMdata@C_sd, sigma_Ceq = RCMdata@C_eq_sd, 
    E_hist = RCMdata@Ehist, E_eq = RCMdata@E_eq,
    condition = vapply(RCMcontrol@condition, switch, numeric(1), "catch" = 0, "catch2" = 1, "effort" = 2) %>% as.integer(), 
    nll_C = as.integer(any(RCMcontrol@condition != "catch2")),
    I_hist = RCMdata@Index, I_wt = I_wt,
    sigma_I = RCMdata@I_sd,
    CAA_hist = CAA, CAA_n = RCMdata@CAA_ESS,
    CAL_hist = CAL, CAL_n = RCMdata@CAL_ESS,
    IAA_hist = IAA, IAA_n = RCMdata@IAA_ESS,
    IAL_hist = IAL, IAL_n = RCMdata@IAL_ESS,
    nlbin = as.integer(nlbin), lbin = RCMcontrol@lbin, lbinmid = RCMcontrol@lbinmid, 
    msize = RCMdata@MS, msize_type = RCMdata@MS_type,
    sel_block = sel_block, 
    nsel_block = nsel_block,
    n_y = as.integer(nyears), min_age = as.integer(RCMcontrol@minage), max_age = as.integer(RCMcontrol@maxage), 
    nfleet = as.integer(nfleet), nsurvey = as.integer(nsurvey),
    M_data = RCMbio@M, 
    len_age = RCMbio@LenAge,
    Linf = RCMbio@Linf,
    SD_LAA = RCMbio@LatASD, 
    wt = RCMbio@WtAge,
    mat = RCMbio@MatAge,
    fec = RCMbio@FecAge,
    vul_type = .AssignRCMSelectivityInteger(RCMcontrol@selectivity, silent = TRUE),
    ivul_type = .AssignRCMSelectivityInteger(RCMcontrol@s_selectivity, RCMcontrol@nfleet, silent = TRUE), 
    abs_I = RCMdata@abs_I, 
    I_units = as.integer(RCMdata@I_units), I_delta = RCMdata@I_delta, 
    age_error = RCMdata@age_error,
    SR_type = .RCMSR_type(RCMcontrol@SR_type), 
    LWT_fleet = LWT_fleet, LWT_index = LWT_index, 
    comp_like = RCMcontrol@comp_like,
    max_F = RCMcontrol@max_F, 
    rescale = RCMcontrol@scale, 
    ageM = as.integer(RCMbio@AgeMaturity),
    yind_F = rep(as.integer(0.5 * nyears), nfleet), 
    n_itF = as.integer(RCMcontrol@n_itF),
    plusgroup = as.integer(RCMcontrol@plusgroup),
    use_prior = prior$use_prior, prior_dist = prior$pr_matrix, 
    nll_gr = 0L, 
    est_vul = .est_sel(map$vul_par, parameters$vul_par),
    est_ivul = .est_sel(map$ivul_par, parameters$ivul_par),
    est_early_rec_dev = .est_dev(map$log_early_rec_dev, length(parameters$log_early_rec_dev)),
    est_rec_dev = .est_dev(map$log_rec_dev, length(parameters$log_rec_dev)),
    sim_process_error = 0L,
    spawn_time_frac = RCMbio@SpawnTimeFrac,
    est_q = ifelse(is.na(map$log_q), 0L, 1L),
    pbc_recdev = pbc_rec_dev,
    pbc_early_recdev = pbc_early_rec_dev,
    AMAK_min_age = RCMcontrol@AMAK_minage,
    AMAK_max_age = RCMcontrol@AMAK_maxage,
    AMAK_curv_pen = RCMcontrol@AMAK_curv_pen,
    AMAK_seldec_pen = RCMcontrol@AMAK_seldec_pen,
    AMAK_sel_sigma = RCMcontrol@AMAK_sel_sigma
  )
  
  return(TMB_data)
}

# Convert OM@SRrel-style integer (1 = BH, 2 = Ricker, 3 = Mesnil-Rochet) to the string used by RCM.hpp
.RCMSR_type <- function(SR_type) {
  if (is.character(SR_type)) {
    SR_type <- match.arg(SR_type, choices = c("BH", "Ricker", "Mesnil-Rochet"))
  } else {
    SR_type <- c("BH", "Ricker", "Mesnil-Rochet")[SR_type]
    if (length(SR_type) != 1 || is.na(SR_type)) cli::cli_abort("Can not identify stock-recruit function from RCMcontrol@SR_type")
  }
  return(SR_type)
}

#' Individual fit with Rapid Conditioning Model
#'
#' Fits the Rapid Conditioning Model (RCM) once, for a single set of biological parameters. 
#' Use directly to fit one model without an operating model.
#'
#' @param RCMdata [RCMdata-class] object containing data for fitting
#' @param RCMbio [RCMbio-class] object with the biological parameters (natural mortality, growth, maturity, fecundity, and
#' stock-recruit parameters) and the selectivity starting values
#' @param RCMcontrol An [RCMcontrol-class] object with the model structure and fitting options
#' @param silent Logical, whether to silence TMB messages to console
#'
#' @return A class [RCMfit-class] object containing the following slots:
#' - `obj` TMB object returned by [TMB::MakeADFun()]
#' - `opt` Output of [stats::nlminb()]
#' - `SD` Output of [TMB::sdreport()]
#' - `report` A list of model output from `obj$report()` evaluated at the best parameter values
#' 
#' @seealso [CheckRCMdata] [RCM] [RCMdata-class] [RCMbio-class] [RCMcontrol-class]
#' @returns [RCMfit-class] object
#' @author Q. Huynh
#' @export
FitRCM <- function(RCMdata, RCMbio, RCMcontrol, silent = TRUE) {
  if (is.null(attr(RCMcontrol, "checked"))) RCMcontrol <- CheckRCMcontrol(RCMcontrol, silent = silent)
  if (is.null(attr(RCMdata, "checked"))) {
    RCMdata <- CheckRCMdata(
      RCMdata, nyears = RCMcontrol@nyears, nage = RCMcontrol@nage, nfleet = RCMcontrol@nfleet,
      condition = RCMcontrol@condition, nsurvey = RCMcontrol@nsurvey, nlbin = RCMcontrol@nlbin, silent = silent
    )
  }
  if (is.null(attr(RCMbio, "checked"))) {
    RCMbio <- CheckRCMbio(RCMbio, RCMcontrol@nage, RCMcontrol@nyears, RCMcontrol@nlbin)
  }
  
  ParametersTMB <- .MakeRCMParametersMap(RCMcontrol, RCMbio, RCMdata)
  DataTMB <- .MakeRCMDataTMB(
    RCMdata, RCMcontrol, RCMbio,
    parameters = ParametersTMB$params, map = ParametersTMB$map
  )
  
  obj <- MakeADFun(
    data = DataTMB, parameters = ParametersTMB$params, map = ParametersTMB$map, random = RCMcontrol@random,
    DLL = "SAMtool", silent = TRUE
  )
  
  if (any(RCMcontrol@condition == "catch2")) {
    if (any(is.na(obj$report(obj$par)$F)) || any(is.infinite(obj$report(obj$par)$F))) {
      for (i in seq_len(10)) {
        obj$par["R0x"] <- 0.5 + obj$par["R0x"]
        if (all(!is.na(obj$report(obj$par)$F)) && all(!is.infinite(obj$report(obj$par)$F))) break
      }
    }
  }
  
  mod <- optimize_TMB_model(obj, RCMcontrol@nlminb_control)
  opt <- mod$opt
  SD <- mod$SD
  report <- obj$report(obj$env$last.par.best) %>% .RCMPosthocUpdate(obj)
  report$conv <- !is.character(opt) && !is.character(SD) && isTRUE(SD$pdHess)
  
  RCMfit <- new(
    "RCMfit",
    obj = obj,
    opt = opt,
    SD = SD,
    report = report,
    RCMdata = RCMdata,
    RCMcontrol = RCMcontrol,
    RCMbio = RCMbio
  )
  return(RCMfit)
}

CheckRCMIdenticalSimsLegacy <- function(StockPars, FleetPars, RCMdata, RCMcontrol, dots) {
  
  vector_fn <- function(x) CloseToSame(x, mean(x))
  array_fn <- function(x) {
    x_mean <- apply(x, 2:length(dim(x)), mean)
    all(apply(x, 1, CloseToSame, x_mean))
  }
  check_vector_or_array <- function(x) if (is.null(dim(x))) vector_fn(x) else array_fn(x)
  
  StockPars_subset <- StockPars[c("hs", "procsd", "ageMarray", "M_ageArray", "Linf", "Len_age", "Wt_age", "Mat_age", "Fec_Age")]
  if (any(RCMdata@CAL > 0, na.rm = TRUE) || any(RCMdata@IAL > 0, na.rm = TRUE) || 
     (RCMdata@MS_type == "length" & any(RCMdata@MS > 0, na.rm = TRUE))) {
    StockPars_subset <- c(StockPars_subset, StockPars["LenCV"])
  }
  StockPars_subset <- StockPars_subset[!vapply(StockPars_subset, is.null, logical(1))]
  S_test <- vapply(StockPars_subset, check_vector_or_array, logical(1))
  
  if (RCMcontrol@nfleet == 1 && !any(RCMdata@CAL > 0, na.rm = TRUE) && !any(RCMdata@CAA > 0, na.rm = TRUE)) {
    FleetPars_subset <- FleetPars[c("L5_y", "LFS_y", "Vmaxlen_y")]
    FleetPars_subset <- lapply(FleetPars_subset, function(x) x[, RCMcontrol@nyears])
    F_test_sel <- vapply(FleetPars_subset, check_vector_or_array, logical(1))
  } else F_test_sel <- NULL
  
  if (all(RCMcontrol@condition == "effort") && !is.null(dots$OMeff) && dots$OMeff) {
    F_test_Find <- check_vector_or_array(FleetPars$Find) %>% structure(names = "Find")
  } else F_test_Find <- NULL
  
  F_test <- c(F_test_sel, F_test_Find)
  
  test_all <- c(S_test, F_test)
  return(all(test_all))
}


RCM_dynamic_SSB0 <- function(obj, par = obj$env$last.par.best) {
  
  if (any(obj$env$data$condition == 1L)) { # all will be catch2
    
    new_data <- obj$env$data
    new_data$C_hist[] <- 1e-8
    
    obj2 <- MakeADFun(
      data = new_data, parameters = clean_tmb_parameters(obj), 
      map = obj$env$map, random = obj$env$random,
      DLL = "SAMtool", silent = TRUE
    )
    
  } else {
    obj2 <- obj
  }
  
  par[names(par) == "log_F_dev" | names(par) == "log_F_equilibrium"] <- log(1e-8)
  par[names(par) == "log_q_effort"] <- log(1e-8)
  
  out <- obj2$report(par)$E
  return(out)
}

# Calculate annual values of:
# F-at-age, dynamic and static SPR, dynamic SSB0, compensation ratio,
# steepness, unfished reference points (remove from output unfished numbers per recruit),
# selectivity at length
.RCMPosthocUpdate <- function(report, obj, par = obj$env$last.par.best, dynamic_SSB0 = TRUE) {
  data <- obj$env$data
  if (data$use_prior[3]) {
    report$M <- M <- matrix(report$Mest, data$n_y, data$max_age - data$min_age + 1)
  } else {
    report$M <- M <- data$M_data
  }
  report$F_at_age <- report$Z - M
  report$NPR_unfished <- do.call(rbind, report$NPR_unfished)
  report$SPR_eq <- .CalculateRCMSPR(
    F_at_age = report$F_at_age, M = M, fec = data$fec, 
    plusgroup = data$plusgroup, spawn_time_frac = data$spawn_time_frac
  )
  report$SPR_dyn <- .CalculateRCMSPR(
    F_at_age = report$F_at_age, M = M, fec = data$fec,
    N_at_age = report$N, R = report$R, R_early = report$R_early, equilibrium = FALSE,
    plusgroup = data$plusgroup, spawn_time_frac = data$spawn_time_frac
  )
  
  report$ageM <- data$ageM
  if (data$SR_type == "BH") {
    report$E0 <- pmax((report$Arec * report$EPR0 - 1)/report$Brec, 0)
    report$h_annual <- local({
      h <- report$Arec * report$EPR0/(4 + report$Arec * report$EPR0)
      ifelse(h < 0.2, NA_real_, h)
    })
    
    report$CR <- report$Arec * report$EPR0 # Annual compensation ratio recalculated from annual EPR0
  } else if (data$SR_type == "Ricker") {
    report$E0 <- pmax(log(report$Arec * report$EPR0)/report$Brec, 0)
    report$h_annual <- local({
      h <- 0.2 * (report$Arec * report$EPR0)^0.8
      ifelse(h < 0.2, NA_real_, h)
    })
    
    report$CR <- report$Arec * report$EPR0 # Annual compensation ratio recalculated from annual EPR0
  } else if (data$SR_type == "Mesnil-Rochet") {
    
    MR_K <- sqrt(report$MRhinge^2 + 0.25 * report$MRgamma^2)
    MR_beta <- report$MRRmax/(report$MRhinge + MR_K)
    
    report$E0 <- local({
      num <- 2 * MR_K / report$EPR0 / MR_beta - 2 * (report$MRhinge + MR_K)
      den <- 1/report$EPR0/report$EPR0/MR_beta/MR_beta - 2/report$EPR0/MR_beta
      
      ifelse(1/report$EPR0 > 2 * MR_beta, 0, num/den)
    })
    
    report$CR <- 2 * MR_beta * report$EPR0 # Annual compensation ratio recalculated from annual EPR0
  }
  report$R0_annual <- report$E0/report$EPR0
  
  report$N0 <- apply(report$NPR_unfished * report$R0_annual, 1, sum)
  report$B0 <- apply(report$NPR_unfished * report$R0_annual * data$wt[1:data$n_y, ], 1, sum)

  lmid <- obj$env$data$lbinmid
  nlbin <- length(lmid)
  
  spawn_time_frac <- data$spawn_time_frac
  if (spawn_time_frac > 0) {
    report$E[length(report$E)] <- report$R[length(report$R)] <- report$B[length(report$B)] <- NA
  }
  if (dynamic_SSB0) {
    report$dynamic_SSB0 <- RCM_dynamic_SSB0(obj, par)
    if (spawn_time_frac > 0) report$dynamic_SSB0[length(report$dynamic_SSB0)] <- NA
  }
  
  if (data$comp_like == "mvlogistic") {
    
    CAAmv <- calc_mvlogistic_loglike(obs = data$CAA_hist, pred = report$CAApred, 
                                     LWT = data$LWT_fleet[, 3], nllv = report$nll_fleet[1, , 3])
    CALmv <- calc_mvlogistic_loglike(obs = data$CAL_hist, pred = report$CALpred, 
                                     LWT = data$LWT_fleet[, 4], nllv = report$nll_fleet[1, , 4])
    
    IAAmv <- calc_mvlogistic_loglike(obs = data$IAA_hist, pred = report$IAApred, 
                                     LWT = data$LWT_index[, 2], nllv = report$nll_index[1, , 2])
    
    if (is.null(report$IALpred)) {
      IALmv <- list(tau = rep(NaN, data$nsurvey), nll = matrix(0, data$n_y, data$nsurvey))
    } else {
      IALmv <- calc_mvlogistic_loglike(obs = data$IAL_hist, pred = report$IALpred, 
                                       LWT = data$LWT_index[, 3], nllv = report$nll_index[1, , 3])
    }
    
    report$nll_fleet[, 1:data$nfleet, 3] <- CAAmv$nll
    report$nll_fleet[, 1:data$nfleet, 4] <- CALmv$nll
    
    report$nll_index[, 1:data$nsurvey, 2] <- IAAmv$nll
    report$nll_index[, 1:data$nsurvey, 3] <- IALmv$nll
    
    report$log_compf <- log(cbind(CAAmv$tau, CALmv$tau))
    report$log_compi <- log(cbind(IAAmv$tau, IALmv$tau))
  }
  return(report)
}

.CalculateRCMSPR <- function(F_at_age, M, fec, N_at_age, R, R_early, equilibrium = TRUE, plusgroup = TRUE, spawn_time_frac = 0) {
  n_y <- nrow(F_at_age)
  n_age <- ncol(F_at_age)
  Z <- F_at_age + M
  
  if (equilibrium) {
    SSPR_F <- vapply(1:n_y, function(y) {
      NPR <- calc_NPR(exp(-Z[y, ]), n_age, plusgroup)
      sum(NPR * exp(-spawn_time_frac * Z[y, ]) * fec[y, ])
    }, numeric(1))
    
    SSPR_0 <- vapply(1:n_y, function(y) {
      NPR <- calc_NPR(exp(-M[y, ]), n_age, plusgroup)
      sum(NPR * exp(-spawn_time_frac * M[y, ]) * fec[y, ])
    }, numeric(1))
    
  } else {
    NPR_M <- NPR_F <- matrix(1, n_y, n_age)
    
    RR <- R_early %>% rev() %>% c(R[1])
    NPR_F[1, ] <- N_at_age[1, ]/rev(RR)
    
    NPR_M[1, -1] <- exp(-cumsum(M[1, -n_age]))
    if (plusgroup) NPR_M[1, n_age] <- NPR_M[1, n_age]/(1 - exp(-M[1, n_age]))
    for(y in 2:n_y) {
      for(a in 2:n_age) {
        NPR_M[y, a] <- NPR_M[y-1, a-1] * exp(-M[y-1, a-1])
        NPR_F[y, a] <- NPR_F[y-1, a-1] * exp(-Z[y-1, a-1])
      }
      if (plusgroup) {
        NPR_M[y, n_age] <- NPR_M[y, n_age] + NPR_M[y-1, n_age] * exp(-M[y-1, n_age])
        NPR_F[y, n_age] <- NPR_F[y, n_age] + NPR_F[y-1, n_age] * exp(-Z[y-1, n_age])
      }
    }
    SSPR_F <- rowSums(NPR_F * exp(-spawn_time_frac * Z) * fec[1:n_y, ])
    SSPR_0 <- rowSums(NPR_M * exp(-spawn_time_frac * M) * fec[1:n_y, ])
  }
  SPR <- SSPR_F/SSPR_0
  return(SPR)
}


dmvlogistic <- function(x, p, sd, xmin = 1e-8, log = FALSE) {
  resid <- log(x[x > xmin]) - log(p[x > xmin])
  if (!length(resid)) cli::cli_abort("Density function can not be calculated from x")
  accum <- log(sum(x[x <= xmin])) - log(sum(p[x <= xmin]))
  
  eta <- c(resid, accum) - mean(c(resid, accum))
  
  A <- length(eta)
  
  # No normalizing constants!
  log_like <- -(A-1) * log(sd) - 0.5 * sum(eta^2)/sd/sd
  if (log) {
    log_like
  } else {
    exp(log_like)
  }
}


calc_mvlogistic_loglike <- function(obs, pred, nllv, LWT, obsmin = 1e-8) {
  nf <- dim(obs)[3]
  n_y <- dim(obs)[1]
  
  vars <- lapply(1:nf, function(ff) {
    sum_count <- sapply(1:n_y, function(y) {
      if (sum(obs[y, , ff]) > 0 && LWT[ff] > 0) {
        A <- sum(obs[y, , ff] > obsmin)
        if (any(obs[y, , ff] <= obsmin)) A <- A + 1
        return(A-1)
      } else {
        return(0)
      }
    }) %>% sum()
    
    #tau2 <- exp((-nllv[ff] + 0.5 * sum_count)/(-0.5 * sum_count))
    tau2 <- exp(nllv[ff]/(0.5 * sum_count) - 1)
    tau <- sqrt(tau2)
    
    log_like <- sapply(1:n_y, function(y) {
      if (sum(obs[y, , ff]) > 0 && LWT[ff] > 0) {
        log_like <- dmvlogistic(x = obs[y, , ff], p = pred[y, , ff]/sum(pred[y, , ff]), 
                                sd = tau, xmin = obsmin, log = TRUE)
      } else {
        log_like <- 0
      }
      return(log_like)
    })
    
    list(tau = tau, log_like = log_like)
  })
  
  list(tau = sapply(vars, getElement, "tau"),
       nll = -1 * sapply(vars, getElement, "log_like"))
}

