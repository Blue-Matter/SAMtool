
#' @importFrom rlang caller_env .data .env
vec_slot_fn <- function(x, Data, err = FALSE) {
  res <- slot(Data, x)
  if (length(res) && !all(is.na(res))) {
    return(res[1, ])
  } else {
    if (err) cli::cli_abort("Nothing found in Data@{x}", call = rlang::caller_env())
    return(NULL)
  }
}

matrix_slot_fn <- function(x, Data) {
  res <- slot(Data, x)
  if (length(res) && !all(is.na(res))) return(res[1, , ]) else return(NULL)
}

pull_Ind <- function(Data, maxage) {
  Ind_name <- c("Ind", "SpInd", "VInd")
  s_sel_Ind <- c("B", "SSB", 1)
  s_sel_AddIndType <- 1:3
  lapply_fn <- function(x) {
    Index <- vec_slot_fn(x = x, Data = Data)
    if (!is.null(Index)) {
      ICV <- vec_slot_fn(paste0("CV_", x), Data)
      if (is.null(ICV)) {
        I_sd <- rep(NA_real_, length(Index))
      } else {
        if (sum(!is.na(ICV)) == 1) I_sd <- rep(ICV[1], length(Index))
        I_sd <- sdconv(1, ICV)
      }
      s_sel <- s_sel_Ind[match(x, Ind_name)]
      slotname <- x
    } else {
      I_sd <- s_sel <- slotname <- NULL
    }
    return(list(Index = Index, I_sd = I_sd, s_sel = s_sel, slotname = slotname))
  }

  get_Ind <- lapply(Ind_name, lapply_fn)
  out <- list(Index = do.call(cbind, lapply(get_Ind, getElement, "Index")),
              I_sd = do.call(cbind, lapply(get_Ind, getElement, "I_sd")),
              s_sel = do.call(c, lapply(get_Ind, getElement, "s_sel")),
              slotname = do.call(c, lapply(get_Ind, getElement, "slotname")))
  if (!is.null(out$Index)) {
    out$V <- matrix(NA_real_, maxage + 1, ncol(out$Index))
    out$I_units <- rep(1, ncol(out$Index))
  } else {
    out$V <- out$I_units <- NULL
  }
  return(out)
}

pull_AddInd <- function(Data, maxage) {
  Ind_name <- c("Ind", "SpInd", "VInd")
  s_sel_Ind <- c("B", "SSB", 1)
  s_sel_AddIndType <- 1:3
  if (!all(is.na(Data@AddInd))) {
    nindex <- dim(Data@AddInd)[2]
    nyears <- dim(Data@AddInd)[3]
    Index <- Data@AddInd[1, , ] %>% matrix(nyears, nindex, byrow = TRUE)
    if (!all(is.na(Data@CV_AddInd[1, , ]))) {
      I_sd <- sdconv(1, Data@CV_AddInd[1, , ]) %>% matrix(nyears, nindex, byrow = TRUE)
    } else {
      I_sd <- array(NA_real_, dim(Index))
    }

    V <- matrix(NA_real_, maxage + 1, nindex)
    s_sel <- rep(NA_character_, nindex)
    for(i in 1:nindex) {
      if (!all(is.na(Data@AddIndV[1, i, ]))) {
        V[, i] <- Data@AddIndV[1, i, ]
        s_sel[i] <- "free"
      } else if (!is.na(Data@AddIndType[i])) {
        sel_arg <- match(Data@AddIndType[i], s_sel_AddIndType)
        if (is.na(sel_arg)) {
          .MsgAlert("Data@AddIndType[{i}] is undefined, by default, assuming this is a vulnerable biomass index.", type = "warning")
          s_sel[i] <- 1
        } else {
          s_sel[i] <- s_sel_Ind[sel_arg]
        }
      } else {
        s_sel[i] <- 1
        .MsgAlert("Data@AddIndType[{i}] is undefined, by default, assuming this is a vulnerable biomass index.", type = "warning")
      }
    }
    if (all(!is.na(Data@AddIunits)) && length(Data@AddIunits) == nindex) {
      I_units <- Data@AddIunits
    } else {
      I_units <- rep(1, nindex)
    }
    return(list(Index = Index, I_sd = I_sd, s_sel = s_sel, slotname = rep("AddInd", ncol(Index)), V = V,
                I_units = I_units))
  } else {
    return(list(Index = NULL, I_sd = NULL, s_sel = NULL, slotname = NULL, V = NULL, I_units = NULL))
  }
}


pull_Index <- function(Data, maxage) {
  Ind <- pull_Ind(Data, maxage)
  AddInd <- pull_AddInd(Data, maxage)

  if (all(is.na(Ind$I_sd)) && all(is.na(AddInd$I_sd))) {
    I_sd <- NULL
  } else {
    I_sd <- cbind(Ind$I_sd, AddInd$I_sd)
  }
  return(list(Index = cbind(Ind$Index, AddInd$Index), I_sd = I_sd, s_selectivity = c(Ind$s_sel, AddInd$s_sel),
              slotname = c(Ind$slotname, AddInd$slotname), V = cbind(Ind$V, AddInd$V),
              I_units = c(Ind$I_units, AddInd$I_units)))
}



int_s_sel <- function(s_selectivity, nfleet, silent = FALSE) {
  if (is.null(s_selectivity)) return(-4)
  
  if (!silent) {
    if (any(s_selectivity == "logistic")) .MsgAlert("Converting \"logistic\" index selectivity to \"logistic_length\"", type = "info")
    if (any(s_selectivity == "dome")) .MsgAlert("Converting \"dome\" index selectivity to \"dome_length\"", type = "info")
  }
  s_selectivity[s_selectivity == "logistic"] <- "logistic_length"
  s_selectivity[s_selectivity == "dome"] <- "dome_length"

  s_sel <- suppressWarnings(as.numeric(s_selectivity)) # Numbers match fleets, otherwise see next lines
  s_sel[s_selectivity == "B"] <- -4
  s_sel[s_selectivity == "SSB"] <- -3
  s_sel[s_selectivity == "free"] <- -2
  s_sel[s_selectivity == "logistic_length"] <- -1
  s_sel[s_selectivity == "dome_length"] <- 0
  s_sel[s_selectivity == "logistic_age"] <- -6
  s_sel[s_selectivity == "dome_age"] <- -5

  if (any(s_sel > nfleet, na.rm = TRUE)) {
    cli::cli_abort("There are undefined fishing fleets in s_selectivity (for indices). There are only {nfleet} fleets.")
  }

  if (any(is.na(s_sel))) {
    cli::cli_abort("Character entries for s_selectivity (for indices) must be either: \"B\", \"SSB\", \"logistic_length\", \"logistic_age\", \"dome_length\", \"dome_age\", or \"free\"")
  }
  
  if (!silent) {
    nsurvey <- length(s_selectivity)
    .MsgAlert("Index selectivity setup:", type = "info")
    for(sur in 1:nsurvey) {
      if (s_sel[sur] > 0) {
        sout <- paste("fishery fleet", s_sel[sur])
      } else {
        sout <- switch(s_sel[sur] %>% as.character(),
                       "-6" = "logistic function (age)",
                       "-5" = "dome function (age)",
                       "-4" = "total biomass",
                       "-3" = "spawning biomass",
                       "-2" = "individual parameters at age (free)",
                       "-1" = "logistic function (length)",
                       "0" = "dome function (length)")
      }
      .MsgAlert("Index {sur}: {sout}", type = "info")
    }
  }
  
  return(s_sel)
}

int_sel <- function(selectivity, RCMdata, silent = FALSE) {
  
  
  selectivity <- match.arg(
    selectivity,
    choices = c("logistic_length", "logistic_age", "dome_length", "dome_age", "free"),
    several.ok = TRUE
  )
  
  sel <- suppressWarnings(as.numeric(selectivity))
  sel[selectivity == "free"] <- -2
  sel[selectivity == "logistic_length"] <- -1
  sel[selectivity == "dome_length"] <- 0
  sel[selectivity == "logistic_age"] <- -6
  sel[selectivity == "dome_age"] <- -5
  
  if (any(is.na(sel))) {
    cli::cli_abort("Character entries for selectivity (for fleets) must be either: \"logistic_length\", \"logistic_age\", \"dome_length\", \"dome_age\" or \"free\"")
  }
  
  if (!silent && !missing(RCMdata)) {
    .MsgAlert("Fishery selectivity setup:", type = "info")
    Yr <- RCMdata@Misc$CurrentYr - RCMdata@Misc$nyears:1 + 1
    no_blocks <- apply(RCMdata@sel_block, 2, function(x) length(unique(x)) == 1) %>% all()
    for (bb in seq_along(sel)) {
      fout <- switch(sel[bb] %>% as.character(),
                     "-6" = "logistic function (age)",
                     "-5" = "dome function (age)",
                     "-2" = "individual parameters at age (free)",
                     "-1" = "logistic function (length)",
                     "0" = "dome function (length)")
      if (no_blocks) {
        .MsgAlert("Fleet {bb}: {fout}", type = "info")
      } else {
        fleet <- lapply(1:ncol(RCMdata@sel_block), function(ff) {
          y <- Yr[RCMdata@sel_block[, ff] == bb]
          if (length(y)) {
            if (all(diff(y) == 1)) {
              paste0(ff, " (", range(y) %>% paste(collapse = "-"), ")")
            } else {
              paste0(ff, " (", range(y) %>% paste(collapse = "-"), ", with gaps)")
            }
          } else {
            NULL
          }
        })
        .MsgAlert("Block {bb} ({fout}) assigned to fishery: {do.call(c, fleet)}", type = "info")
      }
    }
  }
  
  return(sel)
}


.CheckLWT <- function(LWT, nfleet, nsurvey) {

  if (is.null(LWT$Chist)) {
    LWT$Chist <- rep(1, nfleet)
  } else if (length(LWT$Chist) == 1 && nfleet > 1) {
    LWT$Chist <- rep(LWT$Chist, nfleet)
  }
  if (length(LWT$Chist) != nfleet) cli::cli_abort("LWT$Chist should be a vector of length {nfleet}.")

  if (is.null(LWT$Index)) {
    LWT$Index <- rep(1, max(1, nsurvey))
  } else if (length(LWT$Index) == 1 && nsurvey > 1) {
    LWT$Index <- rep(LWT$Index, nsurvey)
  }
  if (length(LWT$Index) != max(1, nsurvey)) cli::cli_abort("LWT$Index should be a vector of length {nsurvey}.")

  if (is.null(LWT$CAA)) {
    LWT$CAA <- rep(1, nfleet)
  } else if (length(LWT$CAA) == 1 && nfleet > 1) {
    LWT$CAA <- rep(LWT$CAA, nfleet)
  }
  if (length(LWT$CAA) != nfleet) cli::cli_abort("LWT$CAA should be a vector of length {nfleet}.")

  if (is.null(LWT$CAL)) {
    LWT$CAL <- rep(1, nfleet)
  } else if (length(LWT$CAL) == 1 && nfleet > 1) {
    LWT$CAL <- rep(LWT$CAL, nfleet)
  }
  if (length(LWT$CAL) != nfleet) cli::cli_abort("LWT$CAL should be a vector of length {nfleet}.")

  if (is.null(LWT$MS)) {
    LWT$MS <- rep(1, nfleet)
  } else if (length(LWT$MS) == 1 && nfleet > 1) {
    LWT$MS <- rep(LWT$MS, nfleet)
  }
  if (length(LWT$MS) != nfleet) cli::cli_abort("LWT$MS should be a vector of length {nfleet}.")

  if (is.null(LWT$C_eq)) {
    LWT$C_eq <- rep(1, max(1, nfleet))
  } else if (length(LWT$C_eq) == 1 && nfleet > 1) {
    LWT$C_eq <- rep(LWT$C_eq, nfleet)
  }
  if (length(LWT$C_eq) != nfleet) cli::cli_abort("LWT$C_eq should be a vector of length {nfleet}.")

  if (is.null(LWT$IAA)) {
    LWT$IAA <- rep(1, max(1, nsurvey))
  } else if (length(LWT$IAA) == 1 && nsurvey > 1) {
    LWT$IAA <- rep(LWT$IAA, nsurvey)
  }
  if (length(LWT$IAA) != max(1, nsurvey)) cli::cli_abort("LWT$IAA should be a vector of length {nsurvey}.")

  if (is.null(LWT$IAL)) {
    LWT$IAL <- rep(1, max(1, nsurvey))
  } else if (length(LWT$IAL) == 1 && nsurvey > 1) {
    LWT$IAL <- rep(LWT$IAL, nsurvey)
  }
  if (length(LWT$IAL) != max(1, nsurvey)) cli::cli_abort("LWT$IAL should be a vector of length {nsurvey}.")

  return(LWT)
}



#' @rdname CheckRCMdata
#' @param OM An legacy [MSEtool::OM-class] object
#' @export
check_RCMdata <- function(RCMdata, OM, condition = "catch", silent = FALSE) {
  .Defunct("CheckRCMdata()")
  invisible()
}

#' Check RCM inputs
#'
#' Checks the dimensions and values of inputs prior to fitting in [FitRCM].
#' - `CheckRCMcontrol` checks whether model structure arguments in [RCMcontrol-class] are valid.
#' - `CheckRCMdata` checks an [RCMdata-class] object against model dimensions specified in [RCMcontrol-class].
#' The previous function `check_RCMdata()` is defunct.
#' - `CheckRCMbio` checks dimensions of biological parameters.
#' 
#' @param RCMdata An [RCMdata-class] object.
#' @param nyears Integer, the number of years in the model.
#' @param nage Integer, the number of age classes.
#' @param nfleet Integer, the number of fishing fleets.
#' @param condition Character vector, length `nfleet`. What the model is conditioned on for each fleet: `"catch"`, `"catch2"`, or `"effort"`.
#' See slot `condition` in [RCMcontrol-class].
#' @param nsurvey Integer, the number of indices of abundance.
#' @param nlbin Integer, the number of length bins for the length compositions.
#' @param silent Logical, whether to hide console messages.
#' @return An updated [RCMdata-class] object
#'
#' @seealso [RCMdata-class] [FitRCM] [RCM]
#' @returns - `CheckRCMdata` returns an updated [RCMdata-class] object
#' @author Q. Huynh
#' @export
CheckRCMdata <- function(RCMdata, nyears, nage, nfleet = 1, condition = rep("catch", nfleet),
                         nsurvey = 0, nlbin = 0, silent = FALSE) {
  condition <- match.arg(condition, choices = c("catch", "catch2", "effort"), several.ok = TRUE)
  .MsgAlert("Checking data...", type = "info", silent = silent)
  
  # Primarily dimension checking of catch and effort
  if (any(grepl("catch", condition))) {
    if (!length(RCMdata@Chist)) cli::cli_abort("RCM is conditioning on catch but there are no catch data.")
    
    # Convert single fleet inputs to multiple fleet, e.g. vectors to matrices
    if (!is.matrix(RCMdata@Chist)) RCMdata@Chist <- matrix(RCMdata@Chist, ncol = 1)
    
    if (nrow(RCMdata@Chist) != nyears) {
      cli::cli_abort("nrow(RCMdata@Chist) is not equal to nyears {.val {nyears}}.")
    }
    
    if (ncol(RCMdata@Chist) != nfleet) {
      cli::cli_abort("ncol(RCMdata@Chist) is not equal to nfleet {.val {nfleet}}.")
    }
    
    if (all(grepl("catch", condition))) RCMdata@Ehist <- matrix(0, nyears, nfleet)
    
    #noIndex <- !length(RCMdata@Index)
    #noFleetComp <- !length(RCMdata@CAA) && !length(RCMdata@CAL) && !length(RCMdata@MS)
    #noEffort <- !length(RCMdata@Ehist)
    #if (noIndex && noFleetComp && noEffort) {
    #  .MsgAlert("No data other than catch are provided. Model will switch to conditioning on equilibrium effort.", type = "warning")
    #  RCMbio@condition <- condition <- rep("effort", nfleet)
    #  RCMdata@Ehist <- matrix(1, nyears, nfleet)
    #  RCMdata@E_eq <- rep(1, nfleet)
    #} else {
    #  RCMbio@condition <- condition
    #}
  }
  
  if (any(condition == "effort")) {
    if (!length(RCMdata@Ehist)) cli::cli_abort("RCM is conditioning on effort but there are no effort data.")
    
    # Convert single fleet inputs to multiple fleet, e.g. matrices to arrays
    if (!is.matrix(RCMdata@Ehist)) RCMdata@Ehist <- matrix(RCMdata@Ehist, ncol = 1)
    
    if (nrow(RCMdata@Ehist) != nyears) cli::cli_abort("nrow(RCMdata@Ehist) is not equal to nyears {.val {nyears}}.")
    if (ncol(RCMdata@Ehist) != nfleet) cli::cli_abort("ncol(RCMdata@Ehist) is not equal to nfleet {.val {nfleet}}.")
    
    #if (length(condition) == 1) {
    #  RCMdata@Misc$condition <- condition <- rep(condition, nfleet)
    #} else if (nfleet > 1 && length(condition) != nfleet) {
    #  cli::cli_abort("Length of condition vector should be equal to {nfleet}")
    #}
    
    # Can condition on effort and fit to catch (provides scaling)
    if (!length(RCMdata@Chist) && all(condition == "effort")) {
      RCMdata@Chist <- matrix(0, nyears, nfleet)
    }
    if (!is.matrix(RCMdata@Chist)) {
      RCMdata@Chist <- matrix(RCMdata@Chist, nrow = nyears, ncol = nfleet)
    }
    #RCMbio@condition <- condition
  }
  
  # Another round of checks for dimension
  #stopifnot(length(RCMbio@condition) == nfleet)
  if (nyears != nrow(RCMdata@Chist)) cli::cli_abort("There should be {nyears} rows in RCMdata@Chist")
  if (nyears != nrow(RCMdata@Ehist)) cli::cli_abort("There should be {nyears} rows in RCMdata@Ehist")
  if (nfleet != ncol(RCMdata@Chist)) cli::cli_abort("There should be {nfleet} columns in RCMdata@Chist")
  if (nfleet != ncol(RCMdata@Ehist)) cli::cli_abort("There should be {nfleet} columns in RCMdata@Ehist")
  
  # Checks for positive catch/effort
  if (any(RCMdata@Chist < 0, na.rm = TRUE)) cli::cli_abort("Catch values should be greater than zero.")
  for (f in seq_len(nfleet)) {
    if (condition[f] == "effort") {
      if (any(is.na(RCMdata@Ehist[, f]))) {
        cli::cli_abort("NA found in RCMdata@Ehist (historical effort) for fleet {f}. Try linear interpolation to fill these data?")
      }
      if (any(RCMdata@Ehist[, f] < 0, na.rm = TRUE)) cli::cli_abort("Effort values for fleet {f} should be greater than zero.")
    }
    if (grepl("catch", condition[f])) {
      if (any(is.na(RCMdata@Chist[, f]))) {
        cli::cli_abort("NA found in RCMdata@Chist (historical catch) for fleet {f}. Try linear interpolation to fill these data?")
      }
      if (any(RCMdata@Chist[, f] <= 1e-8)) {
        .MsgAlert("Tiny/zero catches for fleet {f} will be replaced with 1e-8.", type = "warning")
        RCMdata@Chist[RCMdata@Chist[, f] <= 1e-8, f] <- 1e-8
      }
    }
  }
  
  # C_sd
  if (sum(RCMdata@C_sd, na.rm = TRUE)) {
    if (is.vector(RCMdata@C_sd)) {
      if (length(RCMdata@C_sd) != nyears) cli::cli_abort("Length of C_sd vector does not equal nyears ({nyears}).")
      RCMdata@C_sd <- matrix(RCMdata@C_sd, ncol = 1)
    }
    if (is.matrix(RCMdata@C_sd)) {
      if (nrow(RCMdata@C_sd) != nyears) cli::cli_abort("Number of rows of C_sd matrix does not equal nyears ({nyears}).")
      if (ncol(RCMdata@C_sd) != nfleet) cli::cli_abort("Number of columns of C_sd matrix does not equal nfleet ({nfleet}).")
    }
  } else {
    RCMdata@C_sd <- matrix(0.01, nyears, nfleet)
  }
  
  # C_wt
  if (.hasSlot(RCMdata, "C_wt") && length(RCMdata@C_wt)) {
    if (is.matrix(RCMdata@C_wt)) {
      RCMdata@C_wt <- array(RCMdata@C_wt, c(dim(RCMdata@C_wt), nfleet))
    }
    if (is.array(RCMdata@C_wt)) {
      if (!all(dim(RCMdata@C_wt) == c(nyears, nage, nfleet))) {
        cli::cli_abort("C_wt (catch weight at age) needs to be an array of dimension [nyears, nage, nfleet]")
      }
    } else {
      cli::cli_abort("C_wt (catch weight at age) needs to be an array of dimension [nyears, nage, nfleet]")
    }
  }
  
  # Indices
  if (sum(RCMdata@Index, na.rm = TRUE)) {
    if (is.vector(RCMdata@Index)) {
      if (length(RCMdata@Index) != nyears) cli::cli_abort("Length of Index vector does not equal nyears ({nyears}). NAs are acceptable.")
      RCMdata@Index <- matrix(RCMdata@Index, ncol = 1)
    }
    
    if (is.matrix(RCMdata@Index)) {
      if (nrow(RCMdata@Index) != nyears) cli::cli_abort("Number of rows of Index matrix does not equal nyears ({nyears}). NAs are acceptable.")
      if (ncol(RCMdata@Index) != nsurvey) cli::cli_abort("Number of columns of Index matrix does not equal nsurvey ({nsurvey}).")
    } else {
      cli::cli_abort("Index is neither a vector nor a matrix.")
    }
    
    if (sum(RCMdata@I_sd, na.rm = TRUE)) {
      if (is.vector(RCMdata@I_sd)) {
        if (length(RCMdata@I_sd) != nyears) cli::cli_abort("Length of I_sd vector does not equal nyears ({nyears}).")
        RCMdata@I_sd <- matrix(RCMdata@I_sd, ncol = 1)
      }
      
      if (is.matrix(RCMdata@I_sd)) {
        if (nrow(RCMdata@I_sd) != nyears) cli::cli_abort("Number of rows of I_sd matrix does not equal nyears ({nyears}).")
        if (ncol(RCMdata@I_sd) != nsurvey) cli::cli_abort("Number of columns of I_sd matrix does not equal nsurvey ({nsurvey}).")
      }
      
      SD_NA <- !is.na(RCMdata@Index) & is.na(RCMdata@I_sd)
      if (any(SD_NA)) {
        cli::cli_abort("There are NA's in data@I_sd for index values in data@Index.")
      }
    } else {
      cli::cli_abort("No standard errors were found for the indices of abundance.")
    }
    
    # I_wt
    if (.hasSlot(RCMdata, "I_wt") && length(RCMdata@I_wt)) {
      if (is.matrix(RCMdata@I_wt)) {
        RCMdata@I_wt <- array(RCMdata@I_wt, c(nyears, nage, nsurvey))
      }
      if (is.array(RCMdata@I_wt)) {
        if (!all(dim(RCMdata@I_wt) == c(nyears, nage, nsurvey))) {
          cli::cli_abort("I_wt (index weight at age) needs to be an array of dimension [nyears, nage, nsurvey]")
        }
      } else {
        cli::cli_abort("I_wt (index weight at age) needs to be an array of dimension [nyears, nage, nsurvey]")
      }
    }
  } else {
    RCMdata@Index <- RCMdata@I_sd <- matrix(NA, ncol = nsurvey, nrow = nyears)
  }
  .MsgAlert("{nsurvey} survey{?s} detected.", type = "info", silent = silent)
  
  # Process age comps
  if (sum(RCMdata@CAA, na.rm = TRUE)) {
    
    if (is.matrix(RCMdata@CAA)) RCMdata@CAA <- array(RCMdata@CAA, c(dim(RCMdata@CAA), 1))
    
    if (dim(RCMdata@CAA)[1] != nyears) cli::cli_abort("Number of CAA rows ({dim(RCMdata@CAA)[1]}) does not equal nyears ({nyears}). NAs are acceptable.")
    if (dim(RCMdata@CAA)[2] != nage) cli::cli_abort("Number of CAA columns ({dim(RCMdata@CAA)[2]}) does not equal nage ({nage}).")
    if (dim(RCMdata@CAA)[3] != nfleet) cli::cli_abort("Number of CAA slices ({dim(RCMdata@CAA)[3]}) does not equal nfleet ({nfleet}).")
    
    .MsgAlert("Fleet age comps (CAA) processed.", type = "info", silent = silent)
    RCMdata@CAA <- apply(RCMdata@CAA, c(1, 3), .RCMdata_find_na_comp) %>% aperm(c(2, 1, 3))
    
    if (!length(RCMdata@CAA_ESS)) {
      RCMdata@CAA_ESS <- apply(RCMdata@CAA, c(1, 3), sum, na.rm = TRUE)
    } else if (is.vector(RCMdata@CAA_ESS)) {
      if (length(RCMdata@CAA_ESS) != nyears) cli::cli_abort("Length of CAA_ESS vector does not equal nyears ({nyears}).")
      RCMdata@CAA_ESS <- matrix(RCMdata@CAA_ESS, ncol = 1)
    } else if (is.matrix(RCMdata@CAA_ESS)) {
      if (nrow(RCMdata@CAA_ESS) != nyears) cli::cli_abort("Number of rows of CAA_ESS matrix does not equal nyears ({nyears}).")
      if (ncol(RCMdata@CAA_ESS) != nfleet) cli::cli_abort("Number of columns of CAA_ESS matrix does not equal nfleet ({nfleet}).")
    } else cli::cli_abort("CAA_ESS is neither a vector nor a matrix.")
    
    # Check if CAA_ESS > 0 if there are no data
    RCMdata@CAA_ESS[apply(RCMdata@CAA, c(1, 3), sum, na.rm = TRUE) == 0] <- 0
  } else {
    RCMdata@CAA <- array(0, c(nyears, nage, nfleet))
    RCMdata@CAA_ESS <- matrix(0, nyears, nfleet)
  }
  
  # Process length comps
  if (sum(RCMdata@CAL, na.rm = TRUE)) {
    if (is.matrix(RCMdata@CAL)) RCMdata@CAL <- array(RCMdata@CAL, c(dim(RCMdata@CAL), 1))
    
    if (dim(RCMdata@CAL)[1] != nyears) cli::cli_abort("Number of CAL rows ({dim(RCMdata@CAL)[1]}) does not equal nyears ({nyears}).")
    if (dim(RCMdata@CAL)[2] != nlbin) cli::cli_abort("Number of CAL columns ({dim(RCMdata@CAL)[2]}) does not equal number of length bins {nlbin}.")
    if (dim(RCMdata@CAL)[3] != nfleet) cli::cli_abort("Number of CAL slices ({dim(RCMdata@CAL)[3]}) does not equal nfleet ({nfleet}).")
    RCMdata@CAL <- apply(RCMdata@CAL, c(1, 3), .RCMdata_find_na_comp) %>% aperm(c(2, 1, 3))
    
    if (!length(RCMdata@CAL_ESS)) {
      RCMdata@CAL_ESS <- apply(RCMdata@CAL, c(1, 3), sum, na.rm = TRUE)
    }
    if (is.vector(RCMdata@CAL_ESS)) {
      if (length(RCMdata@CAL_ESS) != nyears) cli::cli_abort("Length of CAL_ESS vector does not equal nyears ({nyears}).")
      RCMdata@CAL_ESS <- matrix(RCMdata@CAL_ESS, ncol = 1)
    } else if (is.matrix(RCMdata@CAL_ESS)) {
      if (nrow(RCMdata@CAL_ESS) != nyears) cli::cli_abort("Number of rows of CAL_ESS matrix does not equal nyears ({nyears}).")
      if (ncol(RCMdata@CAL_ESS) != nfleet) cli::cli_abort("Number of columns of CAL_ESS matrix does not equal nfleet ({nfleet}).")
    } else cli::cli_abort("CAL_ESS is neither a vector nor a matrix.")
    
    # Check if CAL_ESS > 0 if there are no data
    RCMdata@CAL_ESS[apply(RCMdata@CAL, c(1, 3), sum, na.rm = TRUE) == 0] <- 0
  } else {
    RCMdata@CAL <- array(0, c(nyears, nlbin, nfleet))
    RCMdata@CAL_ESS <- matrix(0, nyears, nfleet)
  }
  
  # Process mean size
  if (sum(RCMdata@MS, na.rm = TRUE)) {
    if (!length(RCMdata@MS_type) || !nzchar(RCMdata@MS_type)) {
      .MsgAlert("Mean size (RCMdata@MS) found, but not type (RCMdata@MS_type). Assuming it's mean length.", type = "warning")
      RCMdata@MS_type <- "length"
    } else {
      RCMdata@MS_type <- match.arg(RCMdata@MS_type, choices = c("length", "weight"))
      .MsgAlert("Mean {RCMdata@MS_type} data found.", type = "info", silent = silent)
    }
    if (is.vector(RCMdata@MS)) {
      if (length(RCMdata@MS) != nyears) cli::cli_abort("Mean size vector (MS) must be length {nyears}.")
      RCMdata@MS <- matrix(RCMdata@MS, ncol = 1)
    }
    if (nrow(RCMdata@MS) != nyears) cli::cli_abort("Number of MS rows ({nrow(RCMdata@MS)}) does not equal nyears ({nyears}).")
    if (ncol(RCMdata@MS) != nfleet) cli::cli_abort("Number of MS columns ({ncol(RCMdata@MS)}) does not equal nfleet ({nfleet}).")
    
    if (!length(RCMdata@MS_cv)) {
      RCMdata@MS_cv <- rep(0.2, nfleet)
      .MsgAlert("Assuming mean {RCMdata@MS_type} CV = 0.2.", type = "warning", silent = silent)
    } else if (length(RCMdata@MS_cv) == 1) {
      RCMdata@MS_cv <- rep(RCMdata@MS_cv, nfleet)
    }
    if (length(RCMdata@MS_cv) != nfleet) cli::cli_abort("Mean size CV vector (MS_cv) must be of length {nfleet}.")
  } else {
    RCMdata@MS <- matrix(NA, nrow = nyears, ncol = nfleet)
    RCMdata@MS_cv <- rep(0.2, nfleet)
    RCMdata@MS_type <- "length"
  }
  
  # Process equilibrium catch/effort - C_eq
  if (!length(RCMdata@C_eq)) RCMdata@C_eq <- rep(0, nfleet)
  if (any(grepl("catch", condition))) {
    if (length(RCMdata@C_eq) == 1) RCMdata@C_eq <- rep(RCMdata@C_eq, nfleet)
    if (length(RCMdata@C_eq) != nfleet) cli::cli_abort("C_eq needs to be of length nfleet ({nfleet}).")
  }
  
  if (!length(RCMdata@C_eq_sd)) {
    RCMdata@C_eq_sd <- rep(0.01, nfleet)
  } else if (length(RCMdata@C_eq_sd) == 1) {
    RCMdata@C_eq_sd <- rep(RCMdata@C_eq_sd, nfleet)
  }
  if (length(RCMdata@C_eq_sd) != nfleet) cli::cli_abort("C_eq_sd needs to be of length nfleet ({nfleet}).")
  
  if (any(grepl("catch", condition)) && any(RCMdata@C_eq > 0)) {
    .MsgAlert("Equilibrium catch was detected. The corresponding equilibrium F will be estimated for fleets: {grep(\"catch\", condition)}", 
              type = "info", silent = silent)
  }
  
  if (!length(RCMdata@E_eq)) RCMdata@E_eq <- rep(0, nfleet)
  if (any(condition == "effort")) {
    if (length(RCMdata@E_eq) == 1) RCMdata@E_eq <- rep(RCMdata@E_eq, nfleet)
    if (length(RCMdata@E_eq) != nfleet) cli::cli_abort("E_eq needs to be of length nfleet ({nfleet}).")
    if (any(RCMdata@E_eq > 0)) {
      .MsgAlert("Equilibrium effort was detected. The corresponding equilibrium F will be estimated for fleets: {grep(\"effort\", condition)}", 
                type = "info", silent = silent)
    }
  }
  
  # Process survey age comps
  if (sum(RCMdata@IAA, na.rm = TRUE)) {
    if (is.matrix(RCMdata@IAA)) RCMdata@IAA <- array(RCMdata@IAA, c(dim(RCMdata@IAA), 1))
    if (dim(RCMdata@IAA)[1] != nyears) cli::cli_abort("Number of IAA rows ({dim(RCMdata@IAA)[1]}) does not equal nyears ({nyears}).")
    if (dim(RCMdata@IAA)[2] != nage) cli::cli_abort("Number of IAA columns ({dim(RCMdata@IAA)[2]}) does not equal nage ({nage}).")
    if (dim(RCMdata@IAA)[3] != nsurvey) cli::cli_abort("Number of CAA slices ({dim(RCMdata@IAA)[3]}) does not equal nsurvey ({nsurvey}).")
    .MsgAlert("Index age comps (IAA) processed.", type = "info", silent = silent)
    RCMdata@IAA <- apply(RCMdata@IAA, c(1, 3), .RCMdata_find_na_comp) %>% aperm(c(2, 1, 3))
    
    if (!length(RCMdata@IAA_ESS)) {
      RCMdata@IAA_ESS <- apply(RCMdata@IAA, c(1, 3), sum, na.rm = TRUE)
    }
    if (is.vector(RCMdata@IAA_ESS)) {
      if (length(RCMdata@IAA_ESS) != nyears) cli::cli_abort("Length of IAA_ESS vector does not equal nyears ({nyears}).")
      RCMdata@IAA_ESS <- matrix(RCMdata@IAA_ESS, ncol = 1)
    } else if (is.matrix(RCMdata@IAA_ESS)) {
      if (nrow(RCMdata@IAA_ESS) != nyears) cli::cli_abort("Number of rows of IAA_ESS matrix does not equal nyears ({nyears}).")
      if (ncol(RCMdata@IAA_ESS) != nsurvey) cli::cli_abort("Number of columns of IAA_ESS matrix does not equal nsurvey ({nsurvey}).")
    } else cli::cli_abort("IAA_ESS is neither a vector nor a matrix.")
    
    # Check if IAA_ESS > 0 if there are no data
    RCMdata@IAA_ESS[apply(RCMdata@IAA, c(1, 3), sum, na.rm = TRUE) == 0] <- 0
  } else {
    RCMdata@IAA <- array(0, c(nyears, nage, nsurvey))
    RCMdata@IAA_ESS <- matrix(0, nyears, nsurvey)
  }
  
  # Process survey length comps
  if (sum(RCMdata@IAL, na.rm = TRUE)) {
    if (is.matrix(RCMdata@IAL)) RCMdata@IAL <- array(RCMdata@IAL, c(dim(RCMdata@IAL), 1))
    if (dim(RCMdata@IAL)[1] != nyears) cli::cli_abort("Number of IAL rows ({dim(RCMdata@IAL)[1]}) does not equal nyears ({nyears}).")
    if (dim(RCMdata@IAL)[2] != nlbin) cli::cli_abort("Number of IAL columns ({dim(RCMdata@IAL)[2]}) does not equal number of length bins ({nlbin}).")
    if (dim(RCMdata@IAL)[3] != nsurvey) cli::cli_abort("Number of IAL slices ({dim(RCMdata@IAL)[3]}) does not equal nsurvey ({nsurvey}).")
    RCMdata@IAL <- apply(RCMdata@IAL, c(1, 3), .RCMdata_find_na_comp) %>% aperm(c(2, 1, 3))
    
    if (!length(RCMdata@IAL_ESS)) {
      RCMdata@IAL_ESS <- apply(RCMdata@IAL, c(1, 3), sum, na.rm = TRUE)
    }
    if (is.vector(RCMdata@IAL_ESS)) {
      if (length(RCMdata@IAL_ESS) != nyears) cli::cli_abort("Length of IAL_ESS vector does not equal nyears ({nyears}).")
      RCMdata@IAL_ESS <- matrix(RCMdata@IAL_ESS, ncol = 1)
    } else if (is.matrix(RCMdata@IAL_ESS)) {
      if (nrow(RCMdata@IAL_ESS) != nyears) cli::cli_abort("Number of rows of IAL_ESS matrix does not equal nyears ({nyears}).")
      if (ncol(RCMdata@IAL_ESS) != nsurvey) cli::cli_abort("Number of columns of IAL_ESS matrix does not equal nsurvey ({nsurvey}).")
    } else cli::cli_abort("IAL_ESS is neither a vector nor a matrix.")
    
    # Check if IAL_ESS > 0 if there are no data
    RCMdata@IAL_ESS[apply(RCMdata@IAL, c(1, 3), sum, na.rm = TRUE) == 0] <- 0
  } else {
    RCMdata@IAL <- array(0, c(nyears, nlbin, nsurvey))
    RCMdata@IAL_ESS <- array(0, dim(RCMdata@Index))
  }
  
  # Length bin
  #if (!sum(RCMdata@CAL_ESS) && !sum(RCMdata@IAL_ESS)) { # No length/index data
  #  if (!is.null(StockPars)) {
  #    RCMdata@Misc$lbin <- StockPars$CAL_bins
  #    RCMdata@Misc$lbinmid <- StockPars$CAL_binsmid
  #  } else {
  #    RCMdata@Misc$lbin <- c(0, 1)
  #    RCMdata@Misc$lbinmid <- c(0, 0.5)
  #  }
  #  
  #  RCMdata@Misc$nlbin <- length(RCMdata@Misc$lbinmid)
  #  RCMdata@CAL <- array(0, c(RCMdata@Misc$nyears, RCMdata@Misc$nlbin, RCMdata@Misc$nfleet))
  #  RCMdata@IAL <- array(0, c(RCMdata@Misc$nyears, RCMdata@Misc$nlbin, ncol(RCMdata@Index)))
  #} else {
  #  if (sum(RCMdata@CAL_ESS) && !sum(RCMdata@IAL_ESS)) { # CAL only
  #    RCMdata@Misc$nlbin <- dim(RCMdata@CAL)[2]
  #    RCMdata@IAL <- array(0, c(RCMdata@Misc$nyears, RCMdata@Misc$nlbin, ncol(RCMdata@Index)))
  #  } else if (!sum(RCMdata@CAL_ESS) && sum(RCMdata@IAL_ESS)) { # IAL only
  #    RCMdata@Misc$nlbin <- dim(RCMdata@IAL)[2]
  #    RCMdata@CAL <- array(0, c(RCMdata@Misc$nyears, RCMdata@Misc$nlbin, RCMdata@Misc$nfleet))
  #  } else if (dim(RCMdata@CAL)[2] == dim(RCMdata@IAL)[2]) { # Both CAL/IAL. Check nlbin for both
  #    RCMdata@Misc$nlbin <- dim(RCMdata@CAL)[2]
  #  } else {
  #    cli::cli_abort("Number of length bins in CAL is not equal to those in IAL.")
  #  }
  #  
  #  if (!length(RCMdata@length_bin)) { # No length bins
  #    cli::cli_abort("You must specify length_bin for your length composition.")
  #    # Move to RCMbio check!
  #  } else if (length(RCMdata@length_bin) == RCMdata@Misc$nlbin) { # Even length bins
  #    binWidth <- unique(diff(RCMdata@length_bin))
  #    if (length(binWidth) == 1) {
  #      RCMdata@Misc$lbinmid <- RCMdata@length_bin
  #      RCMdata@Misc$lbin <- c(RCMdata@Misc$lbinmid - 0.5 * binWidth, max(RCMdata@Misc$lbinmid) + 0.5 * binWidth)
  #    } else {
  #      cli::cli_abort("Uneven length bins detected. Provide a vector of length n_bin + 1 of the boundaries of all length bins")
  #    }
  #    
  #  } else if (length(RCMdata@length_bin) == RCMdata@Misc$nlbin + 1)  { # Uneven length bins
  #    RCMdata@Misc$lbin <- RCMdata@length_bin 
  #    RCMdata@Misc$lbinmid <- 0.5 * (RCMdata@Misc$lbin[1:RCMdata@Misc$nlbin + 1] - RCMdata@Misc$lbin[1:RCMdata@Misc$nlbin])
  #  } else {
  #    cli::cli_abort("Check vector of length_bin vs. the dimensions of the length compositions.")
  #  }
  #  RCMdata@CAL <- apply(RCMdata@CAL, c(1, 3), .RCMdata_find_na_comp) %>% aperm(c(2, 1, 3))
  #  RCMdata@IAL <- apply(RCMdata@IAL, c(1, 3), .RCMdata_find_na_comp) %>% aperm(c(2, 1, 3))
  #}
  
  # Absolute survey
  if (!length(RCMdata@abs_I)) RCMdata@abs_I <- rep(0L, nsurvey)
  if (length(RCMdata@abs_I) != nsurvey) cli::cli_abort("abs_I should be length {nsurvey}")
  
  # Index units - biomass/abundance
  if (!length(RCMdata@I_units)) RCMdata@I_units <- rep(1L, nsurvey)
  if (length(RCMdata@I_units) != nsurvey) cli::cli_abort("I_units should be length {nsurvey}")
  
  # Index timing
  if (.hasSlot(RCMdata, "I_delta")) {
    if (!length(RCMdata@I_delta)) RCMdata@I_delta <- matrix(0, nyears, nsurvey)
    
    if (is.vector(RCMdata@I_delta)) RCMdata@I_delta <- matrix(RCMdata@I_delta, nyears, nsurvey, byrow = TRUE)
    if (nrow(RCMdata@I_delta) != nyears) cli::cli_abort("I_delta should be a matrix of {nyears} rows.")
    if (ncol(RCMdata@I_delta) != nsurvey) cli::cli_abort("I_delta should be a matrix of {nsurvey} columns.")
    if (any(RCMdata@I_delta > 1)) cli::cli_abort("I_delta should be between 0-1 (or -1 for a continuous survey)")
  }
  
  # Ageing error
  if (!length(RCMdata@age_error)) RCMdata@age_error <- diag(nage)
  if (any(dim(RCMdata@age_error) != nage)) cli::cli_abort("age_error should be a square matrix of {nage} rows and columns")
  
  attr(RCMdata, "checked") <- TRUE
  
  return(RCMdata)
}

#' @rdname CheckRCMdata
#' @param RCMcontrol An [RCMcontrol-class] object
#' @returns - `CheckRCMcontrol` returns an updated [RCMcontrol-class] object
#' @export
CheckRCMcontrol <- function(RCMcontrol, silent = FALSE) {
  
  if (!length(RCMcontrol@nyears)) cli::cli_abort("Need RCMcontrol@nyears")
  .MsgAlert("Model length is {RCMcontrol@nyears} years.", type = "info", silent = silent)
  
  if (!length(RCMcontrol@CurrentYr)) RCMcontrol@CurrentYr <- RCMcontrol@nyears
  if (RCMcontrol@CurrentYr != RCMcontrol@nyears) {
    .MsgAlert("Model years: {RCMcontrol@CurrentYr - RCMcontrol@nyears + 1}-{RCMcontrol@CurrentYr}", type = "info", silent = silent)
  }
  
  if (!length(RCMcontrol@nfleet)) cli::cli_abort("Need RCMcontrol@nfleet")
  .MsgAlert("{RCMcontrol@nfleet} fleet{?s} detected.", type = "info", silent = silent)
  
  if (!length(RCMcontrol@nsurvey)) cli::cli_abort("Need RCMcontrol@nsurvey")
  if (!length(RCMcontrol@minage)) cli::cli_abort("Need RCMcontrol@minage")
  if (!length(RCMcontrol@maxage)) cli::cli_abort("Need RCMcontrol@maxage")
  if (!length(RCMcontrol@nage)) RCMcontrol@nage <- RCMcontrol@maxage - RCMcontrol@minage + 1
  if (!length(RCMcontrol@nlbin)) cli::cli_abort("Need RCMcontrol@nlbin")
  
  if (RCMcontrol@nlbin > 0 && length(RCMcontrol@lbin) != RCMcontrol@nlbin + 1) cli::cli_abort("length(RCMcontrol@lbin) is not equal to {RCMcontrol@nlbin+1}")
  if (length(RCMcontrol@lbinmid) != RCMcontrol@nlbin) cli::cli_abort("length(RCMcontrol@lbinmid) is not equal to {RCMcontrol@nlbin}")
              
  if (!length(RCMcontrol@condition)) RCMcontrol@condition <- rep("catch", RCMcontrol@nfleet)
  if (length(RCMcontrol@condition) == 1) RCMcontrol@condition <- rep(RCMcontrol@condition, RCMcontrol@nfleet)
  if (length(RCMcontrol@condition) != RCMcontrol@nfleet) {
    cli::cli_abort("length(RCMcontrol@condition) is not equal to nfleet ({RCMcontrol@nfleet})")
  }
  RCMcontrol@condition <- match.arg(RCMcontrol@condition, choices = c("catch", "catch2", "effort"), several.ok = TRUE)
  .MsgAlert("RCM is conditioned on: {.val {RCMcontrol@condition}}", type = "info", silent = silent)
  for (f in seq_len(RCMcontrol@nfleet)) .MsgAlert("Fleet {f}: {RCMcontrol@condition[f]}", type = "info", silent = silent)
  
  if (!length(RCMcontrol@sel_block)) {
    RCMcontrol@sel_block <- matrix(seq_len(RCMcontrol@nfleet), RCMcontrol@nyears, RCMcontrol@nfleet, byrow = TRUE)
  }
  if (nrow(RCMcontrol@sel_block) != RCMcontrol@nyears) cli::cli_abort("nrow(RCMcontrol@sel_block) is not equal to {RCMcontrol@nyears}")
  if (ncol(RCMcontrol@sel_block) != RCMcontrol@nfleet) cli::cli_abort("ncol(RCMcontrol@sel_block) is not equal to {RCMcontrol@nfleet}")
  
  nb <- length(unique(as.vector(RCMcontrol@sel_block)))
  if (!all(sort(unique(as.vector(RCMcontrol@sel_block))) == seq_len(nb))) {
    cli::cli_abort("RCMcontrol@sel_block should contain consecutive integers from 1 to {nb}")
  }
  
  # Backwards compatibility: "logistic" and "dome" refer to length-based selectivity
  .ConvertSelName <- function(x) {
    x[x == "logistic"] <- "logistic_length"
    x[x == "dome"] <- "dome_length"
    x
  }
  
  if (!length(RCMcontrol@selectivity)) RCMcontrol@selectivity <- rep("logistic_age", nb)
  RCMcontrol@selectivity <- .ConvertSelName(RCMcontrol@selectivity)
  if (length(RCMcontrol@selectivity) == 1) RCMcontrol@selectivity <- rep(RCMcontrol@selectivity, nb)
  if (length(RCMcontrol@selectivity) != nb) cli::cli_abort("length(RCMcontrol@selectivity) is not equal to {nb}")
  RCMcontrol@selectivity <- match.arg(RCMcontrol@selectivity, choices = RCMSelectivity$Name, several.ok = TRUE)
  
  if (!length(RCMcontrol@s_selectivity)) RCMcontrol@s_selectivity <- rep("B", RCMcontrol@nsurvey)
  RCMcontrol@s_selectivity <- .ConvertSelName(as.character(RCMcontrol@s_selectivity))
  if (length(RCMcontrol@s_selectivity) == 1) RCMcontrol@s_selectivity <- rep(RCMcontrol@s_selectivity, RCMcontrol@nsurvey)
  if (length(RCMcontrol@s_selectivity) != RCMcontrol@nsurvey) {
    cli::cli_abort("length(RCMcontrol@s_selectivity) is not equal to {RCMcontrol@nsurvey}")
  }
  
  # Initial selectivity check
  .AssignRCMSelectivityInteger(RCMcontrol@selectivity, silent = silent)
  .AssignRCMSelectivityInteger(RCMcontrol@s_selectivity, nfleet = RCMcontrol@nfleet, silent = silent)
  if (!silent) {
    .ReportRCMFisherySelectivity(RCMcontrol)
    .ReportRCMSurveySelectivity(RCMcontrol)
  }
  
  # Message for SRR
  if (!length(RCMcontrol@SR_type)) RCMcontrol@SR_type <- 1L
  .MsgAlert("{ .RCMSR_type(RCMcontrol@SR_type)} stock-recruitment relationship used.", 
            type = "info", silent = silent)
  
  if (!length(RCMcontrol@comp_like)) RCMcontrol@comp_like <- "multinomial"
  RCMcontrol@comp_like <- match.arg(
    RCMcontrol@comp_like, 
    choices = c("multinomial", "lognormal", "mvlogistic", "dirmult1", "dirmult2")
  )
  
  RCMcontrol@LWT <- .CheckLWT(RCMcontrol@LWT, RCMcontrol@nfleet, RCMcontrol@nsurvey)
  
  # Dimensions of start and map are checked when the TMB parameter list is made (see .MakeRCMParametersMap)
  if (!length(RCMcontrol@vul_transform)) RCMcontrol@vul_transform <- TRUE
  
  # Initial prior check
  if (!silent && length(RCMcontrol@prior)) {
    .UpdateRCMPrior4TMB(RCMcontrol@prior, RCMcontrol@nsurvey, RCMcontrol@SR_type, silent = silent)
  }
  
  if (!length(RCMcontrol@max_F)) RCMcontrol@max_F <- matrix(3, RCMcontrol@nyears, RCMcontrol@nfleet)
  if (length(RCMcontrol@max_F) == 1) RCMcontrol@max_F <- matrix(RCMcontrol@max_F, RCMcontrol@nyears, RCMcontrol@nfleet)
  
  if (!is.matrix(RCMcontrol@max_F)) cli::cli_abort("RCMcontrol@max_F should be a single number or a matrix")
  if (nrow(RCMcontrol@max_F) != RCMcontrol@nyears) cli::cli_abort("nrow(RCMcontrol@max_F) is not equal to {RCMcontrol@nyears}")
  if (ncol(RCMcontrol@max_F) != RCMcontrol@nfleet) cli::cli_abort("ncol(RCMcontrol@max_F) is not equal to {RCMcontrol@nfleet}")
  
  if (!silent) {
    if (length(unique(RCMcontrol@max_F)) == 1) {
      .MsgAlert("Maximum F in RCM will be {unique(RCMcontrol@max_F)}", type = "info", silent = silent)
    } else {
      .MsgAlert("Maximum F in RCM is {paste(range(RCMcontrol@max_F), collapse = \"-\")}.", type = "info", silent = silent)
    }
  }
  
  if (is.null(RCMcontrol@nlminb_control$iter.max)) RCMcontrol@nlminb_control$iter.max <- 2e5
  if (is.null(RCMcontrol@nlminb_control$eval.max)) RCMcontrol@nlminb_control$eval.max <- 4e5
  
  if (!length(RCMcontrol@scale)) RCMcontrol@scale <- 1
  
  if (!length(RCMcontrol@n_itF)) RCMcontrol@n_itF <- 3L
  
  if (!length(RCMcontrol@pbc_rec_dev)) RCMcontrol@pbc_rec_dev <- rep(1, RCMcontrol@nyears)
  if (!length(RCMcontrol@pbc_early_rec_dev)) RCMcontrol@pbc_early_rec_dev <- rep(1, RCMcontrol@nage -1)
  
  if (!length(RCMcontrol@f_name)) RCMcontrol@f_name <- paste("Fleet", seq_len(RCMcontrol@nfleet))
  if (!length(RCMcontrol@s_name) && RCMcontrol@nsurvey > 0) {
    RCMcontrol@s_name <- paste("Index", seq_len(RCMcontrol@nsurvey))
  }
  
  if (any(RCMcontrol@selectivity == "AMAK")) {
    if (!length(RCMcontrol@AMAK_minage)) RCMcontrol@AMAK_minage <- rep(RCMcontrol@minage + 1, nb)
    if (!length(RCMcontrol@AMAK_maxage)) RCMcontrol@AMAK_maxage <- rep(RCMcontrol@maxage - 1, nb)
    
    if (length(RCMcontrol@AMAK_minage) != nb) cli::cli_abort("{.arg RCMcontrol@AMAK_minage} needs to be length {nb}")
    if (length(RCMcontrol@AMAK_maxage) != nb) cli::cli_abort("{.arg RCMcontrol@AMAK_maxage} needs to be length {nb}")
    
    if (any(RCMcontrol@AMAK_maxage <= RCMcontrol@AMAK_minage)) {
      cli::cli_abort("{.arg AMAK_maxage} must exceed {.arg AMAK_minage}")
    }
    
    if (!length(RCMcontrol@AMAK_curv_pen)) RCMcontrol@AMAK_curv_pen <- rep(1, nb)
    if (!length(RCMcontrol@AMAK_seldec_pen)) RCMcontrol@AMAK_seldec_pen <- rep(1, nb)
    if (!length(RCMcontrol@AMAK_sel_sigma)) RCMcontrol@AMAK_sel_sigma <- rep(0.5, nb)
    
    if (length(RCMcontrol@AMAK_curv_pen) != nb) cli::cli_abort("{.arg RCMcontrol@AMAK_curv_pen} needs to be length {nb}")
    if (length(RCMcontrol@AMAK_seldec_pen) != nb) cli::cli_abort("{.arg RCMcontrol@AMAK_seldec_pen} needs to be length {nb}")
    if (length(RCMcontrol@AMAK_sel_sigma) != nb) cli::cli_abort("{.arg RCMcontrol@AMAK_sel_sigma} needs to be length {nb}")
  }
  
  attr(RCMcontrol, "checked") <- TRUE
  
  return(RCMcontrol)
}

RCMSelectivity <- data.frame(
  Name = c("AMAK", "logistic_age", "dome_age", "B", "SB", "free", "logistic_length", "dome_length"),
  Integer = c(-7, -6, -5, -4, -3, -2, -1, 0),
  Type = c("age", "age", "age", "age", "age", "age", "length", "length"),
  Parametric = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE),
  Predefined = c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE),
  Value = c("Log coefficients (AMAK)", "Logistic function (age)", "Dome function (age)", "Total biomass", "Mature biomass", 
            "Individual parameters at age (free)", "Logistic function (length)", "Dome function (length)")
)

.AssignRCMSelectivityInteger <- function(selectivity, nfleet, silent = TRUE) {
  
  if (any(selectivity == "logistic")) .MsgAlert("Converting \"logistic\" fishery selectivity to \"logistic_length\"", type = "info", silent = silent)
  if (any(selectivity == "dome")) .MsgAlert("Converting \"dome\" fishery selectivity to \"dome_length\"", type = "info", silent = silent)
  if (any(selectivity == "SSB")) .MsgAlert("Converting \"SSB\" selectivity to \"SB\"", type = "info", silent = silent)
  
  selectivity[selectivity == "logistic"] <- "logistic_length"
  selectivity[selectivity == "dome"] <- "dome_length"
  selectivity[selectivity == "SSB"] <- "SB"
  
  int_sel <- RCMSelectivity$Integer[match(selectivity, RCMSelectivity$Name)]
  if (any(is.na(int_sel))) {
    
    if (missing(nfleet)) {
      cli::cli_abort("Could not identify RCM selectivity options.")
    } else {
      sel_fleet <- suppressWarnings(as.integer(selectivity))
      int_sel[!is.na(sel_fleet)] <- sel_fleet[!is.na(sel_fleet)]
      if (any(int_sel > nfleet, na.rm = TRUE)) {
        cli::cli_abort("Survey selectivity mirrors fleet {.val {max(int_sel)}}, but there are only {nfleet} fleet{?s}.")
      }
    }
  }
  return(int_sel)
}

# Only use this after call to .AssignRCMSelectivityInteger()
.ReportRCMFisherySelectivity <- function(RCMcontrol) {
  nyears <- RCMcontrol@nyears
  CurrentYr <- RCMcontrol@CurrentYr
  Yr <- seq(CurrentYr - nyears + 1, CurrentYr)
  sel_int <- .AssignRCMSelectivityInteger(RCMcontrol@selectivity, silent = TRUE)
  
  .MsgAlert("Fishery selectivity setup:", type = "info")
  for (f in seq_len(RCMcontrol@nfleet)) {
    b <- unique(RCMcontrol@sel_block[, f])
    if (length(b) == 1) {
      sel_f <- sel_int[unique(RCMcontrol@sel_block[, f])]
      .MsgAlert("Fleet {f}: {RCMSelectivity$Value[RCMSelectivity$Integer == sel_f]}", type = "info")
    } else {
      for (i in seq_along(b)) {
        y <- range(Yr[b[i] == RCMcontrol@sel_block[, f]]) %>% paste(collapse = "-")
        sel_bf <- RCMcontrol@selectivity[b[i]]
        .MsgAlert("Fleet {f}, block {b[i]}, year {y}: {RCMSelectivity$Value[RCMSelectivity$Integer == sel_bf]}", type = "info")
      }
    }
  }
  invisible()
}

.ReportRCMSurveySelectivity <- function(RCMcontrol) {
  nsurvey <- RCMcontrol@nsurvey
  if (nsurvey > 0) {
    
    sel_int <- .AssignRCMSelectivityInteger(RCMcontrol@s_selectivity, RCMcontrol@nfleet, silent = TRUE)
    .MsgAlert("Index selectivity setup:", type = "info")
    
    for (s in seq_len(nsurvey)) {
      s_sel <- sel_int[s]
      if (s_sel %in% RCMSelectivity$Integer) {
        .MsgAlert("Index {s}: {RCMSelectivity$Value[RCMSelectivity$Integer == s_sel]}", type = "info")
      } else {
        .MsgAlert("Index {s}: mirrors selectivity of fleet {s_sel}", type = "info")
      }
    }
  }
  invisible()
}

.UpdateRCMPrior4TMB <- function(prior = list(), nsurvey, SR_type, silent = TRUE) { # log_R0, log_M, h, q
  
  var_names <- c("R0", "h", "log_M", paste0("q_", seq_len(nsurvey)))
  use_prior <- structure(rep(0L, 3 + nsurvey), names = var_names)
  pr_matrix <- matrix(NA_real_, 3 + nsurvey, 2, dimnames = list(var_names, c("par1", "par2")))
  
  if (!is.null(prior$R0)) {
    if (length(prior$R0) == 2) prior$R0 <- c(1, prior$R0) # Backwards compatibility
    use_prior[1] <- as.integer(prior$R0[1]) # 1 - lognormal, 2 - uniform on log-R0, 3 - uniform on R0
    
    .MsgAlert("{switch(use_prior[1], `1` = \"Lognormal prior for R0 found.\", `2` = \"Uniform prior for log(R0) found.\", `3` = \"Uniform prior for R0 found.\")}",
              type = "info", silent = silent)
    
    if (use_prior[1] == 1) {
      pr_matrix[1, ] <- c(log(prior$R0[2]), prior$R0[3])
    } else {
      pr_matrix[1, ] <- prior$R0[2:3]
      if (prior$R0[3] <= prior$R0[2]) cli::cli_abort("The upper bound of the R0 prior is less than the lower bound.")
    }
  }
  if (!is.null(prior$h)) {
    .MsgAlert("Prior for steepness (h) found.", type = "info", silent = silent)
    use_prior[2] <- 1L
    if (SR_type == 1) { #BH
      a <- MSEtool::alphaconv(1.25 * prior$h[1] - 0.25, 1.25 * prior$h[2])
      b <- MSEtool::betaconv(1.25 * prior$h[1] - 0.25, 1.25 * prior$h[2])
      
      if (a <= 0) cli::cli_abort("The alpha parameter < 0 (beta distribution) for the steepness prior. Try reducing the prior SD.")
      if (b <= 0) cli::cli_abort("The beta parameter < 0 (beta distribution) for the steepness prior. Try reducing the prior SD.")
      pr_matrix[2, ] <- c(a, b)
    } else { # Ricker
      pr_matrix[2, ] <- prior$h
    }
  }
  if (!is.null(prior$M)) {
    .MsgAlert("Prior for log(M) found.", type = "info", silent = silent)
    use_prior[3] <- 1L
    pr_matrix[3, ] <- c(log(prior$M[1]), prior$M[2])
  }
  if (nsurvey > 0 && !is.null(prior$q)) {
    .MsgAlert("Prior for index q found.", type = "info", silent = silent)
    
    if (!all(dim(prior$q) == c(nsurvey, 2))) cli::cli_abort("prior$q should be a matrix of {nsurvey} rows and 2 columns.")
    pr_matrix[3 + seq_len(nsurvey), ] <- prior$q
    if (any(pr_matrix[3 + seq_len(nsurvey), 1] <= 0, na.rm = TRUE)) cli::cli_abort("Ensure q prior mean > 0.")
    pr_matrix[3 + seq_len(nsurvey), 1] <- log(pr_matrix[3 + seq_len(nsurvey), 1])
    use_prior[3 + seq_len(nsurvey)] <- !is.na(pr_matrix[3 + seq_len(nsurvey), 1]) %>% as.integer()
  }
  
  return(list(use_prior = use_prior, pr_matrix = pr_matrix))
}

.MakeRCMbioLegacyOM <- function(x, StockPars, FleetPars, nyears) {
  
  # Take mean across simulations (subset with drop = FALSE), return year x age matrix
  agg <- function(i) apply(i, c(3, 2), mean)
  
  RCMbio <- new(
    "RCMbio",
    h = mean(StockPars$hs[x]),
    R0 = mean(StockPars$R0[x]),
    sigmaR = mean(StockPars$procsd[x]),
    Linf = mean(StockPars$Linf[x]),
    AgeMaturity = min(nyears - 1, ceiling(mean(StockPars$ageMarray[x, 1]))),
    SpawnTimeFrac = if (is.null(StockPars$spawn_time_frac)) 0 else mean(StockPars$spawn_time_frac[x]),
    M = agg(StockPars$M_ageArray[x, , seq_len(nyears), drop = FALSE]),
    WtAge = agg(StockPars$Wt_age[x, , seq_len(nyears), drop = FALSE]),
    MatAge = agg(StockPars$Mat_age[x, , seq_len(nyears), drop = FALSE]),
    LenAge = agg(StockPars$Len_age[x, , seq_len(nyears), drop = FALSE]),
    LatASD = agg(StockPars$LatASD[x, , seq_len(nyears), drop = FALSE]),
    FecAge = if (is.null(StockPars$Fec_Age)) {
      agg(StockPars$Wt_age[x, , seq_len(nyears), drop = FALSE] * StockPars$Mat_age[x, , seq_len(nyears), drop = FALSE])
    } else {
      agg(StockPars$Fec_Age[x, , seq_len(nyears), drop = FALSE])
    },
    LFS = mean(FleetPars$LFS_y[x, nyears]),
    L5 = mean(FleetPars$L5_y[x, nyears]),
    Vmaxlen = mean(FleetPars$Vmaxlen_y[x, nyears]),
    check = TRUE
  )
  return(RCMbio)
}

#' @rdname CheckRCMdata
#' @param RCMbio An [RCMbio-class] object
#' @param nlbin Integer, the number of size bins in the model.
#' @returns - `CheckRCMbio` returns an updated [RCMbio-class] object
#' @export
CheckRCMbio <- function(RCMbio, nage, nyears, nlbin = 0) {
  
  numerics <- c("h", "R0", "sigmaR")
  sapply(numerics, function(i) {
    if (!length(slot(RCMbio, i))) cli::cli_abort("Need a value for RCMbio@{i}")
  })
  
  matrices <- c("WtAge", "MatAge", "LatASD", "FecAge", "M")
  if (nlbin > 0) matrices <- c(matrices, "LenAge") 
  sapply(matrices, function(i) {
    if (nrow(slot(RCMbio, i)) != nyears) cli::cli_abort("Need {nyears} rows for RCMbio@{i}")
    if (ncol(slot(RCMbio, i)) != nage) cli::cli_abort("Need {nage} columns for RCMbio@{i}")
  })
  
  if (!length(RCMbio@Linf)) RCMbio@Linf <- if (nlbin > 0) max(RCMbio@LenAge) else 1
  
  if (!length(RCMbio@LFS)) RCMbio@LFS <- 0.5 * RCMbio@Linf 
  if (!length(RCMbio@L5)) RCMbio@L5 <- 0.5 * RCMbio@LFS
  if (!length(RCMbio@Vmaxlen)) RCMbio@Vmaxlen <- 0.5 
  if (!length(RCMbio@AgeMaturity)) RCMbio@AgeMaturity <- 1
  if (!length(RCMbio@SpawnTimeFrac)) RCMbio@SpawnTimeFrac <- 0
  
  attr(RCMbio, "checked") <- TRUE
  
  return(RCMbio)
}

check_OM_for_sampling <- function(OM, RCMdata) {
  if (length(OM@nsim) == 0) cli::cli_abort("OM@nsim is needed.")
  if (length(OM@proyears) == 0) cli::cli_abort("OM@proyears is needed.")
  if (length(OM@seed) == 0) cli::cli_abort("OM@seed is needed.")

  cpars <- OM@cpars

  ###### Stock parameters
  # Len_at_age
  len_check <- !is.null(cpars$Len_age)
  if (!len_check) {
    Linf_check <- length(OM@Linf) == 2 || !is.null(cpars$Linf) || !is.null(cpars$Linfarray)
    K_check <- length(OM@K) == 2 || !is.null(cpars$K) || !is.null(cpars$Karray)
    t0_check <- length(OM@t0) == 2 || !is.null(cpars$t0)

    if (!Linf_check && !K_check && !t0_check) cli::cli_abort("Length-at-age not found in OM.")
  }
  # LenCV
  LenCV_check <- length(OM@LenCV) == 2 || !is.null(cpars$LenCV) || !is.null(cpars$LatASD)
  if (!LenCV_check) {
    any_CAL <- !is.null(RCMdata@CAL) && any(RCMdata@CAL > 0, na.rm = TRUE)
    any_ML <- RCMdata@MS_type == "length" && any(RCMdata@MS > 0, na.rm = TRUE)
    any_IAL <- !is.null(RCMdata@IAL) && any(RCMdata@IAL > 0, na.rm = TRUE)
    if (any_CAL || any_ML || any_IAL) {
      cli::cli_abort("OM@LenCV not found in OM.")
    } else {
      OM@LenCV <- c(0.1, 0.1)
    }
  }

  # Weight_at_age
  wt_check <- !is.null(cpars$Wt_age)
  if (!wt_check) {
    wt_check2 <- length(OM@a) > 0 && length(OM@b) > 0
    if (!wt_check2) cli::cli_abort("Weight-at-age not found in OM.")
  }

  # Maturity
  mat_check <- !is.null(cpars$Mat_age) ||
    (!is.null(cpars$ageM) & !is.null(cpars$age95)) ||
    (!is.null(cpars$L50) & (!is.null(cpars$L95) | !is.null(cpars$L50_95)))
  if (!mat_check) {
    mat_check2 <- length(OM@L50) == 2 && length(OM@L50_95) == 2
    if (!mat_check2) cli::cli_abort("Maturity-at-age not found in OM.")
  }

  # Natural mortality
  M_check <- !is.null(cpars$M_at_Length) || !is.null(cpars$Mage) || !is.null(cpars$M) || !is.null(cpars$Marray) || !is.null(cpars$M_ageArray)
  if (!M_check) {
    M_check2 <- length(OM@M) >= 2
    if (!M_check2) cli::cli_abort("Natural mortality not found in OM.")
  }

  # Msd - placeholder
  Msd_check <- length(OM@Msd) == 2 || !is.null(cpars$Msd)
  if (!Msd_check) OM@Msd <- c(0, 0)

  # Steepness
  h_check <- length(OM@h) == 2 || !is.null(cpars$h)
  if (!h_check) cli::cli_abort("Steepness (OM@h) not found.")

  # procsd
  procsd_check <- !is.null(cpars$Perr) || length(OM@Perr) == 2
  if (!procsd_check) cli::cli_abort("OM@Perr not found.")

  # autocorrelation - placeholder
  AC_check <- length(OM@AC) == 2 || !is.null(cpars$AC)
  if (!AC_check) OM@AC <- c(0, 0)

  # Depletion - placeholder
  D_check <- length(OM@D) == 2 || !is.null(cpars$D)
  if (!D_check) OM@D <- c(0, 0)

  # Stock recruit relationship
  SR_check <- length(OM@SRrel) == 1
  if (!SR_check) cli::cli_abort("Stock-recruit relationship (OM@SRrel) not found.")

  # R0 check
  R0_check <- length(OM@R0) > 0 || !is.null(cpars$R0)
  if (!R0_check) {
    if (all(RCMdata@Misc$condition == "effort") && all(!RCMdata@Chist)) {
      OM@R0 <- 1
    } else {
      OM@R0 <- 1e3
      .MsgAlert("OM@R0 is used as the starting value for R0 in RCM, but no value was found. By default, using 1000.", type = "warning")
    }
  }

  # Mvt parameters
  OM@Size_area_1 <- OM@Frac_area_1 <- OM@Prob_staying <- c(0.5, 0.5)

  # Fdisc placeholder
  Fdisc_check <- length(OM@Fdisc) == 2 || !is.null(cpars$Fdisc)
  if (!Fdisc_check) OM@Fdisc <- c(0, 0)

  ###### Fleet Parameters
  sel_check <- (length(OM@L5) == 2 | !is.null(cpars$L5)) &&
    (length(OM@LFS) == 2 | !is.null(cpars$LFS)) &&
    (length(OM@Vmaxlen) == 2 | !is.null(cpars$Vmaxlen))
  if (!sel_check) {
    cli::cli_abort("Selectivity parameters (OM@L5, OM@LFS, OM@Vmaxlen) not found. These are starting values for selectivity in the model")
  }

  # More placeholders
  OM@Esd <- OM@qinc <- OM@qcv <- OM@DR <- c(0, 0)
  OM@Spat_targ <- c(1, 1)

  OM@EffYears <- c(1, OM@nyears)
  OM@EffLower <- OM@EffUpper <- c(0, 1)

  ###### Observation Parameters - Iobs
  if (any(RCMdata@Index > 0, na.rm = TRUE) && !any(RCMdata@I_sd > 0, na.rm = TRUE)) {
    Isd_check <- length(OM@Iobs) == 2 || !is.null(cpars$Iobs)
    if (!Isd_check) cli::cli_abort("OM@Iobs is needed.")
  }
  Iobs <- OM@Iobs
  OM <- MSEtool::Replace(OM, MSEtool::Generic_Obs, silent = TRUE)
  if (length(Iobs) == 2) OM@Iobs <- Iobs

  ###### Imp
  OM <- MSEtool::Replace(OM, MSEtool::Perfect_Imp, silent = TRUE)

  return(OM)
}
